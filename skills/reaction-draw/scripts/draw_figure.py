#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Draw a figure from an input file in one command: layout, Octet Draw, save and reload, SVG and PNG, every check.

  python draw_figure.py INPUT.json --out DIR [--dpi 600 | --png-width N] [--browser-cmd "ssh HOST PYTHON"]
                        [--quiet] [--octet PATH --node-modules PATH]
  python draw_figure.py A.json B.json C.json --out DIR --versions   (a layout revision, or when the user asks:
                        versions drawn at once, each in DIR/<name>; BEST names one)
  python draw_figure.py --check-env [--browser-cmd "ssh HOST PYTHON"]

Exit status (of the BEST version when several are drawn): 0 when every check passes, 1 when a check fails,
2 when the input file is wrong or a stage cannot run. Stages, outputs and options: the repository's docs/backend.md.
"""
import argparse
import collections
import concurrent.futures
import copy
import itertools
import json
import math
import os
import signal
import sys
import time
import platform
import re
import shutil
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True               # an installed skill folder may be read-only
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / 'octet'))
import specutil  # noqa: E402
import check_rules  # noqa: E402
import numpy as np  # noqa: E402
import stereochemistry as stereo  # noqa: E402

if os.name == 'nt':
    import ctypes
    import msvcrt
    from ctypes import wintypes
    _KERNEL32 = ctypes.WinDLL('kernel32', use_last_error=True)
    _KERNEL32.LockFile.argtypes = [wintypes.HANDLE] + [wintypes.DWORD] * 4
    _KERNEL32.LockFile.restype = wintypes.BOOL
else:
    import fcntl

SMALL_DPI = 150
MAX_RETRY_DRAWS = 30       # candidates the automatic fixes draw per run; then only the chosen one is drawn again
DRAW_BUDGET = {'left': MAX_RETRY_DRAWS}
PAIR_WORKERS = min(4, int(os.environ.get('REACTION_DRAW_WORKERS') or os.cpu_count() or 1))   # candidates drawn side by side
ACS_COLUMNS_PT = ((234, 'single column (3.25 in)'), (504, 'double column (7 in)'))
START = time.time()
LAST_PROGRESS = None
SPEC_NEXT = 'NEXT: fix each input error in the input file and rerun the same command; do not stop.'
INPUT_NEXT = 'NEXT: these FIX lines are in the input itself; fix them in the input file and rerun the same command.'
LAYOUT_NEXT = ('NEXT: the script has already fixed what it can of the layout. Check the chemistry (AUDIT) first and fix '
               'any chemistry error in the input. Then revise the layout: write three differently revised copies of the input '
               'that address the FIX lines and draw them at once with `python scripts/draw_figure.py a.json b.json c.json '
               '--versions --out DIR`.')
VERSIONS_NEXT = ('NEXT: after the first layout revision, revise once more from the BEST version in the same way; after the '
                 'second, hand over the BEST figure and report its FIX lines.')
VERSION_ENV = 'REACTION_DRAW_VERSION'               # set for each drawing of a --versions run (one NEXT line for them all)
# what a run writes into DIR; the files of an earlier run are removed first, so that a failed run leaves no stale figure
# or verdict behind (.state.json then says why it failed)
OUTPUTS = ('figure.cdxml', 'figure.svg', 'figure.png', 'figure_small.png', '.state.json')


def _progress(message, always=False):
    """Print the first drawing and then at most one stage update per minute."""
    global LAST_PROGRESS
    now = time.time()
    if always or LAST_PROGRESS is None or now - LAST_PROGRESS >= 60:
        print('progress (%3.0f s): %s' % (now - START, message), file=sys.stderr, flush=True)
        LAST_PROGRESS = now


def _write_state(out, **parts):
    state = check_rules.load_state(out) if (out / '.state.json').is_file() else {}
    state.update(parts)
    (out / '.state.json').write_text(json.dumps(state, ensure_ascii=False, indent=1), encoding='utf-8')


def _lock(path):
    """Open and lock `path` without waiting (BlockingIOError when another process holds it). The OS releases the lock when
    the file closes or the process ends, even if it is killed; the file is never truncated or written."""
    handle = open(path, 'a+b')
    try:
        if os.name == 'nt':
            if not _KERNEL32.LockFile(msvcrt.get_osfhandle(handle.fileno()), 0, 0, 1, 0):
                code = ctypes.get_last_error()
                raise BlockingIOError(code, 'locked') if code == 33 else ctypes.WinError(code)   # 33: ERROR_LOCK_VIOLATION
        else:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        handle.close()
        raise
    return handle


def run(spec_path, out_dir, png_width=None, octet_dir=None, node_modules=None, browser_cmd=None,
        draw=None, log=print, dpi=None):
    """Draw and check while holding the output-directory lock."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    try:
        lock = _lock(out / '.draw.lock')  # noqa: F841 (held until this function returns or the process ends)
    except OSError:
        message = 'input error: another draw_figure.py is writing %s; wait for it to finish or use another --out' % out
        log(message)
        return 2, {'error': message}
    return _run(spec_path, out_dir, png_width, octet_dir, node_modules, browser_cmd, draw, log, dpi)


def _failed(out, what, message, notes, times, log, stereo_lines=()):
    """A run that stopped before its checks: the state says where and why; returns its lines."""
    if what == 'input error':
        lines = list(stereo_lines) + ['input error: ' + problem for problem in message]
    else:
        lines = ['%s: %s' % (what, message)] + ['note: %s' % n for n in notes]
        lines.extend(stereo_lines)
    if times:
        lines.append('stages (s): ' + ', '.join('%s %.1f' % (k, v) for k, v in times.items()))
    lines.append('RESULT: FAILED (%s)' % what)
    if what == 'input error':
        lines.append(SPEC_NEXT)
    _write_state(out, summary=lines)
    for line in lines:
        log(line)
    return lines


def _backend():
    try:
        import octet_draw
    except ImportError as e:
        raise RuntimeError('cannot load the Octet backend (octet/octet_draw.py): %s' % e)
    if not hasattr(octet_draw, 'draw'):
        raise RuntimeError('octet/octet_draw.py has no draw(resolved, out_dir, ...) function')
    return octet_draw.draw


def size_line(out):
    """True size of figure.svg, the ACS column it fits (a note only) and the PNG sizes."""
    m = re.search(r'<svg[^>]*?\bwidth="([\d.]+)pt"[^>]*?\bheight="([\d.]+)pt"', (out / 'figure.svg').read_text(encoding='utf-8'))
    if not m:
        return 'size: figure.svg has no width and height in pt'
    w, h = float(m.group(1)), float(m.group(2))
    fit = next(('fits the ACS ' + name for limit, name in ACS_COLUMNS_PT if w <= limit),
               'wider than the ACS double column (7 in), so it will be reduced')
    pngs = []
    for name in ('figure.png', 'figure_small.png'):
        if (out / name).exists():
            pw, ph = specutil.png_size((out / name).read_bytes())
            pngs.append('%s %d x %d px (%.0f dpi)' % (name, pw, ph, pw / w * 72))
    return 'size: %.0f x %.0f pt (%.2f x %.2f in), %s; %s' % (w, h, w / 72, h / 72, fit, ', '.join(pngs))


def _counts(checked):
    return {n: len(c['findings']) for n, c in checked['checks'].items()}


def _gaps(checked):
    """{pair of species: pt} from the species_gap findings (two species closer than half a bond)."""
    out = {}
    gap = checked['checks'].get('species_gap', {})
    for w in gap.get('findings', []) + gap.get('warnings', []):
        if w.kind == 'species gap':
            key = frozenset(a.rsplit(':', 1)[0] for a in w.atoms)
            out[key] = min(out.get(key, 1e9), w.value)
    return out


def _closer(result, checked):
    """True when a candidate brings two species closer than half a bond where they were not, or closer still."""
    before, after = _gaps(result), _gaps(checked)
    return any(k not in before or g < before[k] - 0.05 for k, g in after.items())


def _tighter(result, checked):
    """True when a candidate has more curved arrows close to other ink (arrows_clear warnings) than the checked figure."""
    def count(r):
        return len(r['checks'].get('arrows_clear', {}).get('warnings', []))
    return count(checked) > count(result)


def _fixed_curved(saved, keep):
    """Saved routes of the curved arrows whose id passes keep(id), to be drawn again unchanged."""
    return {c['id']: {'from': [c['from'][0], -c['from'][1]], 'to': [c['to'][0], -c['to'][1]], 'bend': c.get('bend', 0),
                      'start': c.get('start'), 'end': c.get('end')}
            for c in saved.get('curved', []) if keep(c.get('id'))}


def _keep_saved_marks(atoms, saved, skip_prefix):
    """Keep the saved label alignment and charge angle of atoms outside the panel being changed."""
    for kept in saved.get('atoms', []):
        if not kept['ref'].startswith(skip_prefix):
            atoms[kept['ref']]['native_align'] = kept.get('align')
            if kept.get('charge_angle') is not None:
                atoms[kept['ref']]['charge_angle'] = kept['charge_angle']


def _more_crossings(resolved, fig):
    """True when the moved coordinates themselves hold more crossing bonds or too-close atoms than the checked figure's:
    bond_crossing would gain a finding, so the candidate is not drawn."""
    def count(res):
        return len(check_rules.det_bond_crossing(check_rules.Figure(res, {}, {}, None)))
    return count(resolved) > count(fig.resolved)


def _retryable(result):
    """Retry only if at least one finding can change with automatic placement (of the hydrogen-bond findings, a line
    that crosses a bond or another hydrogen bond's line, a charge circle near a dotted line, since the circle can
    move, and a curved arrow touching a dotted line, since the arrow or the molecules can move)."""
    return any(not (name in ('arrows_steps', 'residue_codes', 'hbond_dots')
                    or name == 'radical_marks' and 'not from radicals' in finding
                    or name == 'arrows_ends' and finding.startswith('arrow ') and ': no route found from ' in finding
                    or ('hbond ' in finding or 'hydrogen bond' in finding) and name not in ('overlap_charge', 'overlap_arrow_bond')
                    and not (name == 'bond_crossing' and finding.startswith('hbond ')
                             and (' crosses bond ' in finding or ' crosses hbond ' in finding)))
               for name in result['failed'] for finding in result['checks'][name]['findings'])


def _candidates(jobs, out, fig, draw, draw_args, accept, stats, stage, keep_resolved=False, fit=None, choose=None,
                budget=True):
    """Draw the (resolved, options) jobs side by side and check each; copy the files of the first accepted job (and,
    with fit, one whose figure fit(figure) takes; with choose, the job that choose([(figure, checks, error)]) names) into
    out.  At most DRAW_BUDGET candidates per run (budget=False: the caller counts the candidates it judges).
    Returns one (figure, checks, accepted, error) per job, accepted True for that first job only."""
    n = max(0, min(len(jobs), DRAW_BUDGET['left'])) if budget else len(jobs)
    if budget:
        DRAW_BUDGET['left'] -= n
    refused = [(None, None, False, 'candidate limit reached')] * (len(jobs) - n)
    jobs = jobs[:n]
    if not jobs:
        return refused
    def draw_and_check(job, dest):
        _progress(stage)
        try:
            draw(job[0], dest, options=job[1], pngs=False, **draw_args)      # the PNGs only for the one kept
            candidate = check_rules.load_figure(dest)
            candidate.name = fig.name
            return candidate, check_rules.run_checks(candidate), None
        except Exception as exc:
            return None, None, '%s: %s' % (type(exc).__name__, exc)
    stats['draws'] += len(jobs)
    with tempfile.TemporaryDirectory(prefix='.retry-', dir=str(out)) as scratch:
        dests = [Path(scratch) / str(i) for i in range(len(jobs))]
        for dest in dests:
            dest.mkdir()
        started = time.time()
        with concurrent.futures.ThreadPoolExecutor(min(len(jobs), PAIR_WORKERS)) as pool:
            checked_jobs = list(pool.map(draw_and_check, jobs, dests))
        stats['seconds'] = round(stats.get('seconds', 0) + time.time() - started, 1)
        pick = choose(checked_jobs) if choose is not None else next(
            (k for k, (candidate, checked, error) in enumerate(checked_jobs)
             if error is None and accept(checked) and (fit is None or fit(candidate))), None)
        if pick is not None:
            dest = dests[pick]
            import octet_draw
            octet_draw.make_pngs(dest, check_rules.load_state(dest)['resolved'], **draw_args)
            if keep_resolved:
                _write_state(dest, resolved=check_rules.load_state(out)['resolved'])
            for name in OUTPUTS:
                if (dest / name).is_file():
                    shutil.copyfile(dest / name, out / name)
        return [(candidate, checked, k == pick, error) for k, (candidate, checked, error) in enumerate(checked_jobs)] + refused


def retry_placements(resolved, out, fig, result, draw, draw_args, stats):
    """Try extra backend candidates only after an exact rule fails; keep checks and passing figures unchanged."""
    import copy
    notes, accepted = [], {}
    for targets, flag in ((('charge_own_atom', 'overlap_charge', 'charge_open'), 'repairCharges'),
                          (('arrows_ends', 'arrows_shape', 'overlap_arrow_text', 'overlap_arrow_bond', 'overlap_arrow_arrow'), 'repairArrows'),
                          (('number_place', 'number_clear'), 'repairNumbers')):
        if not _retryable(result):
            break
        failed = [name for name in targets if name in result['failed']]
        if not failed:
            continue
        options = dict(accepted, **{flag: True})
        named = [x for name in failed for x in result['checks'][name]['findings']]
        atoms_named, arrows_named = {r for x in named for r in x.atoms}, {a for x in named for a in x.arrows}
        if flag == 'repairNumbers':
            # Leave 0.5 pt for the glyph-box change on save/reload. Check thresholds
            # stay unchanged; only the failed drawing's placement search is wider.
            options['ownMarginPx'] = 8.5
        if flag == 'repairArrows':
            if 'overlap_arrow_arrow' in failed:
                options['reverseCurved'] = True
                options['hookSeats'] = True
            options['repairArrowIds'] = [c['id'] for p in resolved['panels'] for c in p['curved']
                                         if c['id'] in arrows_named]
            if not options['repairArrowIds']:
                options.pop('repairArrowIds')
        saved = check_rules.load_state(out)['reload']
        retry_resolved = copy.deepcopy(fig.resolved)
        atoms = {a['ref']: a for p in retry_resolved['panels'] for a in p['atoms']}
        for kept in saved.get('atoms', []):
            a = atoms[kept['ref']]
            a['native_align'] = kept.get('align')
            if flag == 'repairCharges' and kept['ref'] in atoms_named:
                a.pop('charge_angle', None)
            elif kept.get('charge_angle') is not None:
                a['charge_angle'] = kept['charge_angle']
        repair_ids = set(options.get('repairArrowIds', [])) if flag == 'repairArrows' else set()
        options['fixedCurved'] = _fixed_curved(saved, lambda i: i not in repair_ids)
        options['fixedNumbers'] = {n['ref']: n for n in saved.get('numbers', [])
                                   if flag != 'repairNumbers' or n['ref'] not in atoms_named}
        before = _counts(result)
        def better(checked):
            after = _counts(checked)
            return all(after[n] <= before[n] for n in before) and any(after[n] < before[n] for n in failed)
        jobs, sides = [(retry_resolved, options)], [None]
        if flag == 'repairNumbers':
            # a numbered atom whose label writes H (CH2) may need its H on another side to leave the number a seat:
            # each other side is drawn beside the plain retry, and the one with the fewest findings is kept
            bonds, bonds_of = {}, {}
            for p in fig.resolved['panels']:
                for b in p['bonds']:
                    for r, q in ((b['a'], b['b']), (b['b'], b['a'])):
                        bonds[r] = bonds.get(r, 0) + 1
                        bonds_of.setdefault(r, []).append(q)
            numbered = {n['ref'] for n in saved.get('numbers', [])}
            for kept in saved.get('atoms', []):
                ref = kept['ref']
                if ref in numbered and kept.get('h') and kept.get('align') and ref in atoms_named:
                    for align in ('left', 'right', 'above', 'below') if bonds.get(ref, 0) >= 2 else ('left', 'right'):
                        if align != kept['align']:
                            variant = copy.deepcopy(retry_resolved)
                            next(a for p in variant['panels'] for a in p['atoms'] if a['ref'] == ref)['native_align'] = align
                            jobs.append((variant, options))
                            sides.append((ref, align))
            # its bonds grown (as far as a local arrow's bond may grow), so that its neighbours, their marks and its own
            # marks stand farther off and leave the number a seat
            # (the arrows and numbers of its panel are placed again around the moved atoms)
            for ref in sorted(numbered):
                if bonds.get(ref) and ref in atoms_named:
                    pid = ref.split('.', 1)[0]
                    mine = {c['id'] for p in fig.resolved['panels'] if p['id'] == pid for c in p['curved']}
                    for ratio in (1.1, 1.2):
                        jobs.append((retry_resolved, dict(
                            options, stretchAt={'refs': sorted(set(STRETCH_AT) | {ref}), 'ratio': ratio},
                            fixedCurved={k: v for k, v in options['fixedCurved'].items() if k not in mine},
                            fixedNumbers={k: v for k, v in options['fixedNumbers'].items() if not k.startswith(pid + '.')})))
                        sides.append(('stretch', ref, ratio))
        def choose(drawn):          # the candidate with the fewest findings among those better than the drawing
            scored = [(sum(_counts(checked).values()), k) for k, (_, checked, error) in enumerate(drawn)
                      if error is None and better(checked)]
            return min(scored)[1] if scored else None
        drawn = _candidates(jobs, out, fig, draw, draw_args, None, stats, 'retry_placements', keep_resolved=True,
                            choose=choose)
        k = next((k for k, row in enumerate(drawn) if row[2]), 0)
        candidate, checked, ok, error = drawn[k]
        side = sides[k]
        if error:
            notes.append('extra placement candidates (%s): %s; kept the original drawing' % (', '.join(failed), error))
            continue
        notes.append('extra placement candidates (%s): %s; findings %d -> %d' % (
            ', '.join(failed), 'kept the first improved drawing (no detector gained findings)' if ok else 'kept the original drawing',
            sum(before[n] for n in failed), sum(_counts(checked if ok else result)[n] for n in failed)))
        if ok:
            fig, result, accepted = candidate, checked, options
            HOOK_SEATS['on'] = HOOK_SEATS['on'] or bool(options.get('hookSeats'))
            if side and side[0] == 'stretch':
                STRETCH_AT[side[1]] = side[2]
            elif side:
                LABEL_ALIGNS[side[0]] = side[1]
    return fig, result, notes


PAIR_TARGETS = ('arrows_ends', 'arrows_shape', 'overlap_arrow_bond', 'overlap_arrow_text', 'overlap_arrow_arrow',
                'overlap_text_text', 'overlap_text_bond')


def _pair_moves(fig, result):
    """A molecule moved rigidly for a clear arrow: the molecule of the start of a two-electron arrow from an atom that a
    finding of PAIR_TARGETS names, and a molecule such an arrow touches without being one of its ends (a water beside
    the route), turned a quarter, shifted a little, or both, then tilted by 5 or 10 degrees (off the 30-degree grid:
    last).  Connectivity, bond lengths, internal angles and stereo are kept, and the other panels' arrows and numbers
    are drawn where the drawing has them.  Yields (resolved, options, note, 1 for a tilt else 0)."""
    import math
    if not _retryable(result) or not set(PAIR_TARGETS) & set(result['failed']):
        return
    named = [x for n in PAIR_TARGETS for x in result['checks'][n]['findings']]
    arrows, atoms = {a for x in named for a in x.arrows}, {r for x in named for r in x.atoms}
    sources = [(c['from']['refs'][0], c['id']) for p in fig.resolved['panels'] for c in p['curved']
               if c['from']['kind'] == 'atom' and c['electrons'] == 2 and (c['id'] in arrows or c['from']['refs'][0] in atoms)]
    ends = {c['id']: {r.rsplit(':', 1)[0] for e in (c['from'], c['to']) for r in e['refs']}
            for p in fig.resolved['panels'] for c in p['curved']}
    for n in ('overlap_arrow_bond', 'overlap_arrow_text'):
        for x in result['checks'][n]['findings']:
            if x.kind in ('bond', 'hbond', 'lone_pair') and x.atoms and x.arrows[0] in ends and x.atoms[0] in fig.atoms \
                    and x.atoms[0].rsplit(':', 1)[0] not in ends[x.arrows[0]]:
                sources.append((x.atoms[0], x.arrows[0]))
    every = [x for c in result['checks'].values() for x in c['findings']]
    every_arrows, every_atoms = {a for x in every for a in x.arrows}, {r for x in every for r in x.atoms}
    saved = fig.saved
    spacing = bool({'overlap_text_text', 'overlap_text_bond'} & set(result['failed']))
    for ref, aid in dict.fromkeys(sources):
        # the routes of the other panels stay as drawn while this panel is adjusted
        panel_id = next(p['id'] for p in fig.resolved['panels'] if any(c['id'] == aid for c in p['curved']))
        untouched = {c['id'] for p in fig.resolved['panels'] if p['id'] != panel_id for c in p['curved']
                     if c['id'] not in every_arrows}
        fixed = _fixed_curved(saved, lambda i: i in untouched)
        fixed_numbers = {n['ref']: n for n in saved.get('numbers', [])
                         if not n['ref'].startswith(panel_id + '.') and n['ref'] not in every_atoms}
        motions = [(-90, 0, .7), (90, 0, .7), (0, 0, .1), (0, 0, -.1)] if spacing else []
        motions += [(0, distance * math.cos(math.radians(d)), -distance * math.sin(math.radians(d)))
                    for distance in (.1, .2) for d in range(0, 360, 45)]
        # A neighboring label can block every short axial route. A quarter turn and at most one bond of separation keep
        # the molecule intact.
        motions += [(d, sx, sy) for d in (-90, 90) for sx, sy in
                    ((0, .7), (.7, 0), (0, -.7), (-.7, 0), (1, 0), (-1, 0), (0, 1), (0, -1))]
        motions += [(d, 0, 0) for d in (-5, 5, -10, 10)]
        for degree, sx, sy, repair in ((d, sx, sy, repair) for d, sx, sy in motions
                                       for repair in ((False, True) if abs(d) in (5, 10) else (True,))):
            resolved = copy.deepcopy(fig.resolved)
            by_ref = {a['ref']: a for p in resolved['panels'] for a in p['atoms']}
            _keep_saved_marks(by_ref, saved, panel_id + '.')
            root, sid = by_ref[ref], by_ref[ref]['species']
            x0, y0 = root['x'], root['y']
            co, si = math.cos(math.radians(degree)), math.sin(math.radians(degree))
            for a in by_ref.values():
                if a['species'] == sid:
                    a.pop('native_align', None)
                    dx, dy = a['x'] - x0, a['y'] - y0
                    a['x'], a['y'] = x0 + dx * co + dy * si + sx, y0 - dx * si + dy * co + sy
            if _more_crossings(resolved, fig):
                continue
            options = {'repairArrows': True, 'repairCharges': repair, 'repairNumbers': repair, 'ownMarginPx': 8.5,
                       'reverseCurved': 'overlap_arrow_arrow' in result['failed'], 'fixedCurved': fixed,
                       'fixedNumbers': fixed_numbers}
            yield resolved, options, 'axial lone pair for %s: rigid move of %s (%+g deg, offset %.3f/%.3f bonds)' % (
                aid, sid, degree, sx, sy), int(abs(degree) in (5, 10))


def _branch_turns(fig, result):
    """A blocked intramolecular forming-bond corridor opened by a rigid bridge rotation: for an arrow to a forming bond
    that an overlap finding names, the branch on the shortest path between the bond's two atoms turned about a bridge
    (the bridge next to the receiving atom first, then the giving side's bridges from the giving atom on).  Every bond
    length and branch configuration is kept and a ring is never cut or deformed.  Yields (resolved, options, note, 0)."""
    import collections
    # the corridor may be blocked by a bond or by a letter
    if not {'overlap_arrow_bond', 'overlap_arrow_text'} & set(result['failed']):
        return
    named = {a for n in ('overlap_arrow_bond', 'overlap_arrow_text')
             for x in result['checks'].get(n, {}).get('findings', []) for a in x.arrows}
    for panel in fig.resolved['panels']:
        graph = collections.defaultdict(set)
        for b in panel['bonds']:
            graph[b['a']].add(b['b'])
            graph[b['b']].add(b['a'])
        for arrow in panel['curved']:
            if arrow['id'] not in named or arrow['to']['kind'] != 'gap':
                continue
            left, right = arrow['to']['refs']
            if left not in graph or right not in graph:
                continue
            # A bridge on the shortest path to the receiving atom defines a rigid branch.
            queue, previous = collections.deque([left]), {left: None}
            while queue and right not in previous:
                here = queue.popleft()
                for neighbor in sorted(graph[here]):
                    if neighbor not in previous:
                        previous[neighbor] = here
                        queue.append(neighbor)
            if right not in previous:
                continue
            path = [right]
            while previous[path[-1]] is not None:
                path.append(previous[path[-1]])
            path.reverse()
            # (pivot, root, other end): the bridge next to the receiving atom first, then the giving side's bridges
            # from the giving atom on (a chorismate side chain turned about its ring atom)
            turns = [(path[-2], path[-1], left)] if len(path) > 2 else []
            turns += [(path[k + 1], path[k], right) for k in range(1, len(path) - 1)]
            for pivot, root, other in turns:
                branch, queue = {root}, collections.deque([root])
                while queue:
                    here = queue.popleft()
                    for neighbor in graph[here] - {pivot} - branch:
                        branch.add(neighbor)
                        queue.append(neighbor)
                if other in branch or any(n != root and n in graph[pivot] for n in branch):
                    continue  # a ring is never cut or deformed
                yield from _turned_branch(fig, panel, graph, arrow, pivot, branch)


def _turned_branch(fig, panel, graph, arrow, pivot, branch):
    """The branch turned rigidly about pivot by 120, -120, 60, -60 and 180 degrees (and with the terminal arms of an S,
    P or N exchanged), the other panels' arrows and numbers drawn where the drawing has them."""
    import math
    saved = fig.saved
    untouched = {c['id'] for p in fig.resolved['panels'] if p['id'] != panel['id'] for c in p['curved']}
    fixed = _fixed_curved(saved, lambda i: i in untouched)
    fixed_numbers = {n['ref']: n for n in saved.get('numbers', []) if not n['ref'].startswith(panel['id'] + '.')}
    for degree, swap_ends in ((d, swap) for d in (120, -120, 60, -60, 180) for swap in (False, True)):
        resolved = copy.deepcopy(fig.resolved)
        atoms = {a['ref']: a for p in resolved['panels'] for a in p['atoms']}
        x0, y0 = atoms[pivot]['x'], atoms[pivot]['y']
        _keep_saved_marks(atoms, saved, panel['id'] + '.')
        co, si = math.cos(math.radians(degree)), math.sin(math.radians(degree))
        for ref in branch:
            a = atoms[ref]
            dx, dy = a['x'] - x0, a['y'] - y0
            a['x'], a['y'] = x0 + co * dx + si * dy, y0 - si * dx + co * dy
        for ref in graph:
            atoms[ref].pop('charge_angle', None)
            atoms[ref].pop('native_align', None)
        if swap_ends:
            swapped = False
            for ref in sorted(branch):
                leaves = sorted(n for n in graph[ref] if len(graph[n]) == 1 and n in branch)
                if len(leaves) != 2 or atoms[ref]['el'] not in ('S', 'P', 'N'):
                    continue
                a, b = (atoms[n] for n in leaves)
                center = atoms[ref]
                da, db = math.hypot(a['x'] - center['x'], a['y'] - center['y']), math.hypot(b['x'] - center['x'], b['y'] - center['y'])
                if min(da, db) <= 0:
                    continue
                ax, ay, bx, by = a['x'], a['y'], b['x'], b['y']
                a['x'], a['y'] = center['x'] + (bx - center['x']) * da / db, center['y'] + (by - center['y']) * da / db
                b['x'], b['y'] = center['x'] + (ax - center['x']) * db / da, center['y'] + (ay - center['y']) * db / da
                swapped = True
            if not swapped:
                continue
        if _more_crossings(resolved, fig):
            continue
        options = {'fixedCurved': fixed, 'fixedNumbers': fixed_numbers, 'repairArrows': True,
                   'repairArrowIds': [c['id'] for c in panel['curved']], 'ownMarginPx': 8.5}
        yield resolved, options, ('forming-bond corridor %s: rigid branch about %s rotated %+d degrees%s; all bond lengths '
                                  'and checked configurations retained' % (arrow['id'], pivot, degree,
                                  ', terminal-arm directions exchanged' if swap_ends else '')), 0


HOOK_SEATS = {'on': False}     # a kept drawing of this run needed hookSeats (two arrows touched): later retries keep it
LABEL_ALIGNS = {}              # the side of an atom's written H that a kept drawing chose for its number: later retries keep it
STRETCH_AT = {}                # a numbered atom whose bonds a kept drawing grew for its number: later retries keep them grown


def _repair_options(fig, result):
    """The wider searches for a retry candidate: arrows and numbers, and charges only when a charge check failed (a wider
    charge search moves charges that were fine and takes the seats of numbers); hookSeats once a kept drawing used it."""
    charges = bool(set(result['failed']) & {'charge_own_atom', 'overlap_charge', 'charge_open'})
    options = {'repairCharges': charges, 'repairNumbers': True, 'repairArrows': True}
    if HOOK_SEATS['on'] or 'overlap_arrow_arrow' in result['failed']:
        options['hookSeats'] = True
    return options


SETTLE_CHECKS = ('overlap_text_bond', 'overlap_text_text', 'overlap_arrow_bond', 'overlap_arrow_text', 'overlap_arrow_arrow',
                 'bond_crossing', 'arrows_ends', 'arrows_shape', 'hbond_dots', 'overlap_charge', 'charge_open',
                 'lone_pair_geometry', 'species_gap')
                                                       # failed checks that settle's places can change
SPACING_CHECKS = ('overlap_text_text', 'overlap_text_bond', 'overlap_charge')
FIRST_RANKS = (3, 7)     # settle's next layouts scored for the panels the first drawing names: ranks 1-3, then 4-7 for
                         # the panels still failing a check
GAP_MARGINS = (0.1, 0.2, 0.35, 0.6)   # bonds asked beyond the shortfall the drawing showed for two molecules closer
                                      # than half a bond, one layout each (settle's estimate of the letters may differ from
                                      # the drawing by more than the shortfall)
SECOND_ROUNDS = 2        # rounds of structural candidates (the layout search, a branch or a molecule moved) after those
SECOND_SIZE = 8          # candidates scored in one such round, taken from the three makers in turn


def _score(jobs, out, fig, draw_args, stats):
    """Draw the (resolved, options) jobs only to check them (octet_draw.score: no files), at most DRAW_BUDGET of them.
    [(figure, checks, error)] in the jobs' order; figure.saved is the drawing's own read-back, from which a later
    candidate keeps routes and numbers."""
    import octet_draw
    jobs = jobs[:max(0, DRAW_BUDGET['left'])]
    if not jobs:
        return []
    DRAW_BUDGET['left'] -= len(jobs)
    stats['draws'] += len(jobs)
    _progress('first layout')
    started = time.time()
    try:
        drawn = octet_draw.score(jobs, out, workers=PAIR_WORKERS, **draw_args)
    except Exception as exc:
        drawn = [exc] * len(jobs)
    stats['seconds'] = round(stats.get('seconds', 0) + time.time() - started, 1)
    found = []
    for d in drawn:
        try:
            if isinstance(d, Exception):
                raise d
            candidate = check_rules.scored_figure(d, fig.name)
            candidate.saved = d['reload']
            found.append((candidate, check_rules.run_checks(candidate, scoring=True), None))
        except Exception as exc:
            found.append((None, None, '%s: %s' % (type(exc).__name__, exc)))
    return found


def _layout_moves(spec, fig, result):
    """The layout search's alternatives (layout_repair.candidates).  Yields (resolved, options, note, 0)."""
    import layout_repair
    options = _repair_options(fig, result)
    if not set(result['failed']).intersection({'arrows_ends', 'arrows_shape'}):
        options['ownMarginPx'] = 8.5
    for resolved in layout_repair.candidates(spec, result, fig):
        yield resolved, options, 'automatic layout search', 0


def _in_turn(makers, size, notes):
    """At most size items taken from the makers (generators) in turn; a maker that fails is noted and left out."""
    out, live = [], list(makers)
    while live and len(out) < size:
        for g in list(live):
            try:
                out.append(next(g))
            except StopIteration:
                live.remove(g)
            except Exception as exc:
                live.remove(g)
                notes.append('first layout: a candidate maker stopped: %s: %s' % (type(exc).__name__, exc))
            if len(out) >= size:
                break
    return out


def _more_signals(before, after, arrows=None, near_too=True):
    """True when after has a route signal of an arrow that before has none for, or (near_too) more arrows_clear warnings
    than before (of the arrows ids only, when given): a layout candidate does not bring them in.  settle's other layouts
    are judged by the routes only: the stage of short hooks that follows takes in an arrow they bring close."""
    def routes(r):
        return {s[1] for s in r.get('signals') or [] if s[0] == 'route' and (arrows is None or s[1] in arrows)}
    def near(r):
        return sum(1 for w in r['checks'].get('arrows_clear', {}).get('warnings', [])
                   if arrows is None or w.arrows and w.arrows[0] in arrows)
    return bool(routes(after) - routes(before)) or near_too and near(after) > near(before)


def _pair_panel(pair):
    """The panel of a pair of species ids (both in one panel)."""
    return next(iter(pair)).split('.', 1)[0]


def first_layout(spec, out, fig, result, draw, draw_args, wrap, stats):
    """The layout the figure is drawn with, chosen from candidates drawn side by side only to be checked
    (octet_draw.score), when the first drawing (in out, without PNGs) fails a check its layout can change
    (SETTLE_CHECKS) or an arrow's best route breaks a rule (a route signal).

    Round 1: settle's next layouts of the panels the failed findings and the route signals name (ranks 1-3, then 4-7
    for a panel still failing a check), more white between two molecules closer than half a bond (GAP_MARGINS) and a
    labeled ring substituent turned away from its neighbour (layout.TURN_LABELED).  Each panel takes its best
    candidate by check_rules.panel_key, and the figure is laid out once with them all, unless one candidate alone has
    a better check_rules.figure_key.  Round 2, at most SECOND_ROUNDS times while a check the layout can change still
    fails (SETTLE_CHECKS, or one of the layout search): SECOND_SIZE candidates taken in turn from the layout search, a branch turned about a bridge and a molecule
    moved rigidly; the best by figure_key (a tilt off the 30-degree grid after the others) when better than the kept
    one.  A candidate adds no finding to a protected check, brings no two molecules closer and brings in no route signal
    of another arrow; one of round 2 also brings no more arrows close to other ink (_more_signals).  The kept layout is drawn
    into out once with its PNGs; settle.CHOICE, settle.PAIR_EXTRA and layout.TURN_LABELED keep it for the later stages.
    wrap(options): the options the drawing adds.  Returns (figure, checks, notes)."""
    import layout
    import layout_repair
    import octet_draw
    import settle
    notes = []
    stats['signals_before'] = [list(s[:2]) for s in result.get('signals') or []]
    routes = [s[1] for s in result.get('signals') or [] if s[0] == 'route']
    layout_failed = set(result['failed']) & set(SETTLE_CHECKS)
    if not (layout_failed or routes):
        octet_draw.make_pngs(out, check_rules.load_state(out)['resolved'], **draw_args)
        return fig, result, notes
    fig.saved = check_rules.load_state(out)['reload']
    base = check_rules.run_checks(fig, scoring=True)          # judged as the candidates are (no cdxml check)
    arrows_in = {p['id']: {c['id'] for c in p['curved']} for p in fig.resolved['panels']}
    panel_of = {a: pid for pid, ids in arrows_in.items() for a in ids}
    kept = {'choice': dict(settle.CHOICE), 'extra': dict(settle.PAIR_EXTRA), 'turn': layout.TURN_LABELED}

    def put(s):
        settle.CHOICE, settle.PAIR_EXTRA, layout.TURN_LABELED = dict(s['choice']), dict(s['extra']), s['turn']

    def laid_out(s):
        put(s)
        try:
            return specutil.resolve(spec)
        finally:
            put(kept)

    def with_(choice=None, extra=None, turn=None):          # (extra's keys are pairs of species: not keywords)
        return {'choice': {**kept['choice'], **(choice or {})}, 'extra': {**kept['extra'], **(extra or {})},
                'turn': kept['turn'] if turn is None else turn}

    cur_fig, cur, cur_job, cur_notes = fig, base, None, []
    if layout_failed or routes:
        panels = sorted({p for n in result['failed'] for x in result['checks'][n]['findings'] for p in x.panels}
                        | {panel_of[a] for a in routes if a in panel_of})
        options = _repair_options(fig, result)
        pool = []                      # (setting, resolved, note, figure, checks); its index orders equal keys

        def add(cands):
            found = _score([(r, wrap(options)) for _, r, _ in cands], out, fig, draw_args, stats)
            pool.extend((s, r, note, f, ch) for (s, r, note), (f, ch, _) in zip(cands, found))
            return pool[len(pool) - len(found):]

        def ranks(which, low, high):
            put(kept)
            try:
                return [(with_(choice={p: k for p in which}), r, 'settled layout %d of panel %s' % (k, ', '.join(which)))
                        for k, r in specutil.resolve_candidates(spec, which, high) if k >= low]
            except Exception as exc:
                notes.append('first layout: settle\'s other layouts: %s: %s' % (type(exc).__name__, exc))
                return []
        cands = ranks(panels, 1, FIRST_RANKS[0])
        gaps = _gaps(result) if 'species_gap' in result['failed'] else {}
        for margin in GAP_MARGINS if gaps else ():
            extra = {pair: kept['extra'].get(pair, 0.0) + max(0.0, layout.SPECIES_GAP - g / fig.bond_pt) + margin
                     for pair, g in gaps.items()}
            try:
                cands.append((with_(extra=extra), laid_out(with_(extra=extra)), 'molecules drawn closer than half a bond '
                              'laid out apart: %s' % ', '.join(' and '.join(sorted(p)) for p in gaps)))
            except Exception as exc:
                notes.append('first layout: more white between molecules: %s: %s' % (type(exc).__name__, exc))
        if set(result['failed']) & set(SPACING_CHECKS) and not kept['turn']:
            try:
                turned = laid_out(with_(turn=True))
                now = {a['ref']: (a['x'], a['y']) for p in fig.resolved['panels'] for a in p['atoms']}
                if any(abs(a['x'] - now.get(a['ref'], (1e9, 0))[0]) > 1e-6 or abs(a['y'] - now[a['ref']][1]) > 1e-6
                       for p in turned['panels'] for a in p['atoms'] if a['ref'] in now):
                    cands.append((with_(turn=True), turned, 'laid out with a labeled ring substituent turned away from '
                                  'its neighbour'))
            except Exception as exc:
                notes.append('first layout: a labeled ring substituent turned: %s: %s' % (type(exc).__name__, exc))
        add(cands)
        # each panel's best: its findings and signals, then the candidates' order; the drawing's own layout wins a tie
        picks = {p: (check_rules.panel_key(base, p, arrows_in.get(p, ())), None) for p in panels}

        def pick(found):
            for p in panels:
                for c in found:
                    s, ch = c[0], c[4]
                    applies = (p in s['choice'] and s['choice'] != kept['choice'] or s['turn'] != kept['turn']
                               or any(_pair_panel(pair) == p for pair in s['extra'] if pair not in kept['extra']
                                      or s['extra'][pair] != kept['extra'][pair]))
                    if ch is None or not applies or not check_rules.protected_kept(base, ch, p) \
                            or _more_signals(base, ch, arrows_in.get(p, ()), near_too=False):
                        continue
                    key = check_rules.panel_key(ch, p, arrows_in.get(p, ()))
                    if key < picks[p][0]:
                        picks[p] = (key, c)
        pick(pool)
        still = [p for p in panels if picks[p][0][0] > 0]
        if still:
            pick(add(ranks(still, FIRST_RANKS[0] + 1, FIRST_RANKS[1])))
        chosen = {p: c for p, (_, c) in picks.items() if c is not None}
        if chosen:
            choice, extra, turn = {}, {}, kept['turn']
            for p, c in chosen.items():
                s = c[0]
                if p in s['choice'] and s['choice'] != kept['choice']:
                    choice[p] = s['choice'][p]
                extra.update({pair: v for pair, v in s['extra'].items() if _pair_panel(pair) == p})
                turn = turn or s['turn']
            joined = with_(choice=choice, extra=extra, turn=turn)
            note = 'first layout of panel %s: ' % ', '.join(sorted(chosen)) + '; '.join(dict.fromkeys(c[2] for c in chosen.values()))
            same = next((c for c in pool if c[0] == joined), None)
            if same is None:
                try:
                    resolved = laid_out(joined)
                    add([(joined, resolved, note)])
                except Exception as exc:
                    notes.append('first layout: %s: %s' % (type(exc).__name__, exc))
                same = next((c for c in pool if c[0] == joined), None)
            singles = [c for c in pool if c[4] is not None and check_rules.protected_kept(base, c[4])
                       and not _more_signals(base, c[4], near_too=False)]
            best = min(singles, key=lambda c: check_rules.figure_key(c[4]) + (pool.index(c),), default=None)
            if same is not None and same[4] is not None and check_rules.protected_kept(base, same[4]) \
                    and not _more_signals(base, same[4], near_too=False) and (
                    best is None or check_rules.figure_key(same[4]) <= check_rules.figure_key(best[4])):
                best = same
            if best is not None and check_rules.figure_key(best[4]) < check_rules.figure_key(base) \
                    and not _closer(base, best[4]):
                kept = best[0]
                cur_fig, cur, cur_job, cur_notes = best[3], best[4], (best[1], options), [best[2]]
    for _ in range(SECOND_ROUNDS):
        if not (_retryable(cur) and set(cur['failed']) & (set(SETTLE_CHECKS) | layout_repair.KINDS)) \
                or DRAW_BUDGET['left'] <= 0:
            break
        put(kept)
        jobs = _in_turn([_layout_moves(spec, cur_fig, cur), _branch_turns(cur_fig, cur), _pair_moves(cur_fig, cur)],
                        SECOND_SIZE, notes)
        if not jobs:
            break
        found = _score([(r, wrap(o)) for r, o, _, _ in jobs], out, fig, draw_args, stats)
        best = None
        for i, ((r, o, note, tilt), (f, ch, _)) in enumerate(zip(jobs, found)):
            if ch is None or not check_rules.protected_kept(cur, ch) or _closer(cur, ch) or _more_signals(cur, ch):
                continue
            key = check_rules.figure_key(ch) + (tilt, i)
            if key[:4] < check_rules.figure_key(cur) and (best is None or key < best[0]):
                best = (key, f, ch, (r, o), note)
        if best is None:
            break
        cur_fig, cur, cur_job = best[1], best[2], best[3]
        cur_notes = cur_notes + [best[4]]
    put(kept)
    if cur_job is None:
        octet_draw.make_pngs(out, check_rules.load_state(out)['resolved'], **draw_args)
        return fig, result, notes
    draw(cur_job[0], out, options=cur_job[1], **draw_args)
    drawn = check_rules.load_figure(out)
    known = set(fig.resolved.get('notes', []))
    notes += cur_notes + [n for n in cur_job[0].get('notes', []) if n not in known]
    return drawn, check_rules.run_checks(drawn), notes


def _local_arrows(fig, result):
    """The local curved arrows (a bond's electrons moving onto one of its own atoms, or an atom's pair moving into one of
    its own bonds) that come close to another arrow or to the letters of an atom that is neither their start nor end (an
    arrows_clear warning, two arrows touching, or a loop), with the local arrows that share an atom with them."""
    near = set()
    for w in result['checks'].get('arrows_clear', {}).get('warnings', []):
        if w.kind == 'arrow':
            near.update(w.arrows[:2])
        elif w.kind == 'label':
            near.add(w.arrows[0])
    for x in result['checks'].get('overlap_arrow_arrow', {}).get('findings', []):
        if x.kind == 'touch':
            near.update(x.arrows[:2])
    for x in result['checks'].get('arrows_shape', {}).get('findings', []):
        if x.kind == 'loop':
            near.add(x.arrows[0])
    local = {}
    for panel in fig.resolved['panels']:
        for c in panel['curved']:
            a, b = c['from'], c['to']
            if (a['kind'] == 'bond' and b['kind'] == 'atom' and b['refs'][0] in a['refs']) or \
                    (a['kind'] == 'atom' and b['kind'] == 'bond' and a['refs'][0] in b['refs']):
                local[c['id']] = set(a['refs']) | set(b['refs'])
    chosen = {i for i in near if i in local}
    return sorted(chosen | {i for i, atoms in local.items() if any(atoms & local[j] for j in chosen)})


ROOM_PT = 5.0           # the letters of two atoms that are not bonded, and a charge circle and another atom's letters or
                        # bonds, keep this apart (check_rules.LETTER_CLEAR_PT); two bonded atoms' labels are left to the
                        # label-bond checks
ROOM_MARK_PT = 3.0      # the other marks (numbers, lone-pair and radical dots) of two atoms of one molecule keep this apart
ROOM_CHECKED = 5.0      # a pair the checks fail (closer than ROOM_PT) counts its shortfall this many times, so that it is
                        # parted first and a small shortfall of it is still worth a drawing
ROOM_RATIOS = (1.1, 1.2, 1.3, check_rules.RULES["STRETCH_CAP"])   # a bond grown to part them reaches one of these many standard lengths (the least
                                    # growth among the best predictions; rules.STRETCH_CAP is the last)


ROOM_DRAWS = 10         # drawings of the room fix per run, apart from MAX_RETRY_DRAWS
ROOM_DRAWS_FAILED = 16  # the same when the checks fail
ROOM_BATCH = 4          # room candidates drawn at once, the best predicted first
ROOM_PAIRS = 6          # crowded pairs (tightest first) whose connecting bonds may grow
ROOM_SHARE = 2          # options of one batch that grow the same bond, at most
ROOM_BLOCKERS = 2       # pairs a growth would bring closer whose own bonds may grow with it
ROOM_HELD = 8           # such blocked growths tried with those bonds


def _room_ink(fig, sids=None):
    """The ink the room measure reads, of the species sids (all when None): boxes of labels, charge circles, numbers,
    lone pairs and radical dots [(atom, kind, box)] and the drawn bond segments [(atom, atom, points)]."""
    def mine(ref):
        return sids is None or ref.rsplit(':', 1)[0] in sids
    items = []
    for ref, pieces in (fig.report.get('pieces') or {}).items():
        if mine(ref):
            items += [(ref, 'label', tuple(q['box'])) for q in pieces if q.get('box')]
    for c in fig.report.get('charges') or []:
        if c.get('kind') == 'circle' and c.get('center') and mine(c['ref']):
            r = (c.get('outer_d') or 7.4) / 2
            items.append((c['ref'], 'circle', (c['center'][0] - r, c['center'][1] - r, c['center'][0] + r, c['center'][1] + r)))
    items += [(n['ref'], 'number', tuple(n['box'])) for n in fig.report.get('numbers') or [] if n.get('box') and mine(n['ref'])]
    for pair in fig.report.get('lone_pairs') or []:
        dots = [d for d in pair.get('dots') or [] if d]
        if dots and pair.get('ref') in fig.atoms and mine(pair['ref']):
            r = pair.get('radius') or 0.9
            items.append((pair['ref'], 'pair', (min(d[0] for d in dots) - r, min(d[1] for d in dots) - r,
                                                max(d[0] for d in dots) + r, max(d[1] for d in dots) + r)))
    for mark in fig.report.get('radicals') or []:
        c, r = mark.get('center_pt'), mark.get('radius_pt') or 0.9
        if c and mark.get('ref') in fig.atoms and mine(mark['ref']):
            items.append((mark['ref'], 'radical', (c[0] - r, c[1] - r, c[0] + r, c[1] + r)))
    segs = []
    for shape in fig.scene()['bonds']:              # the drawn ink: a wedge is wider at its end
        owner = shape.owner if isinstance(shape.owner, tuple) else None
        if not owner or owner[0] != 'bond' or len(owner[1]) != 2:
            continue
        a, b = owner[1]
        if a in fig.atoms and b in fig.atoms and a.rsplit(':', 1)[0] == b.rsplit(':', 1)[0] and mine(a):
            segs.append((a, b, [(p[0] + (q[0] - p[0]) * t / 4, p[1] + (q[1] - p[1]) * t / 4)
                                for p, q in shape.segs for t in range(5)]))
    return items, segs


def _mark_gap(fig, x, kind, box, own=False):
    """Gap from a number or charge-circle box to atom x as the checks read it (number_place, charge_own_atom): a circle
    from its center less its radius to the glyphs of x's label or to its point; a number to the symbol letter of its own
    atom, else to the glyphs of x's label or to its point."""
    if kind == 'circle':
        c, r = ((box[0] + box[2]) / 2.0, (box[1] + box[3]) / 2.0), (box[2] - box[0]) / 2.0
        parts = fig.label_parts(x) if fig.labeled(x) else []
        if parts:
            return min(check_rules.pt_box_gap(c, b) for b in parts) - r
        return math.dist(c, fig.xy(x)) - r
    if own:
        sym = fig.symbol_box(x)
        return check_rules.box_gap(box, sym) if sym is not None else check_rules.pt_box_gap(fig.xy(x), box)
    return fig.gap_to_atom(box, x)


def _room_gaps(fig, items, segs, shift=None, failing=None):
    """{(atom, atom): gap pt} of the ink of two atoms of one molecule standing less than ROOM_PT apart: the boxes of labels,
    circles, numbers, lone pairs and radical dots against each other (two bonded atoms included, but not their two labels,
    whose gap is the bond's visible line) and against the molecule's bonds that the atom does not end (nor, for a label, a
    bonded atom), a bond named by its nearer end.  shift {atom: (dx, dy)} moves an atom's ink first,
    a bond's ink moving with its two ends in proportion.  failing, a dict, gets the counted shortfall of each pair the
    checks fail."""
    shift, zero = shift or {}, (0.0, 0.0)
    bonded = {frozenset((b['a'], b['b'])) for b in fig.bonds}
    letters = {o for o, k, t, _ in fig.texts() if k == 'label' and o and any(ch.isalpha() for ch in t)
               and not fig.atoms.get(o, {}).get('ts')}
    nbr = collections.defaultdict(set)              # two atoms bonded to one atom: their letters need ROOM_MARK_PT only
    for b in fig.bonds:
        nbr[b['a']].add(b['b'])
        nbr[b['b']].add(b['a'])
    boxes = []
    for ref, kind, box in items:
        dx, dy = shift.get(ref, zero)
        boxes.append((ref, kind, (box[0] + dx, box[1] + dy, box[2] + dx, box[3] + dy)))
    out = {}
    def note(ra, rb, g, need=ROOM_MARK_PT):
        # stored as the gap that falls as far short of ROOM_PT as g falls short of need (ROOM_CHECKED times for a pair
        # the checks fail)
        key = tuple(sorted((ra, rb)))
        g = ROOM_PT - (need - g) * (ROOM_CHECKED if need == ROOM_PT else 1.0)
        if g < ROOM_PT and g < out.get(key, 1e9):
            out[key] = g
            if failing is not None and need == ROOM_PT:
                failing[key] = ROOM_PT - g
    def disk(box):
        return ((box[0] + box[2]) / 2, (box[1] + box[3]) / 2), (box[2] - box[0]) / 2
    for (ra, ka, a), (rb, kb, b) in itertools.combinations(boxes, 2):
        if ra != rb and ra.rsplit(':', 1)[0] == rb.rsplit(':', 1)[0] \
                and not (ka == kb == 'label' and frozenset((ra, rb)) in bonded):
            if ka == kb == 'label':                   # as check_rules.det_overlap_text_text measures it
                note(ra, rb, check_rules.box_gap(a, b), ROOM_MARK_PT if nbr[ra] & nbr[rb] else ROOM_PT)
            elif {ka, kb} == {'circle', 'label'}:     # as check_rules.det_overlap_charge measures it
                c, r = disk(a if ka == 'circle' else b)
                note(ra, rb, check_rules.pt_box_gap(c, b if ka == 'circle' else a) - r, ROOM_PT)
            else:
                note(ra, rb, max(a[0] - b[2], b[0] - a[2], a[1] - b[3], b[1] - a[3]))
    for a, b, pts in segs:
        da, db = shift.get(a, zero), shift.get(b, zero)
        (ax, ay), (bx, by) = fig.xy(a), fig.xy(b)
        if da != db:
            ll = (bx - ax) ** 2 + (by - ay) ** 2 or 1.0
            moved = []
            for x, y in pts:
                t = min(1.0, max(0.0, ((x - ax) * (bx - ax) + (y - ay) * (by - ay)) / ll))
                moved.append((x + da[0] + t * (db[0] - da[0]), y + da[1] + t * (db[1] - da[1]), t))
        else:
            moved = [(x + da[0], y + da[1], 0.0 if (x - ax) ** 2 + (y - ay) ** 2 <= (x - bx) ** 2 + (y - by) ** 2 else 1.0)
                     for x, y in pts]
        lo_x, hi_x = min(p[0] for p in moved), max(p[0] for p in moved)
        lo_y, hi_y = min(p[1] for p in moved), max(p[1] for p in moved)
        sid = a.rsplit(':', 1)[0]
        for ref, kind, box in boxes:
            if ref.rsplit(':', 1)[0] != sid or ref in (a, b):
                continue
            if kind == 'label' and (frozenset((ref, a)) in bonded or frozenset((ref, b)) in bonded):
                continue
            if max(box[0] - hi_x, lo_x - box[2], box[1] - hi_y, lo_y - box[3]) >= ROOM_PT:
                continue
            if kind == 'circle':                      # a ring against a bond of another atom (det_overlap_charge)
                c, r = disk(box)
                g, t = min((math.hypot(x - c[0], y - c[1]) - r, t) for x, y, t in moved)
                note(ref, a if t < 0.5 else b, g, ROOM_PT)
                continue
            g, t = min((check_rules.pt_box_gap((x, y), box), t) for x, y, t in moved)
            # an atom's letters keep LETTER_CLEAR_PT from such a bond (check_rules.det_overlap_text_bond); other marks
            # ROOM_MARK_PT
            note(ref, a if t < 0.5 else b, g, ROOM_PT if kind == 'label' and ref in letters else ROOM_MARK_PT)
    # a number or charge circle that the checks find nearer another atom of its molecule than its own (decided on the
    # figure as drawn) has no seat by its own atom: the other atoms' marks and labels within reach of that atom (the
    # mark's size plus ROOM_PT on either side) take the room it needs, each crowding the pair by how far inside it stands
    for (ref, kind, box), (_, _, drawn) in zip(boxes, items):
        if kind not in ('number', 'circle'):
            continue
        sid = ref.rsplit(':', 1)[0]
        own0 = _mark_gap(fig, ref, kind, drawn, own=True)
        if not any(_mark_gap(fig, x, kind, drawn) < own0 for x in fig.atoms if x != ref and x.rsplit(':', 1)[0] == sid):
            continue
        reach = max(drawn[2] - drawn[0], drawn[3] - drawn[1]) + 2 * ROOM_MARK_PT
        d = shift.get(ref, zero)
        at = (fig.xy(ref)[0] + d[0], fig.xy(ref)[1] + d[1])
        for other, _, ob in boxes:
            if other != ref and other.rsplit(':', 1)[0] == sid:
                g = check_rules.pt_box_gap(at, ob)
                if g < reach:
                    note(ref, other, ROOM_MARK_PT - (reach - g))
    return out


def _room_need(fig, was):
    """How far a room candidate must lower the summed shortfall was: 0.5 pt (to zero when it is less), or less when
    that parts the least crowded pair the checks fail (a pair 0.1 pt short counts 0.5 pt)."""
    failing = {}
    _room_gaps(fig, *_room_ink(fig), failing=failing)
    need = min(0.5, was)
    return min(need, min(failing.values()) - 1e-6) if failing else need


def _crowded(fig):
    """Pairs of ink of two atoms of one molecule standing less than ROOM_PT apart: [(gap pt, atom, atom)], tightest first."""
    return sorted((g, a, b) for (a, b), g in _room_gaps(fig, *_room_ink(fig)).items())


def _room_options(fig, crowd, done):
    """Bond growths predicted to give the crowded pairs room, from the drawn ink moved as the backend's stretchBonds
    moves it: (summed shortfall now, [(predicted shortfall, growth pt, [(atom, atom, moving atom, ratio)])] best first).
    An open-chain bond on the way between a crowded pair grows to one of ROOM_RATIOS standard lengths, either side moving;
    one or two bonds at once.  A growth that brings any pair of the molecule closer below ROOM_PT is left out."""
    import layout
    sids = {a.rsplit(':', 1)[0] for _, a, _ in crowd}
    items, segs = _room_ink(fig, sids)
    base = _room_gaps(fig, items, segs)
    layout_gap_pt = layout.SPECIES_GAP * fig.bond_pt
    adj = collections.defaultdict(set)
    for p in fig.resolved['panels']:
        for bd in p['bonds']:
            if bd['a'] in fig.atoms and bd['b'] in fig.atoms and bd['a'].rsplit(':', 1)[0] == bd['b'].rsplit(':', 1)[0]:
                adj[bd['a']].add(bd['b'])
                adj[bd['b']].add(bd['a'])

    def side(start, cut):
        seen, stack = {start}, [start]
        while stack:
            x = stack.pop()
            for y in adj[x]:
                if not (x == start and y == cut) and y not in seen:
                    seen.add(y)
                    stack.append(y)
        return seen
    def path_singles(a, b, seen, gap=ROOM_PT):
        out = []
        prev, queue = {a: None}, [a]
        while queue:
            x = queue.pop(0)
            for y in adj[x]:
                if y not in prev:
                    prev[y] = x
                    queue.append(y)
        if b not in prev:
            return out
        path = [b]
        while prev[path[-1]] is not None:
            path.append(prev[path[-1]])
        for u, v in zip(path, path[1:]):
            if frozenset((u, v)) in seen:
                continue
            seen.add(frozenset((u, v)))
            su = side(u, v)
            if v in su:                                 # a ring bond keeps its length
                continue
            whole = {r for r in fig.atoms if r.rsplit(':', 1)[0] == u.rsplit(':', 1)[0]}
            line = visible.get(frozenset((u, v))) if fig.labeled(u) and fig.labeled(v) else None
            for moving, anchor, atoms in ((u, v, su), (v, u, whole - su)):
                (x0, y0), (x1, y1) = fig.xy(anchor), fig.xy(moving)
                length = math.hypot(x1 - x0, y1 - y0) or 1.0
                for ratio in ROOM_RATIOS:
                    grow = ratio * fig.bond_pt - length
                    # beyond the checks' STRETCH_MAX, which the length checks warn of unless it is a two-label bond
                    # whose line still shows no more than LINE_SHOW, only for a pair whose ink collides (counted ROOM_PT
                    # or more short); a slightly crowded pair keeps the bond within the checks
                    if ratio > check_rules.STRETCH_MAX + 1e-9 and gap > 0 and (
                            line is None or line + grow > check_rules.LINE_SHOW * fig.bond_pt):
                        continue
                    if grow > 0.02 * fig.bond_pt:
                        d = ((x1 - x0) / length * grow, (y1 - y0) / length * grow)
                        out.append(((u, v, moving, ratio), {r: d for r in atoms}, grow))
        return out
    visible = {frozenset((r['a'], r['b'])): r['visible'] for r in fig.report.get('bonds') or [] if r.get('visible') is not None}
    singles, seen = [], set(done)
    for g, a, b in crowd[:ROOM_PAIRS]:
        singles += path_singles(a, b, seen, g)

    def shortfall(choice):
        """(summed shortfall, pairs brought closer) of the choice's growths applied together."""
        shift = {}
        for _, moves, _ in choice:
            for r, (dx, dy) in moves.items():
                x, y = shift.get(r, (0.0, 0.0))
                shift[r] = (x + dx, y + dy)
        gaps = _room_gaps(fig, items, segs, shift)
        worse = [k for k, g in gaps.items() if g < base.get(k, ROOM_PT) - 0.1]
        return sum(ROOM_PT - g for k, g in gaps.items() if k not in worse), worse

    # the ink of the other molecules of each panel as points (label boxes by their corners, edges and middle), and the
    # hydrogen-bonded atoms, whose pairs the species gap leaves out
    all_items, all_segs = _room_ink(fig)
    hb_atoms = {r for h in fig.hbonds for r in h[:2]}
    def box_points(b):
        xs, ys = (b[0], (b[0] + b[2]) / 2, b[2]), (b[1], (b[1] + b[3]) / 2, b[3])
        return [(x, y) for x in xs for y in ys]
    ink_pts = collections.defaultdict(list)       # species -> [(atom, (x, y))]
    for r, _, b in all_items:
        ink_pts[r.rsplit(':', 1)[0]] += [(r, q) for q in box_points(b)]
    for a, b, pts in all_segs:
        ink_pts[a.rsplit(':', 1)[0]] += [(a, q) for q in pts]
    near_cache = {}
    def nears_other(single):
        """True when the single growth brings its moved atoms' ink within SPECIES_GAP of another molecule of the panel,
        closer than before."""
        key = single[0]
        if key not in near_cache:
            moves = single[1]
            sid = next(iter(moves)).rsplit(':', 1)[0]
            pid = sid.split('.', 1)[0]
            mine = [(r, q) for r, q in ink_pts[sid] if r in moves and r not in hb_atoms]
            theirs = [q for s, rows in ink_pts.items() if s != sid and s.split('.', 1)[0] == pid
                      for r, q in rows if r not in hb_atoms]
            hit = False
            if mine and theirs:
                P = np.array([q for _, q in mine])
                D = np.array([moves[r] for r, _ in mine])
                Q = np.array(theirs)
                before = np.sqrt(((P[:, None] - Q[None]) ** 2).sum(-1)).min()
                after = np.sqrt((((P + D)[:, None] - Q[None]) ** 2).sum(-1)).min()
                hit = after < layout_gap_pt and after < before - 0.5
            near_cache[key] = hit
        return near_cache[key]

    def predict(choice):
        if any(nears_other(s) for s in choice):
            return None
        short, worse = shortfall(choice)      # the shortfall of the pairs not brought closer
        return None if worse else short
    scored, was_now = [], sum(ROOM_PT - g for g in base.values())
    def sign(choice):           # the growth itself; which side moves changes the molecule's place, not its shape
        return tuple(sorted((tuple(sorted(s[0][:2])), s[0][3]) for s in choice))
    def order(rows):            # best first: least shortfall, least growth, fewest atoms moved
        return sorted(rows, key=lambda x: (round(x[0], 2), x[1], sum(len(s[1]) for s in x[2])))
    for s in singles:
        p = predict([s])
        if p is not None:
            scored.append((p, s[2], [s]))
    top, signs = [], set()
    for row in order(scored):
        if sign(row[2]) not in signs and len(top) < 6:
            signs.add(sign(row[2]))
            top.append(row[2][0])
    for x, y in itertools.combinations(top, 2):
        if frozenset(x[0][:2]) != frozenset(y[0][:2]):
            p = predict([x, y])
            if p is not None:
                scored.append((p, x[2] + y[2], [x, y]))
    # a growth that would part the crowded pairs but brings another pair closer (a carboxylate pushed toward a phosphate):
    # together with a growth on the way between that other pair, which moves it away first
    held, blockers = [], collections.Counter()
    for s in singles:
        short, worse = shortfall([s])
        if worse and short < was_now and not any(k in base for k in worse):
            held.append((short, s))
            blockers.update(worse)
    clearing, seen2 = [], set()
    for (a, b), _ in blockers.most_common(ROOM_BLOCKERS):
        clearing += path_singles(a, b, seen2)
    for _, s in sorted(held, key=lambda x: x[0])[:ROOM_HELD]:
        for c in clearing:
            if frozenset(s[0][:2]) != frozenset(c[0][:2]):
                p = predict([s, c])
                if p is not None:
                    scored.append((p, s[2] + c[2], [s, c]))
    # panels part their pairs independently: the best (then the second best) growth of every panel in one drawing
    by_panel = collections.OrderedDict()
    for p, _, c in order([row for row in scored if len(row[2]) == 1]):
        if p < was_now - 0.05:
            by_panel.setdefault(c[0][0][0].split('.', 1)[0], []).append(c[0])
    if len(by_panel) > 1:
        for k in range(2):
            combo = [rows[min(k, len(rows) - 1)] for rows in by_panel.values()]
            p = predict(combo)
            if p is not None:
                scored.append((p, sum(s[2] for s in combo), combo))
    first, later, signs = [], [], set()
    for row in order(scored):   # each growth once with its fewest atoms moved, then the other sides
        (later if sign(row[2]) in signs else first).append(row)
        signs.add(sign(row[2]))
    return sum(ROOM_PT - g for g in base.values()), [(p, g, [s[0] for s in c]) for p, g, c in first + later]


def _new_stereo(result, checked):
    """A stereochemistry finding the candidate has and the kept drawing has not (an input's own error stays in both)."""
    return not set(checked['checks']['stereochemistry']['findings']) <= set(result['checks']['stereochemistry']['findings'])


def _room_job(fig, saved, grown):
    """A room candidate's (resolved, options): the bonds grown (all rounds so far) drawn by stretchBonds; the label
    alignments kept everywhere; the charge seats kept but at the grown bonds' ends, where the ring is seated again together
    with its atom's number on the longer bond; the arrows and numbers of the panels with a grown bond placed again."""
    pids = {u.split('.', 1)[0] for u, _, _, _ in grown}
    ends = {x for u, v, _, _ in grown for x in (u, v)}
    resolved = copy.deepcopy(fig.resolved)
    atoms = {x['ref']: x for p in resolved['panels'] for x in p['atoms']}
    for kept in saved.get('atoms', []):
        if kept['ref'] in atoms:
            atoms[kept['ref']]['native_align'] = kept.get('align')
            if kept['ref'] in ends:
                atoms[kept['ref']].pop('charge_angle', None)       # an earlier retry may have held it in the resolved figure
            elif kept.get('charge_angle') is not None:
                atoms[kept['ref']]['charge_angle'] = kept['charge_angle']
    mine = {c['id'] for p in resolved['panels'] if p['id'] in pids for c in p['curved']}
    return resolved, {'repairNumbers': True, 'repairArrows': True,
                      'stretchBonds': [{'a': u, 'b': v, 'move': m, 'ratio': r} for u, v, m, r in grown],
                      'fixedCurved': _fixed_curved(saved, lambda i: i not in mine),
                      'fixedNumbers': {n['ref']: n for n in saved.get('numbers', []) if n['ref'].split('.', 1)[0] not in pids}}


def _room_pick(jobs, out, fig, result, draw, draw_args, stats):
    """Draws the room candidates side by side and adopts the one with the least shortfall among those with no detector
    gaining a finding, no stereo finding, no two molecules or arrows coming closer, no pair of ink coming closer below
    ROOM_PT, and the summed shortfall lowered as far as _room_need asks: (figure, checks, index) or None."""
    before = _room_gaps(fig, *_room_ink(fig))
    was, counts = sum(ROOM_PT - g for g in before.values()), _counts(result)
    need = _room_need(fig, was)
    def choose(drawn):
        best = None
        for k, (cand, checked, error) in enumerate(drawn):
            if error or cand is None:
                continue
            after = _counts(checked)
            if any(after.get(n, 0) > counts.get(n, 0) for n in set(after) | set(counts)) \
                    or _new_stereo(result, checked) or _closer(result, checked) or _tighter(result, checked):
                continue
            gaps = _room_gaps(cand, *_room_ink(cand))
            if any(g < before.get(key, ROOM_PT) - 0.1 for key, g in gaps.items()):
                continue
            short = sum(ROOM_PT - g for g in gaps.values())
            if short <= was - need and (best is None or (short, k) < best):
                best = (short, k)
        return None if best is None else best[1]
    for k, (cand, checked, ok, _) in enumerate(_candidates(jobs, out, fig, draw, draw_args, None, stats, 'retry_room',
                                                            choose=choose)):
        if ok:
            return cand, checked, k
    return None


TEXT_SEATS = 4          # places of a moved free text drawn at once
TEXT_CLEAR_PT = 2.0     # a moved free text keeps this much from letters and ink


def _text_hits(result):
    """The free texts named in failed overlap findings with a letter or a bond."""
    names = set()
    for name in ('overlap_text_text', 'overlap_text_bond'):
        if name in result['failed']:
            for x in result['checks'][name]['findings']:
                if not x.startswith('names '):
                    names.update(x.texts)
    return names


def retry_texts(out, fig, result, draw, draw_args, stats):
    """A free text drawn on a letter or a bond (the layout placed it by its estimate of the labels; the drawing may set an
    H below its atom): the text moves to the free places nearest it around its atom, measured on the drawing
    (TEXT_CLEAR_PT from letters and ink, TEXT_APART_BONDS from other names), TEXT_SEATS drawn at once; the drawing with
    the fewest failed checks, then findings, is kept when it has fewer than now and no new stereo finding."""
    names = _text_hits(result)
    if not names:
        return fig, result, []
    bpt, sc = fig.bond_pt, fig.scene()
    ink = sc['bonds'] + sc['marks'] + [s for _, shapes in sc['arrows'] for s in shapes]
    items = fig.texts()
    drawn = [t for t in fig.report['texts'] if t.get('box') and t['text'] in names and t.get('role') != 'residue']
    def clear(box, own):
        shape = check_rules.box_shape(box)
        for owner, kind, text, b in items:
            if tuple(b) == tuple(own):
                continue
            need = TEXT_CLEAR_PT if kind in ('label', 'number') else check_rules.TEXT_APART_BONDS * bpt
            if check_rules.box_gap(box, b) < need:
                return False
        return all(check_rules.shape_clear(shape, s) >= TEXT_CLEAR_PT for s in ink)
    jobs = []
    for p in fig.resolved['panels']:
        for i, t in enumerate(p['texts']):
            if t['text'].replace('\n', '') not in names or t['text'] == '+':     # a drawn text reads its lines run together
                continue
            w = h = None
            for d in drawn:              # the drawn box of this text: the one whose middle is at its place
                b = d['box']
                shift = {'center': 0.0, 'left': (b[2] - b[0]) / 2.0, 'right': -(b[2] - b[0]) / 2.0}.get(t['align'], 0.0)
                if abs((b[0] + b[2]) / 2.0 - (t['x'] * bpt + shift)) < 1.0 and abs((b[1] + b[3]) / 2.0 - t['y'] * bpt) < 3.0:
                    w, h, own = b[2] - b[0], b[3] - b[1], b
                    break
            if w is None or clear(own, own):
                continue
            here = ((own[0] + own[2]) / 2.0, (own[1] + own[3]) / 2.0)
            at = fig.xy(t['near']) if t.get('near') in fig.atoms else here
            seats = []
            for k in range(24):
                u = (math.cos(math.radians(15 * k)), math.sin(math.radians(15 * k)))
                for dd in (0.6, 0.9, 1.2, 1.6, 2.0, 2.5):
                    c = (at[0] + u[0] * (dd * bpt + abs(u[0]) * w / 2.0), at[1] + u[1] * (dd * bpt + abs(u[1]) * h / 2.0))
                    box = (c[0] - w / 2.0, c[1] - h / 2.0, c[0] + w / 2.0, c[1] + h / 2.0)
                    if clear(box, own):
                        seats.append((math.hypot(c[0] - here[0], c[1] - here[1]), c))
            for _, c in sorted(seats)[:TEXT_SEATS]:
                shift = {'center': 0.0, 'left': w / 2.0, 'right': -w / 2.0}.get(t['align'], 0.0)
                resolved = copy.deepcopy(fig.resolved)
                moved = resolved['panels'][[q['id'] for q in resolved['panels']].index(p['id'])]['texts'][i]
                moved['x'], moved['y'] = (c[0] - shift) / bpt, c[1] / bpt
                jobs.append((resolved, _repair_options(fig, result)))
    if not jobs:
        return fig, result, []
    def rank(checked):
        return len(checked['failed']), sum(len(c['findings']) for c in checked['checks'].values())
    def choose(found):
        ok = [(rank(ch), k) for k, (_, ch, e) in enumerate(found) if e is None and ch is not None
              and not _new_stereo(result, ch) and rank(ch) < rank(result)]
        return min(ok)[1] if ok else None
    drawn = _candidates(jobs[:TEXT_SEATS * 2], out, fig, draw, draw_args, None, stats, 'retry_texts', choose=choose,
                        budget=False)
    pick = next((k for k, d in enumerate(drawn) if d[2]), None)
    if pick is None:
        return fig, result, []
    return drawn[pick][0], drawn[pick][1], ['free text %s moved clear of the drawn letters' % ', '.join(
        repr(n) for n in sorted(names))]


def _room_only(result):
    """True when every failed finding is a gap that bond growth can widen: two atoms' letters, or an atom's letters and
    a bond, closer than check_rules.LETTER_CLEAR_PT, or a charge circle clear of other ink but closer than that."""
    for name in result['failed']:
        for x in result['checks'][name]['findings']:
            if name in ('overlap_text_text', 'overlap_text_bond') and x.kind == 'letters near':
                continue
            if name == 'overlap_charge' and x.kind in ('circle', 'circle-bond') and x.value >= check_rules.CHARGE_CLEAR_PT:
                continue
            return False
    return bool(result['failed'])


def retry_room(out, fig, result, draw, draw_args, stats, grown=()):
    """Marks of two atoms of one molecule (labels, charge circles, numbers, lone pairs, radical dots; bonded atoms included)
    that stand less than ROOM_PT apart, whether the checks pass or fail:
    the bond growths predicted to part them best (_room_options) drawn ROOM_BATCH at a time (no bond grown by more than
    ROOM_SHARE of one batch), ROOM_DRAWS drawings in all; a batch is drawn only when its best prediction lowers the
    shortfall as far as _room_need asks, and a batch that gives no more room is followed by the next growths.  When no growth is left,
    an atom of a crowded pair whose label writes H has that H drawn on each other side (left, right, and for an atom of
    two or more bonds above and below)."""
    notes, grown, tried = [], list(grown), set()
    DRAW_BUDGET['left'] = ROOM_DRAWS if result['ok'] else ROOM_DRAWS_FAILED
    def sign(choice):
        return tuple(sorted((tuple(sorted(c[:2])), c[3]) for c in choice))
    def align_jobs(crowd):
        saved = check_rules.load_state(out)['reload']
        kept = {a['ref']: a for a in saved.get('atoms', [])}
        nbonds = collections.Counter(r for b in fig.bonds for r in (b['a'], b['b']))
        jobs, sides = [], []
        for _, a, b in crowd[:ROOM_PAIRS]:
            for ref in (a, b):
                k = kept.get(ref)
                if not k or not k.get('h') or not k.get('align'):
                    continue
                for align in ('left', 'right', 'above', 'below') if nbonds[ref] >= 2 else ('left', 'right'):
                    if align == k['align'] or ('align', ref, align) in tried or (ref, align) in sides:
                        continue
                    job = _room_job(fig, saved, grown)
                    next(x for q in job[0]['panels'] for x in q['atoms'] if x['ref'] == ref)['native_align'] = align
                    jobs.append(job)
                    sides.append((ref, align))
        n = min(ROOM_BATCH, DRAW_BUDGET['left'])
        return jobs[:n], sides[:n]
    while DRAW_BUDGET['left'] > 0:
        crowd = _crowded(fig)
        if not crowd:
            break
        was, options = _room_options(fig, crowd, {frozenset(g[:2]) for g in grown})
        need = _room_need(fig, was)
        batch, uses = [], collections.Counter()
        for o in options:
            if o[0] > was - need or sign(grown + o[2]) in tried:
                continue
            bonds = [frozenset(c[:2]) for c in o[2]]
            if any(uses[b] >= ROOM_SHARE for b in bonds):
                continue
            uses.update(bonds)
            batch.append(o)
            if len(batch) >= min(ROOM_BATCH, DRAW_BUDGET['left']):
                break
        if batch and len(batch) >= min(ROOM_BATCH, DRAW_BUDGET['left']) and crowd[0][0] < ROOM_PT - ROOM_CHECKED * 0.01:
            # the tightest pair fails the checks: one place of the batch draws its H on another side, when it writes H
            jobs, sides = align_jobs(crowd[:1])
            if jobs:
                batch = batch[:-1]
                tried.update(('align',) + s for s in sides[:1])
                picked = _room_pick([_room_job(fig, check_rules.load_state(out)['reload'], grown + choice)
                                     for _, _, choice in batch] + jobs[:1], out, fig, result, draw, draw_args, stats)
                tried.update(sign(grown + o[2]) for o in batch)
                if picked is None:
                    continue
                fig, result, k = picked
                if k == len(batch):
                    LABEL_ALIGNS[sides[0][0]] = sides[0][1]
                    notes.append('room between crowded labels: H of %s drawn %s; shortfall %.1f -> %.1f pt' % (
                        sides[0][0], sides[0][1], was, _room_shortfall(fig)))
                else:
                    grown += batch[k][2]
                    notes.append('room between crowded labels: grew %s; shortfall %.1f -> %.1f pt' % (
                        ', '.join('%s-%s to %.1f' % (u, v, r) for u, v, _, r in batch[k][2]), was, _room_shortfall(fig)))
                continue
        if not batch:
            jobs, sides = align_jobs(crowd)
            if jobs:
                tried.update(('align',) + s for s in sides)
                picked = _room_pick(jobs, out, fig, result, draw, draw_args, stats)
                if picked is not None:
                    fig, result, k = picked
                    LABEL_ALIGNS[sides[k][0]] = sides[k][1]
                    notes.append('room between crowded labels: H of %s drawn %s; shortfall %.1f -> %.1f pt' % (
                        sides[k][0], sides[k][1], was, _room_shortfall(fig)))
                continue
            if not grown:
                notes.append('room between crowded labels (%s and %s, %.1f pt): no bond growth gives room' % (
                    crowd[0][1], crowd[0][2], crowd[0][0]))
            break
        tried.update(sign(grown + o[2]) for o in batch)
        saved = check_rules.load_state(out)['reload']
        picked = _room_pick([_room_job(fig, saved, grown + choice) for _, _, choice in batch],
                            out, fig, result, draw, draw_args, stats)
        if picked is None:
            if DRAW_BUDGET['left'] > 0:
                continue
            notes.append('room between crowded labels (%s and %s, %.1f pt): no drawing gave more room' % (
                crowd[0][1], crowd[0][2], crowd[0][0]))
            break
        fig, result, k = picked
        grown += batch[k][2]
        notes.append('room between crowded labels: grew %s; shortfall %.1f -> %.1f pt' % (
            ', '.join('%s-%s to %.1f' % (u, v, r) for u, v, _, r in batch[k][2]), was, _room_shortfall(fig)))
    return fig, result, notes, grown


GROW_RATIOS = (1.25, check_rules.RULES["STRETCH_CAP"])   # a crowded bond grows to these many standard lengths
GROW_DRAWS = 8


def retry_grow(out, fig, result, draw, draw_args, stats, grown=()):
    """A bond too crowded for what belongs at it: an arrow end off the middle of its bond, a short hook curling past
    its atom (arrows_ends), or a number nearer another atom than its own (number_place).  Open-chain bonds grow to
    GROW_RATIOS standard lengths, drawn side by side: for an arrow end, its bond together with the arrow's other bond
    when the two meet at one atom (that atom stays, the outer atoms move), then its bond alone, either side moving; for
    a hook, its bond, either side moving; for a number, each bond of its atom, the neighbour's side moving.  The drawing
    with the fewest findings is kept when it has fewer than now, no detector gains one and no two molecules come
    closer."""
    adj = collections.defaultdict(set)
    for p in fig.resolved['panels']:
        for bd in p['bonds']:
            if not bd.get('hbond'):
                adj[bd['a']].add(bd['b'])
                adj[bd['b']].add(bd['a'])
    def side(start, cut):
        seen, stack = {start}, [start]
        while stack:
            x = stack.pop()
            for y in adj[x]:
                if not (x == start and y == cut) and y not in seen:
                    seen.add(y)
                    stack.append(y)
        return seen
    def open_bond(a, b):
        return b in adj[a] and b not in side(a, b)
    curved = {c['id']: c for c in fig.curved}
    groups = []
    for x in result['checks'].get('arrows_ends', {}).get('findings', []):
        if x.kind == 'head past atom' and open_bond(x.atoms[1], x.atoms[0]):   # a short hook curling past its atom: room along its bond
            reached, other = x.atoms[:2]
            groups += [((other, reached, reached),), ((reached, other, other),)]
            continue
        if x.kind not in ('start off middle', 'end off middle') or not open_bond(*x.atoms[:2]):
            continue
        aid, end, (a, b) = x.arrows[0], x.kind.split()[0], x.atoms[:2]
        other = (curved.get(aid) or {}).get('from' if end == 'end' else 'to') or {}
        refs = other.get('refs', []) if other.get('kind') == 'bond' else []
        shared = set(refs) & {a, b}
        if len(refs) == 2 and len(shared) == 1:
            o = shared.pop()
            outer = [r for r in refs if r != o][0]
            if open_bond(o, outer):
                groups.append(((o, b if a == o else a, b if a == o else a), (o, outer, outer)))
        groups += [((a, b, b),), ((b, a, a),)]
    for n in ('delocalized_bonds', 'partial_dashes'):          # a dashed bond too short for three marks
        for x in result['checks'].get(n, {}).get('findings', []):
            if x.kind == 'fewer than three visible marks' and open_bond(*x.atoms[:2]):
                a, b = x.atoms[:2]
                groups += [((a, b, b),), ((b, a, a),)]
    for x in result['checks'].get('overlap_charge', {}).get('findings', []):
        if x.kind == 'circle-bond':                           # a charge circle on a bond of its own atom: room along its bonds
            ref = x.atoms[0]
            for nb in sorted(adj[ref], key=lambda r: (r not in x.atoms[1:3], r)):
                if open_bond(ref, nb):
                    groups.append(((ref, nb, nb),))
    for x in result['checks'].get('number_place', {}).get('findings', []):
        if x.kind != 'number nearer atom':
            continue
        ref, near = x.atoms[:2]
        for nb in sorted(adj[ref], key=lambda r: (r != near, fig.atoms.get(r, {}).get('el') == 'H', r)):
            if open_bond(ref, nb):
                groups.append(((ref, nb, nb),))
    choices, seen = [], set()
    for g in groups:
        for ratio in GROW_RATIOS:
            key = (frozenset(frozenset(e[:2]) for e in g), tuple(e[2] for e in g), ratio)
            if key not in seen:
                seen.add(key)
                choices.append([(u, v, mv, ratio) for u, v, mv in g])
    if not choices:
        return fig, result, []
    DRAW_BUDGET['left'] = GROW_DRAWS
    saved = check_rules.load_state(out)['reload']
    before = _counts(result)
    def choose(drawn):
        best = None
        for k, (cand, checked, error) in enumerate(drawn):
            if error or cand is None:
                continue
            after = _counts(checked)
            if any(after.get(n, 0) > before.get(n, 0) for n in set(after) | set(before)) or sum(after.values()) >= sum(before.values()) \
                    or _new_stereo(result, checked) or _closer(result, checked):
                continue
            if best is None or (sum(after.values()), k) < best:
                best = (sum(after.values()), k)
        return None if best is None else best[1]
    for k, (cand, checked, ok, _) in enumerate(_candidates([_room_job(fig, saved, list(grown) + c) for c in choices[:GROW_DRAWS]], out, fig, draw,
                                                            draw_args, None, stats, 'retry_grow', choose=choose)):
        if ok:
            return cand, checked, ['crowded bond: grew %s' % ', '.join('%s-%s to %.2f' % (u, v, r) for u, v, _, r in choices[k])]
    return fig, result, []


def _room_shortfall(fig):
    return sum(ROOM_PT - g for g, _, _ in _crowded(fig))


STRETCH_RATIOS = (1.05, 1.1, 1.15, 1.2)    # a local arrow's bond grows only as far as its short hook needs
HOOK_MAX_LEN = 0.85                        # bond lengths: a longer route is a wide arc, not a short hook
HOOK_AIM_DEG = 60                          # a hook's head turned further from its atom's center does not point at it


def _pinched_hooks(resolved):
    """The ids of the curved arrows from the pair of an atom drawn without a label into one of its own bonds whose other
    atom has a label.  The pair's dots stand close to the bare vertex and the label hides a third of the bond, so at the
    standard length the arrow's two ends come closer than a short hook needs (adapter.ts: 0.42 bond lengths) and the
    arrow can only loop; retry_short_hooks would grow the bond and draw the hook short after the first drawing."""
    labels = {a['ref']: a.get('label') for p in resolved['panels'] for a in p['atoms']}
    ids = []
    for panel in resolved['panels']:
        for c in panel['curved']:
            a, b = c['from'], c['to']
            if a['kind'] == 'atom' and b['kind'] == 'bond' and a['refs'][0] in b['refs'] and not labels.get(a['refs'][0]) \
                    and any(labels.get(r) for r in b['refs'] if r != a['refs'][0]):
                ids.append(c['id'])
    return ids


def _with_hooks(hooks, options):
    """The adapter options with the short hooks of hooks added: the arrow ids joined, the larger bond ratio."""
    out = dict(options or {})
    out['compactArrows'] = sorted(set(out.get('compactArrows') or ()) | set(hooks['compactArrows']))
    grown = out.get('stretchArrows') or {}
    out['stretchArrows'] = {'ids': sorted(set(grown.get('ids') or ()) | set(hooks['stretchArrows']['ids'])),
                            'ratio': max(grown.get('ratio') or 0, hooks['stretchArrows']['ratio'])}
    return out


def _clear_of_arrows(result, ids):
    """No arrows_clear warning (from another arrow or an atom's letters), touching arrows or loop names one of the arrows
    ids."""
    ids = set(ids)
    for w in result['checks'].get('arrows_clear', {}).get('warnings', []):
        if w.kind == 'arrow' and ids & set(w.arrows[:2]) or w.kind == 'label' and w.arrows[0] in ids:
            return False
    for x in result['checks'].get('overlap_arrow_arrow', {}).get('findings', []):
        if x.kind == 'touch' and ids & set(x.arrows[:2]):
            return False
    return not any(x.kind == 'loop' and x.arrows[0] in ids
                   for x in result['checks'].get('arrows_shape', {}).get('findings', []))


def _hooks_fit(fig, ids):
    """Each of the arrows ids is short (at most HOOK_MAX_LEN), and a head at a lettered atom points at that atom (turned
    at most HOOK_AIM_DEG from the direction to its center)."""
    for i in ids:
        if fig.routes.get(i, {}).get('length_bonds', HOOK_MAX_LEN + 1) > HOOK_MAX_LEN:
            return False
        c = next((c for c in fig.curved if c['id'] == i), None)
        r = next((r for r in fig.report['curved'] if r['id'] == i), None)
        if not c or not r or c['to']['kind'] != 'atom' or r['end'] is None or not fig.labeled(c['to']['refs'][0]):
            continue
        u, o = check_rules._head_dir(fig, i, r['end']), fig.xy(c['to']['refs'][0])
        v = (o[0] - r['end'][0], o[1] - r['end'][1])
        n = math.hypot(*v)
        if not u or not n or math.degrees(math.acos(max(-1.0, min(1.0, (u[0] * v[0] + u[1] * v[1]) / n)))) > HOOK_AIM_DEG:
            return False
    return True


def retry_short_hooks(out, fig, result, draw, draw_args, stats):
    """Redraw the local arrows that come close to another arrow as short hooks (adapter option compactArrows), at the
    standard bond length and with their bonds grown to each of STRETCH_RATIOS, side by side.  Keep the first of these
    (the shortest bonds first) whose hooks fit (_hooks_fit) and clear those arrows, else the
    standard-length one with short hooks; either only when no check gains a finding and the findings or the
    arrows_clear warnings fall.  Returns (figure, checks, the adapter options kept
    or {})."""
    ids = _local_arrows(fig, result)
    if not ids:
        return fig, result, {}
    before, warned = _counts(result), len(result['checks'].get('arrows_clear', {}).get('warnings', []))
    def accept(checked):
        after = _counts(checked)
        fewer = len(checked['checks'].get('arrows_clear', {}).get('warnings', []))
        return (all(after.get(n, 0) <= before.get(n, 0) for n in after) and not _closer(result, checked)
                and (sum(after.values()) < sum(before.values()) or fewer < warned))
    options = [{'compactArrows': ids}] + [{'compactArrows': ids, 'stretchArrows': {'ids': ids, 'ratio': r}} for r in STRETCH_RATIOS]
    def short(candidate):
        return _hooks_fit(candidate, ids)
    def choose(found):
        for k, (candidate, checked, error) in enumerate(found):
            if error is None and accept(checked) and _clear_of_arrows(checked, ids) and short(candidate):
                return k
        first, checked, error = found[0]           # no bond length clears them: the standard length
        return 0 if error is None and checked is not None and accept(checked) and short(first) else None
    results = _candidates([(fig.resolved, o) for o in options], out, fig, draw, draw_args, None, stats,
                          'retry_short_hooks', choose=choose)
    for opts, (candidate, checked, ok, _) in zip(options, results):
        if ok:
            return candidate, checked, opts
    return fig, result, {}


def _hook_note(short):
    ratio = short.get('stretchArrows', {}).get('ratio')
    return 'short hooks: %s%s' % (', '.join(short['compactArrows']), ' (bonds %.2f standard lengths)' % ratio if ratio else '')

def _run(spec_path, out_dir, png_width=None, octet_dir=None, node_modules=None, browser_cmd=None,
        draw=None, log=print, dpi=None):
    """The whole pipeline; returns (exit status, summary dict).  draw: the backend function (default octet_draw.draw)."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    for name in OUTPUTS:                        # the files of an earlier run in DIR
        if (out / name).is_file():
            (out / name).unlink()
    for scratch in list(out.glob('.retry-*')) + list(out.glob('.octet-*')):   # left by a run that was stopped
        shutil.rmtree(scratch, ignore_errors=True)
    times = {}
    stereo_lines = []
    t0 = time.time()
    try:
        spec = specutil.load_spec(spec_path)
        data, _ = specutil._read_json(spec_path)
        resolved = specutil.resolve(spec)
        if 'stereo' in check_rules.figure_features(resolved):
            stereo_lines = stereo.report(specutil.stereo_sources(spec), data)
    except specutil.SpecError as e:
        from spec_validation import inspect_spec
        try:
            data, _ = specutil._read_json(spec_path)
            _, sources = inspect_spec(data)
            stereo_lines = stereo.report(sources, data)
        except specutil.SpecError:
            pass
        _failed(out, 'input error', e.problems, [], times, log, stereo_lines)
        return 2, {'error': str(e)}
    except Exception as e:                      # layout errors (e.g. RDKit missing) are reported, not raised
        _failed(out, 'layout error', '%s: %s' % (type(e).__name__, e), [], times, log, stereo_lines)
        return 2, {'error': str(e)}
    _write_state(out, resolved=resolved)
    times['resolve'] = time.time() - t0
    notes = list(resolved.get('notes', []))     # kept in the state's summary with the result
    HOOK_SEATS['on'] = False
    LABEL_ALIGNS.clear()
    STRETCH_AT.clear()
    retry_counts = {stage: {'draws': 0} for stage in ('first_layout', 'retry_placements')}
    DRAW_BUDGET['left'] = MAX_RETRY_DRAWS
    preflight = check_rules.run_checks(check_rules.Figure(resolved, {}, {}, None), input_only=True)
    if not preflight['ok']:
        times['total'] = time.time() - t0
        lines = check_rules.summary_lines(preflight) + stereo_lines + ['RESULT: CHECKS FAILED', INPUT_NEXT]
        _write_state(out, checks={'result': preflight, 'times_s': times,
                                 'retry_counts': retry_counts}, summary=lines)
        for line in lines:
            log(line)
        return 1, {'ok': False, 'times_s': times, 'failed': preflight['failed']}
    t1 = time.time()
    native_backend = draw is None
    _progress('first drawing')
    # an arrow from a bare vertex's pair into its bond to a label is drawn as a short hook on its bond grown to the
    # largest of STRETCH_RATIOS from the first drawing on, every later drawing keeping it so
    pinched = _pinched_hooks(resolved) if native_backend else []
    early = {'compactArrows': pinched, 'stretchArrows': {'ids': pinched, 'ratio': STRETCH_RATIOS[-1]}} if pinched else {}
    draw_args = {'png_width': png_width, 'dpi': dpi, 'octet_dir': octet_dir, 'node_modules': node_modules,
                 'browser_cmd': browser_cmd}
    try:
        draw = draw or _backend()
        if early:
            notes.append(_hook_note(early))
            drawn_plain = draw
            def draw(resolved, dest, options=None, **kw):
                return drawn_plain(resolved, dest, options=_with_hooks(early, options), **kw)
        # the native backend's first drawing makes its PNGs only once first_layout keeps it
        draw(resolved, out, **dict(draw_args, **({'pngs': False} if native_backend else {})))
    except Exception as e:
        _failed(out, 'drawing failed', '%s: %s' % (type(e).__name__, e), notes, times, log, stereo_lines)
        return 2, {'error': str(e), 'times_s': times}
    times['draw'] = time.time() - t1
    t2 = time.time()
    try:
        fig = check_rules.load_figure(out)
        result = check_rules.run_checks(fig)
        if native_backend:
            fig, result, laid = first_layout(spec, out, fig, result, draw, draw_args,
                                             (lambda o: _with_hooks(early, o)) if early else (lambda o: o),
                                             retry_counts['first_layout'])
            notes.extend(laid)
            resolved = fig.resolved
        # the verdict of the first layout, before the fixes of arrows, numbers, texts and bond lengths
        first_drawing = {'failed': list(result['failed']),
                         'findings': {n: result['checks'][n]['findings'] for n in result['failed']},
                         'signals': list(result.get('signals', []))}
        short, hooks_fig = {}, None
        if native_backend:
            retry_counts['retry_short_hooks'] = {'draws': 0}
            fig, result, short = retry_short_hooks(out, fig, result, draw, {
                'png_width': png_width, 'dpi': dpi, 'octet_dir': octet_dir, 'node_modules': node_modules,
                'browser_cmd': browser_cmd}, retry_counts['retry_short_hooks'])
            hooks_fig = fig
            if short:
                notes.append(_hook_note(short))
                plain = draw         # the later retries keep these arrows short
                def draw(resolved, dest, options=None, **kw):
                    return plain(resolved, dest, options=dict(options or {}, **short), **kw)
        if native_backend and _text_hits(result):
            retry_counts['retry_texts'] = {'draws': 0}
            fig, result, texted = retry_texts(out, fig, result, draw, {
                'png_width': png_width, 'dpi': dpi, 'octet_dir': octet_dir, 'node_modules': node_modules,
                'browser_cmd': browser_cmd}, retry_counts['retry_texts'])
            notes.extend(texted)
            resolved = fig.resolved
        room_first, room_fig = [], None
        if native_backend and _room_only(result):
            # only letters or charge circles a little too close: the bond growths come before the layout search
            retry_counts['retry_room'] = {'draws': 0}
            fig, result, roomed, room_first = retry_room(out, fig, result, draw, {
                'png_width': png_width, 'dpi': dpi, 'octet_dir': octet_dir, 'node_modules': node_modules,
                'browser_cmd': browser_cmd}, retry_counts['retry_room'])
            notes.extend(roomed)
            resolved, room_fig = fig.resolved, fig
        if native_backend and _retryable(result):
            _progress('fixing automatically: %s' % ', '.join(result['failed']), always=True)
            retry_started = time.time()
            retry_args = {'png_width': png_width, 'dpi': dpi, 'octet_dir': octet_dir,
                          'node_modules': node_modules, 'browser_cmd': browser_cmd}
            numbers_only = set(result['failed']) <= {'number_place', 'number_clear'}
            unaligned = draw
            def draw(resolved, dest, options=None, **kw):
                if LABEL_ALIGNS:
                    resolved = copy.deepcopy(resolved)
                    for a in (a for p in resolved['panels'] for a in p['atoms']):
                        if a['ref'] in LABEL_ALIGNS and 'native_align' not in a:
                            a['native_align'] = LABEL_ALIGNS[a['ref']]
                if STRETCH_AT and not (options or {}).get('stretchAt'):
                    options = dict(options or {}, stretchAt={'refs': sorted(STRETCH_AT), 'ratio': max(STRETCH_AT.values())})
                return unaligned(resolved, dest, options=options, **kw)
            try:
                # Resolve saved arrow/number placement before trying molecular motions.
                start = fig
                fig, result, retried = retry_placements(resolved, out, fig, result, draw, retry_args, retry_counts['retry_placements'])
                notes.extend(retried)
                placed = fig
                if (not numbers_only or fig is not placed) and fig is not start:
                    fig, result, retried = retry_placements(fig.resolved, out, fig, result, draw, retry_args, retry_counts['retry_placements'])
                    notes.extend(retried)
            except Exception as exc:     # a fault in a retry keeps the last accepted figure and its findings
                notes.append('automatic retry stopped: %s: %s' % (type(exc).__name__, exc))
            resolved = fig.resolved
            times['placement_retry'] = time.time() - retry_started
        if native_backend and not short and fig is not hooks_fig:     # arrows that the retries brought close
            fig, result, short = retry_short_hooks(out, fig, result, draw, {
                'png_width': png_width, 'dpi': dpi, 'octet_dir': octet_dir, 'node_modules': node_modules,
                'browser_cmd': browser_cmd}, retry_counts['retry_short_hooks'])
            if short:
                notes.append(_hook_note(short))
                resolved = fig.resolved
                plain2 = draw        # room and grow keep these arrows short
                def draw(resolved, dest, options=None, _plain=plain2, **kw):
                    return _plain(resolved, dest, options=dict(options or {}, **short), **kw)
        if native_backend:                   # crowded labels of one molecule, though the checks may pass
            retry_counts.setdefault('retry_room', {'draws': 0})
            fig, result, roomed, room_grown = retry_room(out, fig, result, draw, {
                'png_width': png_width, 'dpi': dpi, 'octet_dir': octet_dir, 'node_modules': node_modules,
                'browser_cmd': browser_cmd}, retry_counts['retry_room'],
                grown=room_first if fig is room_fig else ())
            notes.extend(roomed)
            resolved = fig.resolved
            retry_counts['retry_grow'] = {'draws': 0}
            if not result['ok']:
                fig, result, grown = retry_grow(out, fig, result, draw, {
                    'png_width': png_width, 'dpi': dpi, 'octet_dir': octet_dir, 'node_modules': node_modules,
                    'browser_cmd': browser_cmd}, retry_counts['retry_grow'], grown=room_grown)
                notes.extend(grown)
                resolved = fig.resolved
    except check_rules.InputError as e:
        _failed(out, 'checks could not run', str(e), notes, times, log, stereo_lines)
        return 2, {'error': str(e), 'times_s': times}
    times['check'] = time.time() - t2 - times.get('placement_retry', 0)
    times['total'] = time.time() - t0
    backend_times = fig.report.get('timings_s') or {}
    ok = result['ok']
    lines = check_rules.summary_lines(result)
    lines.extend(stereo_lines)
    lines.append('stages (s): ' + ', '.join('%s %.1f' % (k, v) for k, v in times.items()))
    if backend_times:
        lines.append('backend (s): ' + ', '.join('%s %.1f' % (k, float(v)) for k, v in backend_times.items()
                                                 if isinstance(v, (int, float)) and not isinstance(v, bool)))
    raw = {}
    try:
        raw = check_rules.load_state(out)['report']
    except (check_rules.InputError, KeyError):
        pass
    for p in raw.get('problems') or []:
        lines.append('backend problem: %s' % p)
    for n in raw.get('notes') or []:
        lines.append('backend note: %s' % n)
    for n in notes:
        lines.append('note: %s' % n)
    if (out / 'figure.svg').exists():
        lines.append(size_line(out))
    files = sorted(p.name for p in out.iterdir() if p.is_file() and not p.name.startswith('.'))
    lines.append('files: ' + ', '.join(files))
    lines.append('RESULT: %s' % ('all checks pass' if ok else 'CHECKS FAILED'))
    if not ok and not os.environ.get(VERSION_ENV):
        lines.append(LAYOUT_NEXT)
    audit = check_rules.audit_lines(fig.features)
    _write_state(out, checks={'result': result, 'times_s': times,
                             'backend_times_s': backend_times, 'files': files, 'retry_counts': retry_counts,
                             'first_drawing': first_drawing},
                 summary=lines + audit)
    for line in lines + audit:                       # the audit items are the agent's next step
        if not line.startswith('WARNING:'):          # a warning asks nothing of the agent
            log(line)
    return (0 if ok else 1), {'ok': ok, 'times_s': times, 'failed': result['failed']}


def check_environment(browser_cmd=None, octet_dir=None, node_modules=None, log=print):
    problems = []
    log('Python: ' + platform.python_version())
    if sys.version_info < (3, 9):
        problems.append('Python: install Python 3.9 or newer and run this script with it')
    try:
        import rdkit
        from rdkit.Chem import rdCIPLabeler  # noqa: F401
        log('RDKit: ' + rdkit.__version__)
    except ImportError:
        problems.append('RDKit: install in this Python: python -m pip install rdkit')
    try:
        import octet_draw
        result = octet_draw.check_environment(browser_cmd, octet_dir, node_modules)
        if result.get('browser'):
            log('Browser: ' + result['browser'] + ' (tiny page OK)')
        font = result.get('font_check')
        if font:
            log('Font widths: %s ratio %.4f (%s)' % (font['font'], font['ratio'], 'OK' if font.get('ok') else 'FAILED'))
        problems.extend(result.get('problems', []))
        if not result.get('ok') and not result.get('problems'):
            problems.append('browser: probe failed; install Playwright, Chromium and Arial or Liberation Sans in the browser environment')
    except Exception as exc:
        problems.append('drawing backend: %s' % exc)
    for problem in problems:
        log('MISSING: ' + problem)
    log('ENVIRONMENT OK' if not problems else 'ENVIRONMENT FAILED')
    return 2 if problems else 0


def run_versions(specs, out, options, log=print):
    """Draw several versions of one input at once, each in out/<name>/, print each result and name the best one:
    a passing version with the fewest WARNING lines, else the one with the fewest FIX lines (--versions: a layout
    revision after CHECKS FAILED, or when the user asks)."""
    import subprocess
    names = [p.stem for p in specs]
    if len(set(names)) < len(names):
        log('input error: give the versions different file names')
        return 2
    out.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, REACTION_DRAW_WORKERS=str(max(1, (os.cpu_count() or 1) // len(specs))), **{VERSION_ENV: '1'})
    jobs = [subprocess.Popen([sys.executable, str(Path(__file__).resolve()), str(spec), '--out', str(out / name)] + options,
                             stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=env)
            for spec, name in zip(specs, names)]
    pool = concurrent.futures.ThreadPoolExecutor(len(jobs))
    try:                                           # read the pipes while waiting, and stop the drawings if this run is stopped
        outputs = [pool.submit(job.communicate) for job in jobs]
        _progress('drawing %d versions' % len(jobs))
        while not all(f.done() for f in outputs):
            time.sleep(2)
            _progress('drawing %d versions' % len(jobs))
    finally:
        for job in jobs:
            if job.poll() is None:
                job.terminate()
        pool.shutdown()
    results = []
    for spec, name, job, output in zip(specs, names, jobs, outputs):
        lines, err = (part.splitlines() for part in output.result())
        if not any(x.startswith(('RESULT', 'input error', 'layout error', 'drawing failed', 'checks could not')) for x in lines):
            lines += [x for x in err if not x.startswith('progress')][-5:]   # a crash shows its last lines
        audit = [x for x in lines if x.startswith(('AUDIT', '- [ ]'))]
        lines = [x for x in lines if x not in audit]
        rank = ((0, sum(x.startswith('WARNING:') for x in lines)) if job.returncode == 0 else
                (1, sum(x.startswith('FIX ') for x in lines)) if job.returncode == 1 else (2, 0))
        results.append((rank, spec, name, job.returncode, lines, audit))
    for _, spec, _, _, lines, _ in results:
        log('== %s' % spec.name)
        for line in lines:
            log(line)
    rank, spec, name, code, _, audit = min(results, key=lambda r: r[0])
    log('BEST: %s (%s; figure in %s)' % (spec.name, 'all checks pass' if code == 0 else 'CHECKS FAILED' if code == 1 else 'no figure',
                                         out / name))
    for line in audit:
        log(line)
    if code == 1:
        log(VERSIONS_NEXT)
    return code


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or '').split('\n\n')[0])
    ap.add_argument('spec', type=Path, nargs='*', metavar='INPUT.json', help='one input, or several versions of it to draw at once')
    ap.add_argument('--out', type=Path, help='output directory (full run only)')
    ap.add_argument('--check-env', action='store_true', help='probe Python, RDKit, browser and font widths; no input file needed')
    ap.add_argument('--dpi', type=float, help='figure.png resolution at the true size (default: the input\'s drawing.dpi, else 600)')
    ap.add_argument('--png-width', type=int, help='figure.png width in px instead of --dpi')
    ap.add_argument('--octet', help='build the drawing page from this Octet Draw checkout (needs Node.js and esbuild; '
                                    'default: the prebuilt page in octet/dist)')
    ap.add_argument('--node-modules', help='node_modules holding esbuild, with --octet')
    ap.add_argument('--browser-cmd', help='command that runs the browser part elsewhere, e.g. "ssh HOST /path/to/python"')
    ap.add_argument('--quiet', action='store_true', help='print the result, stereo notes and audit')
    ap.add_argument('--versions', action='store_true', help='draw several versions of the input at once (a layout revision, or when the user asks)')
    args = ap.parse_args(argv)

    def interrupted(signum, frame):
        print('progress: stopped by a signal; DIR/.state.json has no final summary, so its figure files are not checked', file=sys.stderr, flush=True)
        sys.exit(143)                              # unwinds the scratch folders and the browser job
    signal.signal(signal.SIGTERM, interrupted)
    if args.check_env:
        return check_environment(args.browser_cmd, args.octet, args.node_modules)
    if not args.spec:
        ap.error('INPUT.json is required unless --check-env is used')
    if args.out is None:
        ap.error('--out DIR is required for a full run')

    def log(line):
        if (line.lstrip().startswith(('RESULT', 'FIX ', 'STEREO', 'AUDIT', '- [ ]', 'NEXT:', 'WARNING:',
                                     'input error', 'layout error',
                                     'drawing failed', 'checks could not'))
                and (not args.quiet or not line.lstrip().startswith('FIX '))):
            print(line, flush=True)
    if len(args.spec) > 1 and not args.versions:
        print('STOP: draw one input file first; the script fixes the layout itself. Several versions are drawn with '
              '--versions (a layout revision after CHECKS FAILED, or when the user asks).', flush=True)
        return 2
    if len(args.spec) > 1:
        options = [x for flag, value in (('--dpi', args.dpi), ('--png-width', args.png_width), ('--octet', args.octet),
                                         ('--node-modules', args.node_modules), ('--browser-cmd', args.browser_cmd))
                   if value is not None for x in (flag, str(value))]
        options += ['--quiet'] * args.quiet
        return run_versions(args.spec, args.out, options, log=print)
    status, _ = run(args.spec[0], args.out, args.png_width, args.octet, args.node_modules, args.browser_cmd,
                    log=log, dpi=args.dpi)
    return status


if __name__ == '__main__':
    sys.exit(main())
