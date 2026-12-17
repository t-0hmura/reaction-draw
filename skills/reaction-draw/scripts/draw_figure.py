#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Draw a figure from an input file in one command: layout, Octet Draw, save and reload, SVG and PNG, every check.

  python draw_figure.py INPUT.json --out DIR [--dpi 600 | --png-width N] [--browser-cmd "ssh HOST PYTHON"]
                        [--quiet] [--octet PATH --node-modules PATH]
  python draw_figure.py A.json B.json C.json --out DIR --versions   (only when the user asks for a layout revision or
                        several versions: versions drawn at once, each in DIR/<name>; BEST names one)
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
import importlib
import math
import os
import signal
import shutil
import sys
import time
import platform
import re
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True               # an installed skill folder may be read-only
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / 'octet'))
import specutil  # noqa: E402
import check_rules  # noqa: E402
from check_rules import affected_panels as _affected_panels  # noqa: E402
from rules import NUMBERED, ROW_WIDTH_PT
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
OPEN_DRAWS = 15            # candidates kept for reopening a folded molecule's hydrogen-bond ring (_plan_layout), which
                           # is tried after the layout search and would otherwise find that search's allowance spent
PAIR_WORKERS = min(4, int(os.environ.get('REACTION_DRAW_WORKERS') or os.cpu_count() or 1))   # candidates drawn side by side
ACS_COLUMNS_PT = ((234, 'single column (3.25 in)'), (ROW_WIDTH_PT, 'double column (7 in)'))
START = time.time()
LAST_PROGRESS = None
SPEC_NEXT = ('NEXT: nothing was drawn, so this run does not count as a drawing; fix each input error in the input file and '
             'rerun the same command; do not stop.')
INPUT_NEXT = ('NEXT: nothing was drawn, so this run does not count as a drawing; these FIX lines are in the input itself; fix '
              'them in the input file and rerun the same command.')
LAYOUT_NEXT = ('NEXT: the script has already fixed what it can of the layout; do not revise the layout yourself. Check the '
               'chemistry (AUDIT) first. Fix a chemistry error or a FIX line with an Action in the input file and rerun once; '
               'otherwise hand over the figure and report its FIX lines in plain words.')
VERSIONS_NEXT = 'NEXT: hand over the BEST figure and report its FIX lines in plain words.'
VERSION_ENV = 'REACTION_DRAW_VERSION'               # set for each drawing of a --versions run (one NEXT line for them all)


def layout_next(result):
    """Offer a single, local edit only for explicitly diagnosed residual geometry failures."""
    actions = {
        'perspective overlap': ('separate the named bonds. For a ring projection, remove any unrequested up/down '
                                'overrides first, or place an outside substituent with conformation.up or down. '
                                'Keep the ring order. Use xy only without a projection'),
        'lone pair clearance': ('open the angle beside the marked atom by moving the neighboring branch with xy. '
                                'Keep the lone pair and the arrow endpoints')
    }
    if not result.get('failed') or not set(result['failed']) <= check_rules.LAYOUT_ACTIONS:
        return LAYOUT_NEXT
    edits, affected = {}, set()
    for check in result['failed']:
        for finding in result['checks'][check]['findings']:
            action = actions.get(getattr(finding, 'kind', None))
            panels = getattr(finding, 'panels', ()) or {a.split('.', 1)[0] for a in getattr(finding, 'atoms', ())}
            if len(panels) != 1:
                return LAYOUT_NEXT
            panel, = panels
            affected.add(panel)
            if action:
                edits[panel, action] = 'panel %s: %s' % (panel, action)
    if not edits or affected != {p for p, action in edits}:
        return LAYOUT_NEXT
    return ('NEXT: LAYOUT FIX: ' + '. '.join(edits.values()) + '. Edit only the indicated layout in the input. '
            'Keep connectivity, stereochemistry and conformation. Check the input and redraw once within the two-drawing limit.')


# The state is published last. Input errors cannot replace a previous complete drawing.
OUTPUTS = ('figure.cdxml', 'figure.svg', 'figure.png', 'figure_small.png', '.state.json')


def _progress(message, always=False):
    """Print the first drawing and then at most one stage update per minute."""
    global LAST_PROGRESS
    now = time.time()
    if always or LAST_PROGRESS is None or now - LAST_PROGRESS >= 60:
        print('progress (%3.0f s): %s' % (now - START, message), file=sys.stderr, flush=True)
        LAST_PROGRESS = now


def _write_state(out, state=None, **parts):
    if state is None:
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
        draw=None, log=print, dpi=None, capture=None):
    """Draw and check while holding the output-directory lock."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    try:
        lock = _lock(out / '.draw.lock')  # noqa: F841 (held until this function returns or the process ends)
    except OSError:
        message = 'input error: another draw_figure.py is writing %s; wait for it to finish or use another --out' % out
        log(message)
        return 2, {'error': message}
    with lock:
        return _run_locked(spec_path, out, png_width, octet_dir, node_modules, browser_cmd, draw, log, dpi, capture)


def _run_locked(spec_path, out, png_width=None, octet_dir=None, node_modules=None, browser_cmd=None,
                draw=None, log=print, dpi=None, capture=None):
    try:
        _publish(out)  # finish a set interrupted between file replacements
        for orphan in out.glob('.draw-work-*'):
            marker = orphan / '.owner'
            if not orphan.is_symlink() and marker.is_file() and marker.read_bytes() == orphan.name.encode():
                shutil.rmtree(orphan)
        with tempfile.TemporaryDirectory(prefix='.draw-work-', dir=out) as tmp:
            work = Path(tmp)
            (work / '.owner').write_bytes(work.name.encode())
            messages = []
            announced = set()
            def stage(line):
                # Advisory input messages must reach the caller before the browser starts.
                if line.startswith('INPUT WARNING:'):
                    if line not in announced:
                        announced.add(line)
                        log(line)
                else:
                    messages.append(line)
            code, report = _run(spec_path, work, png_width, octet_dir, node_modules, browser_cmd, draw, stage, dpi, capture)
            if code == 2 or not (work / 'figure.svg').is_file():
                for line in messages:
                    log(line)
                if (out / 'figure.svg').is_file():
                    log('No new drawing. The previous output is unchanged.')
                elif (work / '.state.json').is_file():
                    os.replace(work / '.state.json', out / '.state.json')
                return code, report
            # A directory rename marks the entire set ready. Move the state last.
            _commit_set(work, out)
            for line in messages:
                log(line)
            return code, report
    except Exception as exc:
        message = 'drawing failed: %s: %s' % (type(exc).__name__, exc)
        log(message)
        log('RESULT: FAILED (no new drawing)')
        return 2, {'error': message}



def _complete(path):
    missing = [n for n in OUTPUTS if not (path / n).is_file() or not (path / n).stat().st_size]
    if missing:
        raise check_rules.InputError('incomplete drawing: ' + ', '.join(missing))


def _commit_set(work, out):
    """The caller holds the output lock and has verified the staged drawing."""
    _complete(work)
    work.rename(out / '.draw-ready')
    _publish(out)


def _publish(out):
    """Complete a staged set under the lock. An absent state means no readable set yet."""
    ready = out / '.draw-ready'
    if not ready.exists():
        return
    marker = ready / '.owner'
    if not ready.is_symlink() and marker.is_file() and not marker.is_symlink() and marker.read_bytes().startswith(b'.draw-work-'):
        marker.unlink()
    if ready.is_symlink() or not ready.is_dir() or any(
            p.name not in OUTPUTS or p.is_symlink() or not p.is_file() for p in ready.iterdir()):
        raise OSError('unexpected contents in %s' % ready)
    if not (ready / '.state.json').is_file() and any(ready.iterdir()):
        raise OSError('pending drawing has no state: %s' % ready)
    if (ready / '.state.json').is_file():
        for name in OUTPUTS:
            if not (ready / name).is_file() and not (out / name).is_file():
                raise OSError('incomplete pending drawing: ' + name)
        # No old image may remain visible beside a new one, even after a process kill.
        # If a member has already moved, the entire old set was removed before that move.
        if all((ready / name).is_file() for name in OUTPUTS):
            for name in reversed(OUTPUTS):
                (out / name).unlink(missing_ok=True)
        for name in OUTPUTS:
            if (ready / name).is_file():
                os.replace(ready / name, out / name)
    ready.rmdir()


def _input_warnings(spec):
    """Ask about explicit carbon labels once per figure, independently of layout checks."""
    affected = []
    show_lists = set()
    explicit_c = False
    maps = set()
    for panel in spec['panels']:
        for raw in panel['raw']['species']:
            # Look at the request, before radicals or layout add symbols to show.
            shown = set(raw.get('show') or ())
            shown.update(int(m) for m, label in (raw.get('label') or {}).items() if label == 'C')
            if not shown:
                continue
            sid = panel['id'] + '.' + raw['id']
            atoms = spec['species_by_id'][sid]['graph']['atoms']
            carbons = {a['map'] for a in atoms if a['symbol'] == 'C'}
            # A lone carbon or an isolated C–C bond has no skeletal chain to simplify.
            if len(carbons) > 1 and len(atoms) > 2 and carbons <= shown:
                affected.append(sid)
                maps.update(carbons)
                if raw.get('show'):
                    show_lists.add(tuple(raw['show']))
                explicit_c |= any(label == 'C' for label in (raw.get('label') or {}).values())
    if not affected:
        return

    remove = []
    if show_lists:
        show = next(iter(show_lists))
        if len(show_lists) == 1 and set(show) <= maps:
            preview = show if len(show) < 5 else (*show[:2], '…', show[-1])
            remove.append('"show": [%s]' % ','.join(map(str, preview)))
        else:
            remove.append('the carbon maps from "show"')
    if explicit_c:
        remove.append('the "C" entries from "label"')
    if any(sid in affected and m in maps for sid, m in spec['number_of']):
        number_hint = 'keep the existing top-level "numbers" unchanged'
        sample = [(k, v) for k, v in spec['numbers'].items() if k.isdigit() and int(k) in maps][:2]
        if sample:
            number_hint += ' (including %s)' % json.dumps(dict(sample), separators=(', ', ':'))[1:-1]
    else:
        example = {str(m): str(i) for i, m in enumerate(sorted(maps)[:2], 1)}
        number_hint = ('add the source numbering to top-level "numbers" (example: "numbers": %s)' %
                       json.dumps(example, separators=(', ', ':')))
    yield ('INPUT WARNING: %s: Did you mean to show the C symbol at every carbon? '
           'For a numbered skeleton, remove %s and %s. Check the structure against the source.' %
           (', '.join(affected), ' and '.join(remove), number_hint))


def _failed(out, what, message, notes, times, log, input_lines=()):
    """A run that stopped before its checks: the state says where and why; returns its lines."""
    if what == 'input error':
        lines = list(input_lines) + ['input error: ' + problem for problem in message]
    else:
        lines = ['%s: %s' % (what, message)] + ['note: %s' % n for n in notes]
        lines.extend(input_lines)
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


def _near_count(result, arrows=None):
    return sum(1 for w in result['checks'].get('arrows_clear', {}).get('warnings', ())
               if arrows is None or w.arrows and w.arrows[0] in arrows)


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
    return any(name not in ('arrows_steps', 'residue_codes', 'hbond_dots')
               and getattr(finding, 'kind', None) not in ('inferred radical', 'unrouted')
               for name in result['failed'] for finding in result['checks'][name]['findings'])


def _label_directions(saved, refs, resolved):
    """Alternative directions for the H of a label at a blocked number or arrow end."""
    # A mapped H folded into this label remains a separate atom in the saved graph.
    displayed = {a['ref']: a['display_h'] for p in resolved['panels'] for a in p.get('atoms', ()) if 'display_h' in a}
    for atom in saved.get('atoms', []):
        if atom['ref'] in refs and displayed.get(atom['ref'], atom.get('h')):
            for side in ('left', 'right', 'above', 'below'):
                if side != atom['align']:
                    yield atom['ref'], side


# arrows_ends findings whose arrow is seated again first, with the wider candidates, before a label or bond moves
ARROW_SEAT_KINDS = ('start off middle', 'end off middle', 'tail outside angle', 'tail between bonds')


def _placement_jobs(fig, result):
    """Wider charge or arrow seating only for the affected marks. Keep the other seats."""
    if 'arrows_ends' in result['failed']:
        findings = result['checks']['arrows_ends']['findings']
        # Local hooks can occupy either side of a bond. Give a route that
        # needs its middle (or the side facing its target bond) first choice
        # before trying to lengthen the bond.
        priority = {aid for x in findings if x.kind in ARROW_SEAT_KINDS for aid in x.arrows}
        if priority:
            resolved = copy.deepcopy(fig.resolved)
            retry = set()
            for panel in resolved['panels']:
                arcs = panel['curved']
                ordered = sorted(arcs, key=lambda c: c['id'] not in priority)
                if ordered != arcs:
                    panel['curved'] = ordered
                    retry.update(c['id'] for c in ordered)
            if retry:
                yield resolved, dict(_repair_options(fig, result), repairArrowIds=sorted(retry),
                                     fixedCurved=_fixed_curved(fig.saved, lambda i: i not in retry))
        refs = {r for x in findings for r in x.atoms}
        for ref, side in _label_directions(fig.saved, refs, fig.resolved):
            resolved = copy.deepcopy(fig.resolved)
            next(a for p in resolved['panels'] for a in p['atoms'] if a['ref'] == ref)['native_align'] = side
            yield resolved, _repair_options(fig, result)
    for targets, flag in ((('charge_own_atom', 'overlap_charge', 'charge_open'), 'repairCharges'),
                          (('overlap_arrow_arrow',), 'repairArrows')):
        failed = set(targets).intersection(result['failed'])
        if not failed:
            continue
        options = {flag: True}
        named = [x for name in failed for x in result['checks'][name]['findings']]
        atoms_named = {r for x in named for r in x.atoms}
        retry = {a for x in named for a in x.arrows}
        if flag == 'repairArrows':
            options.update(reverseCurved=True, hookSeats=True, repairArrowIds=sorted(retry))
        saved = fig.saved
        resolved = copy.deepcopy(fig.resolved)
        atoms = {a['ref']: a for p in resolved['panels'] for a in p['atoms']}
        for kept in saved.get('atoms', []):
            a = atoms[kept['ref']]
            a['native_align'] = kept.get('align')
            if flag == 'repairCharges' and kept['ref'] in atoms_named:
                a.pop('charge_angle', None)
            elif kept.get('charge_angle') is not None:
                a['charge_angle'] = kept['charge_angle']
        options['fixedCurved'] = _fixed_curved(saved, lambda i: i not in retry)
        options['fixedNumbers'] = {n['ref']: n for n in saved.get('numbers', [])}
        yield resolved, options


PAIR_TARGETS = ('arrows_ends', 'arrows_shape', 'overlap_arrow_bond', 'overlap_arrow_text', 'overlap_arrow_arrow',
                'overlap_text_text', 'overlap_text_bond', 'one_label_bonds')


def _pair_pivots(fig, result):
    """Turn each partner about its acceptor when two opposing transfers collide."""
    contacts = result['checks'].get('overlap_arrow_arrow', {}).get('findings', ())
    if not contacts:
        return
    for p in fig.resolved['panels']:
        if any(p.get(k) for k in ('boxes', 'eta', 'pseudobonds', 'projections', 'texts', 'hbonds')):
            continue
        transfers = {}
        for arc in p['curved']:
            if arc['electrons'] != 2 or arc['from']['kind'] != 'atom':
                continue
            source = fig.atoms[arc['from']['refs'][0]]['species']
            targets = [r for r in arc['to']['refs'] if fig.atoms[r]['species'] != source]
            if len(targets) == 1:
                transfers[arc['id']] = source, targets[0]
        for hit in contacts:
            if len(hit.arrows) != 2 or not all(a in transfers for a in hit.arrows):
                continue
            a, b = hit.arrows
            sa, ta = transfers[a]
            sb, tb = transfers[b]
            if fig.atoms[ta]['species'] != sb or fig.atoms[tb]['species'] != sa:
                continue
            yield tb, a
            yield ta, b


def _pair_moves(fig, result, pinned=()):
    """A molecule moved rigidly for a clear arrow: the molecule of the start of a two-electron arrow from an atom that a
    finding of PAIR_TARGETS names, and a molecule such an arrow touches without being one of its ends (a water beside
    the route), turned a quarter, shifted a little, or both, then tilted by 5 or 10 degrees (off the 30-degree grid:
    last).  Connectivity, bond lengths, internal angles and stereo are kept, and the other panels' arrows and numbers
    are drawn where the drawing has them.  Yields (resolved, options, note, 1 for a tilt else 0)."""
    import math
    if not _retryable(result) or not set(PAIR_TARGETS) & set(result['failed']):
        return
    named = [x for n in PAIR_TARGETS for x in result['checks'].get(n, {}).get('findings', ())]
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
    pivots = dict.fromkeys(_pair_pivots(fig, result))
    # A printed H can face a ring bond in every free text position.
    # Turn the whole molecule about its labelled atom, keeping the ring intact.
    labels = [(r, None) for x in result['checks'].get('one_label_bonds', {}).get('findings', ())
              for r in x.atoms if fig.atoms[r].get('label') and fig.atoms[r].get('display_h', fig.atoms[r].get('h'))]
    for ref, aid in dict.fromkeys([*labels, *pivots, *sources]):
        if fig.atoms[ref]['species'] in pinned:
            continue
        # the routes of the other panels stay as drawn while this panel is adjusted
        panel_id = ref.split('.', 1)[0] if aid is None else next(
            p['id'] for p in fig.resolved['panels'] if any(c['id'] == aid for c in p['curved']))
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
        # A translation leaves a parallel donor bond pointing along the
        # arrow. Try turning it about the donor before shifting the molecule.
        tilts = [(d, 0, 0) for d in (-5, 5, -10, 10)]
        parallel = any(x.kind == 'parallel' and aid in x.arrows for x in named)
        motions = tilts + motions if parallel else motions + tilts
        pivot = (ref, aid) in pivots
        if aid is None:
            motions = [(d, 0, 0) for d in (30, -30, 60, -60, 90, -90)]
        elif pivot:
            motions = [(90, 0, 0), (-90, 0, 0)]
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
                       'ownHMinPx': 16, 'reverseCurved': 'overlap_arrow_arrow' in result['failed'], 'fixedCurved': fixed,
                       'fixedNumbers': fixed_numbers}
            if pivot:
                options = dict(_repair_options(fig, result), fixedCurved=fixed, fixedNumbers=fixed_numbers)
            reason = 'label at ' + ref if aid is None else 'axial lone pair for ' + aid
            yield resolved, options, '%s: rigid move of %s (%+g deg, offset %.3f/%.3f bonds)' % (
                reason, sid, degree, sx, sy), int(abs(degree) in (5, 10))


def _repair_options(fig, result):
    """The wider searches for a retry candidate: arrows and numbers, and charges only when a charge check failed (a wider
    charge search moves charges that were fine and takes the seats of numbers); hookSeats once a kept drawing used it."""
    charges = bool(set(result['failed']) & {'charge_own_atom', 'overlap_charge', 'charge_open'})
    options = {'repairCharges': charges, 'repairNumbers': True, 'repairArrows': True}
    if 'overlap_arrow_arrow' in result['failed']:
        options['hookSeats'] = True
    return options


SETTLE_CHECKS = ('overlap_text_bond', 'overlap_text_text', 'overlap_arrow_bond', 'overlap_arrow_text', 'overlap_arrow_arrow',
                 'bond_crossing', 'arrows_ends', 'arrows_shape', 'hbond_dots', 'overlap_charge', 'charge_open',
                 'lone_pair_geometry', 'species_gap', 'one_label_bonds')
                                                       # failed checks that settle's places can change
FIRST_RANKS = (3, 7)     # settle's next layouts scored for the panels the first drawing names: ranks 1-3, then 4-7 for
                         # the panels still failing a check
GAP_MARGINS = (0.1, 0.2, 0.35, 0.6)   # bonds asked beyond the shortfall the drawing showed for two molecules closer
                                      # than half a bond, one layout each (settle's estimate of the letters may differ from
                                      # the drawing by more than the shortfall)
SECOND_ROUNDS = 2        # rounds of structural candidates (the layout search or a molecule moved) after those
SECOND_SIZE = 8          # candidates scored in one such round, taken from the two makers in turn


def _warnings(result):
    """Prefer fewer unresolved layout warnings when equally many checks pass."""
    return (len(result.get('signals', [])), sum(len(c.get('warnings', ())) for c in result['checks'].values()))


def _panel_cost(settings):
    return sum(settings['choice'].values()), sum(settings['extra'].values())


def _collapsed_bond(resolved):
    """Never send a zero-length bond from a proposed move to the renderer."""
    for panel in resolved.get('panels', ()):
        xy = {a['ref']: (a['x'], a['y']) for a in panel['atoms']}
        for bond in panel['bonds']:
            a, b = bond['a'], bond['b']
            if xy[a] == xy[b]:
                return a, b
    return None


def _order(resolved, options=None):
    """Tie breaker for equally good new drawings, first by atom, then coordinates and mark choices."""
    return (tuple(sorted((a['ref'], a['x'], a['y']) for p in resolved.get('panels', ()) for a in p['atoms'])),
            repr(_job_key((resolved, options))))


def _job_key(job):
    """Notes report the path to a layout, not a drawing instruction."""
    resolved, options = job
    return specutil.frozen(({k: v for k, v in resolved.items() if k != 'notes'}, options or {}))


def _changes(base, value):
    """Only the edits to the seed take up space in a candidate key."""
    if type(base) is type(value) and base == value:
        return ()
    if isinstance(base, dict) and isinstance(value, dict) and base.keys() == value.keys():
        return tuple((k, _changes(base[k], v)) for k, v in value.items() if base[k] != v)
    if isinstance(base, list) and isinstance(value, list) and len(base) == len(value):
        return tuple((k, _changes(a, b)) for k, (a, b) in enumerate(zip(base, value)) if a != b)
    return (None, specutil.frozen(value))


class _Search:
    """One drawing, one candidate cache. Only a passing layout can use the separate room allowance."""
    def __init__(self, out, fig, args, stats, wrap):
        self.out, self.name, self.args, self.stats, self.wrap = out, fig.name, args, stats, wrap
        self.cache = {}
        self.remaining = MAX_RETRY_DRAWS
        self.room_left = ROOM_DRAWS
        self.room = False
        self.history = []
        self.seed = getattr(fig, 'resolved', {})
        self.reset_counts(stats)

    def key(self, job):
        resolved, options = job
        def instructions(r):
            return {k: v for k, v in r.items() if k != 'notes'}
        return _changes(instructions(self.seed), instructions(resolved)), specutil.frozen(options or {})

    def reset_counts(self, stats, exported=None):
        self.stats = stats
        self.exported = self.key((exported[0], self.wrap(exported[1]))) if exported else None
        if exported:
            self.history = [entry for entry in self.history
                            if self.key((entry[0][0], self.wrap(entry[0][1]))) != self.exported]
        stats.update(generated=0, draws=0, accepted=[], duplicates=0, room_draws=0)

    @property
    def left(self):
        return self.room_left if self.room else self.remaining

    def score(self, jobs):
        """Batch new jobs, preserving input order and the index of each cached result."""
        import octet_draw
        keys, batch, errors = [], {}, {}
        for resolved, options in jobs:
            job = resolved, self.wrap(options)
            key = self.key(job)
            if key in self.cache or key in batch:
                self.stats['duplicates'] += 1
            elif (pair := _collapsed_bond(resolved)):
                errors[key] = (None, None, 'zero-length bond: %s, %s' % pair)
            else:
                batch[key] = job
            keys.append(key)
        if len(batch) > self.left:
            # Spend a limited budget on the same distinct jobs in either proposal order.
            batch = dict(sorted(batch.items(), key=lambda item: _order(*item[1]))[:self.left])
            keys = [k if k in batch or k in self.cache or k in errors else None for k in keys]
        self.stats['generated'] += len(keys)
        if None in keys:
            self.stats['skipped'] = self.stats.get('skipped', 0) + keys.count(None)
        if batch:
            if self.room:
                self.room_left -= len(batch)
                self.stats['room_draws'] += len(batch)
            else:
                self.remaining -= len(batch)
            self.stats['draws'] += len(batch)
            _progress('first layout')
            started = time.monotonic()
            drawn = octet_draw.score(list(batch.values()), self.out, workers=PAIR_WORKERS,
                                     timing=self.stats.setdefault('timings_s', {}), **self.args)
            self.stats['seconds'] = round(self.stats.get('seconds', 0) + time.monotonic() - started, 2)
            started = time.monotonic()
            for key, data in zip(batch, drawn):
                if isinstance(data, Exception):
                    errors[key] = (None, None, str(data))
                    self.stats.setdefault('errors', []).append(str(data))
                    continue
                candidate = check_rules.scored_figure(data, self.name)
                candidate.saved = data['reload']
                candidate.prepared = data.get('prepared')
                self.cache[key] = candidate, check_rules.run_checks(candidate, scoring=True), None
            timing = self.stats['timings_s']
            timing['checks'] = timing.get('checks', 0) + time.monotonic() - started
        errors[None] = (None, None, 'candidate limit reached')
        return [errors[key] if key in errors else self.cache[key] for key in keys]

    def remember(self, job, result, notes):
        if job is None or self.exported is not None and self.key((job[0], self.wrap(job[1]))) == self.exported:
            return
        if not self.history or self.history[-1][0] is not job:
            self.history.append((job, result, list(notes)))

    def improve(self, jobs, fig, result, job, note, preference=None):
        """Compare whole-figure alternatives, retaining every protected check."""
        jobs = list(jobs)
        found = self.score(jobs)
        k = _choose(result, found, jobs, preference=preference)
        if k is None:
            return fig, result, job, []
        return found[k][0], found[k][1], jobs[k], [note]


def _choose(before, found, jobs, *, target=None, preference=None, room=False, joined=None):
    """Keep a strict improvement. Local targets return their remaining cost or None to veto.
    Global and local moves share protection, objective, warnings and deterministic tie breaks.
    """
    baseline = check_rules.figure_key(before)
    counts = _counts(before)
    best = None
    for k, (fig, after, error) in enumerate(found):
        if (error or after is None or not check_rules.protected_kept(before, after)
                or _closer(before, after) or _more_signals(before, after, near_too=joined is None)):
            continue
        score = check_rules.figure_key(after)
        if target is None:
            if score >= baseline:
                continue
            cost = ()
        else:
            if any(n > counts.get(name, 0) for name, n in _counts(after).items()):
                continue
            if room and before['ok'] and _added_warnings(before, after):
                continue
            cost = target(k, fig, after)
            if cost is None:
                continue
        pref = preference(k) if preference else ()
        job = jobs[k] if jobs else (fig.resolved, {})
        key = cost, score, k != joined, _warnings(after), pref, _order(*job)
        if best is None or key < best[0]:
            best = key, k
    return best[1] if best else None


def _retain_growth(job, previous):
    """Keep bond lengths and the charge resolution that made the previous layout viable."""
    r, options = job
    kept = {k: v for k, v in (previous[1] if previous else {}).items()
            if k in ('stretchBonds', 'stretchAt', 'compactArrows', 'stretchArrows')}
    merged = {**kept, **options}
    # A branch move can reopen a charge seat. A passing charge check
    # on the previous drawing does not make the coarser grid sufficient.
    if previous and previous[1].get('repairCharges'):
        merged['repairCharges'] = True
    return r, merged


def _layout_moves(spec, fig, result):
    """The layout search's alternatives (layout_repair.candidates).  Yields (resolved, options, note, 0)."""
    import layout
    import layout_repair
    if not layout_repair.relevant(result):
        return
    options = _repair_options(fig, result)
    if not set(result['failed']).intersection({'arrows_ends', 'arrows_shape'}):
        options['ownMarginPx'] = 8.5
        options['ownHMinPx'] = 16
    for resolved in layout_repair.candidates(layout.Layout(spec), result, fig):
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
    return bool(routes(after) - routes(before)) or near_too and _near_count(after, arrows) > _near_count(before, arrows)


def _pair_panel(pair):
    """The panel of a pair of species ids (both in one panel)."""
    return next(iter(pair)).split('.', 1)[0]


def _gap_shifts(fig, group, panel_id, dx, dy, short, ink):
    """Prefer a short translation that clears all neighboring molecules."""
    import layout
    import layout_repair
    import numpy as np
    axis = math.atan2(dy, dx)
    fixed, moving = [], []
    for shapes in ink.values():
        for ref, shape in shapes:
            if ref.split('.', 1)[0] == panel_id:
                (moving if fig.atoms[ref]['species'] in group else fixed).append(shape.bbox)
    radii = [short + margin for margin in (*GAP_MARGINS, .8, 1., 1.6)]
    angles = [axis + math.radians(a) for a in sorted(range(-175, 181, 5), key=abs)]
    # Only nearby pairs can obstruct a translation. Test their boxes here,
    # then measure the exact shapes and new arrow routes on the candidates.
    a, b = check_rules._boxes(moving), check_rules._boxes(fixed)
    i, j = np.where(layout_repair._box_gaps(a[:, None], b) < (layout.SPECIES_GAP + radii[-1]) * fig.bond_pt)
    shifts = []
    for radius in radii:
        steps = [(radius * math.cos(t), radius * math.sin(t)) for t in angles]
        delta = np.array([v + v for v in steps])[:, None] * fig.bond_pt
        gaps = layout_repair._box_gaps(a[i] + delta, b[j]).min(axis=1, initial=np.inf)
        target = layout.SPECIES_GAP * fig.bond_pt
        nearest = np.minimum(gaps, target).argmax()
        shifts.append((max(0., target - gaps[nearest]), radius, steps[nearest]))
    # Independent groups may require different distances. Keep a small
    # displacement for groups already clear while testing longer moves elsewhere.
    ranked = [step for _, _, step in sorted(shifts)]
    return ranked[:len(GAP_MARGINS)]


def _spacing_pairs(fig, result):
    """Separate molecules or move a dotted line away from a label or charge."""
    checks = result['checks']
    for hit in checks.get('species_gap', {}).get('findings', ()):
        if hit.kind == 'species gap':
            yield hit.atoms[0], hit.atoms[1], hit.value, None
    for hit in checks.get('overlap_text_bond', {}).get('findings', ()):
        if hit.hbonds and len(hit.atoms) == 3:
            # The label belongs to a third molecule. Move it with its partners,
            # preserving the full hydrogen bond that touched the label.
            label, a, b = hit.atoms
            sid = fig.atoms[label]['species']
            if all(fig.atoms[r]['species'] != sid for r in (a, b)):
                yield a, label, hit.value, None
    for hit in checks.get('overlap_charge', {}).get('findings', ()):
        if not hit.hbonds or len(hit.atoms) != 1:
            continue
        a, = hit.atoms
        for pair in hit.hbonds:
            if a in pair:
                ring = next(c for c in check_rules._circles(fig) if c['ref'] == a)
                yield a, pair[1] if pair[0] == a else pair[0], hit.value, ring['center']


def _separate_products(fig, result, job, fixed=()):
    """Translate a whole group with its captions, keeping internal hydrogen bonds intact."""
    import layout
    resolved, options = job or (fig.resolved, {})
    moves = {}
    ink = None
    for a, b, gap, center in _spacing_pairs(fig, result):
        sid = fig.atoms[b]['species']
        if sid == fig.atoms[a]['species']:
            continue
        panel = next(p for p in resolved['panels'] if p['id'] == sid.split('.', 1)[0])
        if any(panel.get(k) for k in ('boxes', 'eta', 'pseudobonds')) \
                or any(not t.get('near') for t in panel.get('texts', ())):
            continue
        group = {sid}
        # A hydrogen bond can span the gap that needs to grow. Keep the
        # other partners together and check the new dotted span with the figure.
        across = {fig.atoms[a]['species'], sid}
        links = []
        for pair in panel.get('hbonds', ()):
            link = {r.rsplit(':', 1)[0] for r in pair}
            if set(pair) != {a, b} and (center is not None or link != across):
                links.append(link)
        for _ in links:
            for pair in links:
                if group & pair:
                    group.update(pair)
        if fig.atoms[a]['species'] in group or not group.isdisjoint(fixed):
            continue
        dx, dy = (v - u for u, v in zip(fig.xy(a), fig.xy(b)))
        length = math.hypot(dx, dy)
        if length:
            short = layout.SPECIES_GAP - gap / fig.bond_pt
            if center is not None:
                # Slide the far end normal to the dotted line, away from the charge.
                x, y = fig.xy(a)
                side = math.copysign(1., dx * (center[1] - y) - dy * (center[0] - x))
                shifts = [(side * dy / length * m, -side * dx / length * m) for m in GAP_MARGINS]
            elif panel.get('curved') or panel.get('hbonds'):
                if ink is None:
                    hits = result['checks'].get('overlap_text_bond', {}).get('findings', ())
                    _, ink = check_rules.species_ink(fig, contacts=any(h.hbonds for h in hits))
                shifts = _gap_shifts(fig, group, panel['id'], dx, dy, short, ink)
            else:
                shifts = [(dx / length * (short + margin), dy / length * (short + margin)) for margin in GAP_MARGINS]
            for member in group:
                moves[member] = shifts
    if not moves:
        return
    # A translated endpoint invalidates a saved arc and its panel's number seats.
    touched = {s.split('.', 1)[0] for s in moves}
    arcs = {c['id'] for p in resolved['panels'] if p['id'] in touched for c in p.get('curved', ())}
    options = dict(options)
    if 'fixedCurved' in options:
        options['fixedCurved'] = {k: v for k, v in options['fixedCurved'].items() if k not in arcs}
    if 'fixedNumbers' in options:
        options['fixedNumbers'] = {k: v for k, v in options['fixedNumbers'].items() if k.split('.', 1)[0] not in touched}
    for index in range(len(GAP_MARGINS)):
        candidate = copy.deepcopy(resolved)
        for panel in candidate['panels']:
            items = [(a, a['species']) for a in panel['atoms']]
            items.extend((t, t['near'].rsplit(':', 1)[0]) for t in panel.get('texts', ()) if t.get('near'))
            for item, sid in items:
                if sid in moves:
                    ux, uy = moves[sid][index]
                    item['x'] += ux
                    item['y'] += uy
        yield candidate, options


def _coupled_layouts(spec, fig, result):
    """When charges, labels and numbering all compete, move their neighbourhood together.

    Estimate the local displacement, project it back onto bond-length bounds and
    lay out titles and panel boundaries again. A full check decides acceptance.
    """
    import layout
    failed = set(result['failed'])
    if not (failed & {'number_place', 'number_clear'} and 'overlap_charge' in failed
            and failed & {'overlap_text_text', 'overlap_text_bond'}):
        return
    terms = {k: {ref for item in result['checks'][k]['findings'] for ref in item.atoms}
             for k in failed if k.startswith(('overlap_', 'number_'))}
    if not any(terms.values()):
        return
    lay = layout.Layout(spec)
    rotatable = {}
    for panel in fig.resolved['panels']:
        atoms = {a['ref']: a for a in panel['atoms']}
        involved = set().union(*terms.values()) & atoms.keys()
        collision = any(k.startswith('overlap_') and refs & involved for k, refs in terms.items())
        touched = {atoms[m]['species'] for m in involved}
        expand = check_rules.RULES['STRETCH_CAP'] if collision else check_rules.STRETCH_MAX
        if not involved:
            expand = 1.
        cx, cy = (sum(a[k] for a in atoms.values()) / len(atoms) for k in ('x', 'y'))
        for sid in sorted({a['species'] for a in atoms.values()}):
            sp = lay.sp.get(sid)
            if not sp or sp['xy'] or sp['rotate'] or sp['flip'] or sp['offset'] or sp['ts'] or sp['geometry']:
                return  # no change to an explicitly requested pose
            pos = {m: (a['x'], a['y']) for m, a in atoms.items() if a['species'] == sid}
            x, y = (sum(q[k] for q in pos.values()) / len(pos) for k in (0, 1))
            center = cx + expand * (x - cx), cy + expand * (y - cy)
            edges = [(b['a'], b['b']) for b in panel['bonds'] if b['a'] in pos and b['b'] in pos]
            scale = expand if sid in touched else 1.
            local = {m: ((u-x)*scale, (v-y)*scale) for m, (u, v) in pos.items()}
            if scale > 1:
                # Include the adjacent labels and the atoms that carry them.
                region = set(involved)
                for _ in range(2):
                    region.update({m for edge in edges if region.intersection(edge) for m in edge})
                bounds = [(u, v, scale if u in region or v in region else 1.) for u, v in edges]
                mol = lay.mol[sid]
                maps = {ref: mol.idx[int(ref.rsplit(':', 1)[1])] for ref in pos}
                ring = [(u, v, cap) for u, v, cap in bounds if frozenset((maps[u], maps[v])) in mol.ring_bonds]
                for _ in range(20):
                    moved = False
                    for u, v, bound in ring:
                        length = math.dist(local[u], local[v])
                        if length <= bound + .0001:
                            continue
                        step = [(a - b) * .5 * (1 - bound / length) for a, b in zip(local[u], local[v])]
                        local[u] = tuple(a - b for a, b in zip(local[u], step))
                        local[v] = tuple(a + b for a, b in zip(local[v], step))
                        moved = True
                    if not moved:
                        break
                # A bridge can shorten by moving the whole branch, retaining
                # the original angle at both ends and every downstream bond.
                for u, v, cap in bounds:
                    if (u, v, cap) in ring:
                        continue
                    length = math.dist(pos[u], pos[v])
                    if not length:
                        continue
                    ratio = min(scale, cap / length)
                    delta = [local[u][k] - local[v][k] + ratio * (pos[v][k] - pos[u][k]) for k in (0, 1)]
                    branch = set(mol.subtree(maps[v], maps[u]))
                    for ref, i in maps.items():
                        if i in branch:
                            local[ref] = tuple(a + b for a, b in zip(local[ref], delta))
                if collision and not panel['curved']:
                    rotatable[sid] = (local, center)
            lay.xy[sid] = {int(m.rsplit(':', 1)[1]): (u+center[0], v+center[1]) for m, (u,v) in local.items()}
    for angle in ((0, 45, -45, 90, -90, 135, -135, 180) if rotatable else (0,)):
        for sid, (local, (x, y)) in rotatable.items():
            lay.xy[sid] = {int(m.rsplit(':', 1)[1]): (u+x, v+y) for m,(u,v) in layout.transform(local, angle).items()}
        yield specutil._assemble(spec, lay.arrange()), {}


def _panel_settings(picks):
    """Extract only the chosen panel from each full-figure trial."""
    choice, extra = {}, {}
    for pid, candidate in picks.items():
        settings = candidate[0]
        if pid in settings['choice']:
            choice[pid] = settings['choice'][pid]
        extra.update({pair: v for pair, v in settings['extra'].items() if _pair_panel(pair) == pid})
    return dict(choice=choice, extra=extra)


def _panel_neighbors(chosen, ranked, affected, tried):
    """Try one runner-up per affected panel, then the pair if both changed."""
    joined = _panel_settings(chosen)
    runners = {}
    for pid in sorted(affected):
        for candidate in ranked.get(pid, ()):
            trial = dict(chosen)
            trial[pid] = candidate
            settings = _panel_settings(trial)
            if settings == joined:
                continue
            runners.setdefault(pid, candidate)
            if settings not in tried:
                yield settings
                break
    # When the two individual swaps reproduce the same-rank trials,
    # swapping both covers the one remaining corner of the 2 x 2 grid.
    if len(runners) == 2:
        other = _panel_settings({**chosen, **runners})
        if other not in tried:
            yield other


def _alternate_panels(spec, search, deferred, fig, current, job, notes):
    """Use only leftover evaluations. Accept only a passing alternative."""
    if current['ok'] or not search.left:
        return
    jobs = []
    for settings, options in deferred:
        try:
            r = specutil.resolve(specutil._Prepared(spec, _choice=settings['choice'], _extra=settings['extra']))
        except (specutil.SpecError, ValueError) as exc:
            notes.append('panel combination: %s' % exc)
            continue
        jobs.append(_retain_growth((r, options), job))
        if len(jobs) == search.left:
            break
    if jobs:
        selected = search.improve(jobs, fig, current, job, 'alternate panel combination')
        if selected[1]['ok']:
            return selected


def _panel_proposals(spec, search, fig, result, base, initial_job, routes, notes, deferred):
    """Use local scores to combine panel edits, then compare complete layouts."""
    import layout
    arrows_in = {p['id']: {c['id'] for c in p['curved']} for p in fig.resolved['panels']}
    panel_of = {a: pid for pid, ids in arrows_in.items() for a in ids}

    def resolve(settings):
        return specutil.resolve(specutil._Prepared(spec, _choice=settings['choice'], _extra=settings['extra']))

    panels = sorted(set(_affected_panels(result))
                    | {panel_of[a] for a in routes if a in panel_of})
    options = _retain_growth((fig.resolved, _repair_options(fig, result)), initial_job)[1]
    pool = []                      # (settings, resolved, note, figure, checks)

    def add(cands):
        found = search.score([(r, options) for _, r, _ in cands])
        pool.extend((s, r, note, f, ch) for (s, r, note), (f, ch, _) in zip(cands, found))
        return pool[len(pool) - len(found):]

    def ranks(which, low, high):
        try:
            return [(dict(choice=dict.fromkeys(which, k), extra={}), r, 'settled layout %d of panel %s' % (k, ', '.join(which)))
                    for k, r in specutil.resolve_candidates(spec, which, high, first=low)]
        except Exception as exc:
            notes.append('first layout: settle\'s other layouts: %s: %s' % (type(exc).__name__, exc))
            return []
    cands = ranks(panels, 1, FIRST_RANKS[0])
    gaps = _gaps(result) if 'species_gap' in result['failed'] else {}
    for margin in GAP_MARGINS if gaps else ():
        extra = {pair: max(0.0, layout.SPECIES_GAP - g / fig.bond_pt) + margin
                 for pair, g in gaps.items()}
        try:
            settings = dict(choice={}, extra=extra)
            cands.append((settings, resolve(settings), 'molecules drawn closer than half a bond '
                          'laid out apart: %s' % ', '.join(' and '.join(sorted(p)) for p in gaps)))
        except Exception as exc:
            notes.append('first layout: more white between molecules: %s: %s' % (type(exc).__name__, exc))
    add(cands)
    # Keep the current drawing on ties. Rank new layouts by their changes, independently of batch order.
    picks = {p: (check_rules.figure_key(base, p, arrows_in.get(p, ())), None) for p in panels}

    def order(c):
        return _warnings(c[4]), _panel_cost(c[0]), _order(c[1])

    ranked = {p: [] for p in panels}

    def pick(found):
        for p in panels:
            for c in found:
                s, ch = c[0], c[4]
                applies = p in s['choice'] or any(_pair_panel(pair) == p for pair in s['extra'])
                if ch is None or not applies or not check_rules.protected_kept(base, ch, p) \
                        or _more_signals(base, ch, arrows_in.get(p, ()), near_too=False):
                    continue
                key = check_rules.figure_key(ch, p, arrows_in.get(p, ()))
                ranked[p].append((key, c))
                previous, prior = picks[p]
                if key < previous or (prior and key == previous and order(c) < order(prior)):
                    picks[p] = (key, c)
    pick(pool)
    still = [p for p in panels if picks[p][0][0] > 0]
    if still:
        pick(add(ranks(still, FIRST_RANKS[0] + 1, FIRST_RANKS[1])))
    chosen = {p: c for p, (_, c) in picks.items() if c is not None}
    if chosen:
        joined = _panel_settings(chosen)
        note = 'first layout of panel %s: ' % ', '.join(sorted(chosen)) + '; '.join(dict.fromkeys(c[2] for c in chosen.values()))
        if not any(c[0] == joined for c in pool):
            try:
                add([(joined, resolve(joined), note)])
            except Exception as exc:
                notes.append('first layout: %s: %s' % (type(exc).__name__, exc))
        jobs = [(c[1], options) for c in pool]
        found = [(c[3], c[4], None) for c in pool]
        combined = next((i for i, c in enumerate(pool) if c[0] == joined), None)
        if len(panels) > 1 and combined is not None and (check := pool[combined][4]) and not check['ok']:
            affected = set(_affected_panels(check)) & set(panels)
            alternatives = {p: [c for key, c in sorted(ranked[p], key=lambda v: (v[0], order(v[1])))]
                            for p in affected}
            # Delay resolution until all regular moves have failed. No extra
            # evaluation budget and no changes to an already passing layout.
            for setting in _panel_neighbors(chosen, alternatives, affected, [c[0] for c in pool]):
                deferred.append((setting, options))
        k = _choose(base, found, jobs, joined=combined, preference=lambda i: _panel_cost(pool[i][0]))
        if k is not None:
            settings, _, reason, candidate, checked = pool[k]
            return (candidate, checked, jobs[k], [reason]), settings


def _projection_moves(spec, fig, result, pid, job):
    """Rotate free branches at the rim of a projection, preserving the ring and all specified substituents."""
    import layout
    import layout_repair
    affected = {ref for name in result['failed'] for finding in result['checks'][name]['findings']
                if pid in finding.panels for ref in finding.atoms}
    targets = [sp for sp in spec['species'] if sp['panel'] == pid and sp.get('projection')
               and any(ref.startswith(sp['id'] + ':') for ref in affected)]
    if not targets:
        return
    lay = layout.Layout(spec)
    for panel in fig.resolved['panels']:
        for a in panel['atoms']:
            if a.get('kind') != 'center':
                lay.xy.setdefault(a['species'], {})[int(a['ref'].rsplit(':', 1)[1])] = (a['x'], a['y'])
    for sp in targets:
        sid, fixed = sp['id'], sp['xy']
        mol = lay.mol[sid]
        for root in sorted(fixed):
            i = mol.idx[root]
            for j in mol.adj[i]:
                if mol.map[j] in fixed or mol.order[frozenset((i, j))] != 1 or frozenset((i, j)) in mol.ring_bonds:
                    continue
                branch = {mol.map[k] for k in mol.subtree(j, i)}
                if branch.intersection(fixed) or not any('%s:%s' % (sid, m) in affected for m in branch):
                    continue
                for angle in (-30, 30, -45, 45):
                    pos = layout_repair._turn(lay.xy[sid], root, branch, angle)
                    if lay.ez_kept(sid, pos):
                        trial = layout.Layout(spec)
                        trial.xy = copy.deepcopy(lay.xy)
                        trial.xy[sid] = pos
                        yield _retain_growth((specutil._assemble(spec, trial.arrange()), {}), job)


def optimize_layout(spec, search, fig, result, initial_job=None):
    """Choose complete jobs in memory. Only export after all proposal rounds."""
    import layout
    import layout_repair
    notes = []
    routes = [s[1] for s in result.get('signals') or [] if s[0] == 'route']
    layout_failed = set(result['failed']) & set(SETTLE_CHECKS)
    numbers = set(result['failed']) & {'number_place', 'number_clear'}
    if not (layout_failed or routes or numbers or _local_arrows(fig, result) or _spacing(fig).gaps or _retryable(result)):
        return search, notes
    base = check_rules.run_checks(fig, scoring=True) if fig.svg_text else result
    for proposals, reason in ((_coupled_layouts(spec, fig, result), 'joint label, number and charge spacing'),
                              (_number_frames(spec, result), 'numbered scaffold orientation')):
        jobs = [_retain_growth(job, initial_job) for job in proposals]
        if not jobs:
            continue
        chosen, checked, job, reasons = search.improve(jobs, fig, base, None, reason)
        if checked['ok'] and job is not None:
            search.remember(job, checked, reasons)
            return search, notes
    cur_fig, cur, cur_job, cur_notes = fig, base, initial_job, []
    prepared = spec

    def keep(selected):
        nonlocal cur_fig, cur, cur_job
        cur_fig, cur, cur_job, reasons = selected
        cur_notes.extend(reasons)
        search.remember(cur_job, cur, cur_notes)

    def improve(jobs, reason):
        if search.left:
            keep(search.improve(jobs, cur_fig, cur, cur_job, reason))

    pinned = {s['id'] for s in spec.get('species', ()) if s.get('xy') or s.get('offset')}

    def separate():
        # The same contact can also fail a label or bond check. Evaluate
        # spacing whenever it is implicated, then check the whole candidate.
        if search.left and set(cur['failed']) & {'species_gap', 'overlap_charge', 'overlap_text_bond'}:
            jobs = _separate_products(cur_fig, cur, cur_job, pinned)
            # The spacing search already ranks shifts by clearance and then distance.
            keep(search.improve(jobs, cur_fig, cur, cur_job, 'molecular groups moved apart', preference=lambda i: i))

    deferred = []
    if layout_failed or routes:
        proposal = _panel_proposals(spec, search, fig, result, base, initial_job, routes, notes, deferred)
        if proposal:
            selected, settings = proposal
            keep(selected)
            prepared = specutil._Prepared(spec, _choice=settings['choice'], _extra=settings['extra'])
    if not cur_notes:
        search.remember(cur_job, cur, [])
    separate()
    if spec['number_of'] and set(cur['failed']) & {'overlap_arrow_bond', 'arrows_ends', 'overlap_arrow_text'}:
        affected = _affected_panels(base, cur)
        try:
            roomy = specutil.resolve_candidates(spec, affected, FIRST_RANKS[0], reserve_numbers=True)
        except (layout.LayoutError, ValueError) as exc:
            notes.append('number spacing: %s' % exc)
            roomy = []
        if roomy:
            jobs = [(r, _repair_options(cur_fig, cur)) for _, r in roomy]
            improve(jobs, 'space around numbered atoms')
    # Moving a label to make room for a number can create a collision at
    # the original bond length. Score the joint move before changing the
    # molecular layout, while both original positions are still available.
    joint = _in_turn([iter(_number_spacing_jobs(cur_fig, cur)), iter(_number_owner_jobs(cur_fig, cur))],
                     SECOND_SIZE, notes)
    if joint:
        improve(joint, 'number placement with label spacing')
    for _ in range(SECOND_ROUNDS if layout_failed or routes else 0):     # (a number, hooks or crowded marks alone: none)
        if not (_retryable(cur) and set(cur['failed']) & (set(SETTLE_CHECKS) | layout_repair.KINDS)) \
                or search.left <= 0:
            break
        jobs = _in_turn([_layout_moves(prepared, cur_fig, cur), _pair_moves(cur_fig, cur, pinned)],
                        SECOND_SIZE, notes)
        if not jobs:
            break
        moves = [_retain_growth(j[:2], cur_job) for j in jobs]
        found = search.score(moves)
        k = _choose(cur, found, moves, preference=lambda i: jobs[i][3])
        if k is None:
            break
        keep((*found[k][:2], moves[k], [jobs[k][2]]))
    if set(cur['failed']) & {'number_place', 'number_clear'}:
        keep(_number_round(search, cur_fig, cur, cur_job))
    for maker, reason in ((_text_jobs, 'text moved clear'), (_placement_jobs, 'charge or arrow seat')):
        if not cur['ok'] and search.left:
            improve((_retain_growth(j, cur_job) for j in maker(cur_fig, cur)), reason)
    if not cur['ok'] and search.left:
        jobs = _growth_jobs(cur_fig, cur, _grown_bonds(cur_job))
        improve((_retain_growth(j, cur_job) for j in jobs), 'crowded bond grown')
    search.room = cur['ok']
    keep(_room_round(search, cur_fig, cur, cur_job))
    search.room = False
    if search.left and (ids := _local_arrows(cur_fig, cur)):
        f, ch, job, short = _hook_round(search, cur_fig, cur, cur_job, ids)
        if short:
            keep((f, ch, job, [_hook_note(short)]))
    separate()
    if deferred:
        alternative = _alternate_panels(spec, search, deferred, cur_fig, cur, cur_job, notes)
        if alternative and check_rules.protected_kept(base, alternative[1]):
            keep(alternative)
    if not cur['ok'] and search.left and any(sp.get('projection') for sp in spec['species']):
        for pid in _affected_panels(cur):
            improve(_projection_moves(spec, cur_fig, cur, pid, cur_job), 'branch turned outside the projection')
    return search, notes


def _bend_jobs(fig, result, job):
    """Clear an automatic arc by adjusting its bend or freeing its donor's lone-pair side."""
    resolved, options = job
    automatic = {c['id']: c for c in fig.curved if c.get('electrons', 2) == 2 and c.get('bend') is None}
    pairs = {c['id']: frozenset(c['to']['refs']) for c in fig.curved
             if c.get('electrons') == 1 and c.get('to', {}).get('kind') == 'gap' and c.get('bend') is None}
    fixed = _fixed_curved(fig.saved, lambda i: True)
    for w in result['checks'].get('arrows_clear', {}).get('warnings', ()):
        if w.kind == 'arrow' and len(w.arrows) == 2:
            a, b = w.arrows
            if a in pairs and pairs[a] == pairs.get(b) and b in fixed:
                # Try each of the two shallowest standard bends on one fishhook at a time.
                # The tips must still point at the same place on the forming bond.
                arc = fixed.get(a)
                for bend in (0.18, 0.3):
                    if arc and abs(arc['bend']) > bend:
                        adjusted = dict(arc, bend=math.copysign(bend, arc['bend']))
                        # Reusing rounded coordinates for unrelated arrows can shift their CDXML endpoints.
                        routes = {**(options.get('fixedCurved') or {}), a: adjusted, b: fixed[b]}
                        yield resolved, dict(options, fixedCurved=routes)
            if a not in automatic or b not in automatic:
                continue
        elif w.kind != 'bond' or w.arrows[0] not in automatic:
            continue
        aid = w.arrows[0]
        donor = automatic[aid].get('from', {})
        if donor.get('kind') == 'atom':
            ref, = donor['refs']
            # A horizontal H can block the side facing the target and force
            # a long arc around the molecule. Test the opposite label order.
            for atom in fig.saved['atoms']:
                if atom['ref'] != ref or atom.get('align') not in ('left', 'right'):
                    continue
                if not fig.atoms[ref].get('display_h', atom.get('h')):
                    continue
                trial = copy.deepcopy(resolved)
                source = next(a for p in trial['panels'] for a in p['atoms'] if a['ref'] == ref)
                if 'native_align' not in source:
                    source['native_align'] = 'left' if atom['align'] == 'right' else 'right'
                    yield trial, options
                break
        arc = fixed.get(aid)
        if not arc or not arc['bend']:
            continue
        chord = math.dist(arc['from'], arc['to']) * fig.bond_pt
        shift_pt = w.threshold if w.kind == 'arrow' else w.threshold / 2
        if not chord or abs(arc['bend']) * chord <= shift_pt:
            continue
        for shift in (-shift_pt, shift_pt):
            adjusted = dict(arc, bend=arc['bend'] + shift / chord)
            yield resolved, dict(options, fixedCurved={**fixed, aid: adjusted})


def _crossed_turns(spec, result):
    hits = {aid for w in result['checks'].get('overlap_arrow_bond', {}).get('warnings', ())
            if w.exception == 'own atom' for aid in w.arrows}
    return _local_turns(spec, hits)


def _local_turns(spec, hits):
    """Bonds sharing an atom that need space for their automatic curved arrow."""
    turns = {}
    if hits:
        for panel in spec['panels']:
            for arc in panel['arrows']:
                if arc['id'] not in hits or arc.get('bend') is not None:
                    continue
                a, b = arc['from'], arc['to']
                sid = a['sid']
                sp = spec['species_by_id'][sid]
                if b['sid'] != sid or not a.get('atom2') or not b.get('atom2') or sp['xy'] or sp.get('ts') or sp.get('geometry'):
                    continue
                u, v = {a['atom'], a['atom2']}, {b['atom'], b['atom2']}
                if len(u & v) == 1:
                    turns.setdefault(sid, []).append((next(iter(u & v)), *sorted(u ^ v)))
    return turns


def _turn_layout(trial, lay, turns, original):
    """Later panels can inherit the new orientation. Keep their original geometry and place the rows again."""
    changed = {trial['species_by_id'][sid]['panel'] for sid in turns}
    for panel in original.resolved['panels']:
        if panel['id'] not in changed:
            for atom in panel['atoms']:
                lay.xy[atom['species']][int(atom['ref'].rsplit(':', 1)[1])] = atom['x'], atom['y']
    resolved = specutil._assemble(trial, lay.arrange())
    atoms = {a['ref']: a for p in resolved['panels'] for a in p['atoms']}
    _keep_saved_marks(atoms, original.saved, tuple(pid + '.' for pid in changed))
    return resolved


def _wedge_clearance(spec, search, fig, result, previous):
    """Open a tight bond-to-bond turn around its own hashed wedge."""
    hashed = {frozenset((b['a'], b['b'])) for b in fig.bonds if b.get('style') == 'hash'}
    hits = {c['id'] for w in result['checks']['arrows_clear']['warnings']
            if w.kind == 'bond' and frozenset(w.atoms) in hashed for c in fig.curved
            if c['id'] in w.arrows and any(set(w.atoms) == set(c[end]['refs']) for end in ('from', 'to'))}
    turns = _local_turns(spec, hits)
    if not turns or not search.left:
        return
    trial = copy.deepcopy(spec)
    for sid, pairs in turns.items():
        trial['species_by_id'][sid]['wide_turns'] = pairs
    capture = {}
    try:
        specutil.resolve(trial, capture=capture)
        resolved = _turn_layout(trial, capture['layout'], turns, fig)
    except (ValueError, specutil.SpecError):
        return
    job = _retain_growth((resolved, _repair_options(fig, result)), previous)
    placed, checked, error = search.score([job])[0]
    if error:
        return
    if checked['failed'] == ['species_gap']:
        pinned = {s['id'] for s in trial['species'] if s.get('xy') or s.get('offset')}
        gaps = _separate_products(placed, checked, job, pinned)
        placed, checked, job, _ = search.improve(gaps, placed, checked, job, 'molecular spacing', preference=lambda i: i)
    if not checked['ok'] or _near_count(checked) >= _near_count(result):
        return
    # The number at the shared atom may now sit closer to a neighboring label.
    if search.left and _added_warnings(result, checked):
        close = {w.atoms[0] for w in checked['checks']['number_place']['warnings'] if w.kind == 'number margin'}
        extra = []
        for sid, pairs in turns.items():
            for center, a, b in pairs:
                ref = '%s:%d' % (sid, center)
                for end in ('%s:%d' % (sid, a), '%s:%d' % (sid, b)):
                    if ref in close and frozenset((ref, end)) not in hashed:
                        extra.append(dict(a=ref, b=end, move=end, ratio=STRETCH_RATIOS[0]))
        if extra:
            job = job[0], dict(job[1], stretchBonds=job[1].get('stretchBonds', []) + extra)
            _, checked, error = search.score([job])[0]
    if not error and checked['ok'] and _near_count(checked) < _near_count(result) and not (
            _added_warnings(result, checked) or _more_signals(result, checked) or _closer(result, checked)):
        return job, checked


def _alternate_shape(spec, search, start, *, displaced=(), blocked=(), turns=None, original=None):
    """Try another shape for a distorted end group, a blocked contact or a local arrow."""
    if not search.left or not (displaced or blocked or turns):
        return
    trial = copy.deepcopy(spec)
    for sid in displaced:
        trial['species_by_id'][sid]['xy'] = {}
    for sid in blocked:
        trial['species_by_id'][sid]['open_contacts'] = True
    for sid, pairs in (turns or {}).items():
        trial['species_by_id'][sid]['neighbor_bonds'] = pairs
    try:
        capture = {} if turns else None
        job = specutil.resolve(trial, capture=capture), {}
    except (ValueError, specutil.SpecError):
        return
    candidate, checked, error = search.score([job])[0]
    if error:
        return
    reasons = []
    if not checked['ok'] or turns:
        # Reuse the same search and budget. An incomplete trial must never
        # replace the original placement or enter the export fallback list.
        previous = len(search.history)
        optimize_layout(trial, search, candidate, checked)
        if len(search.history) == previous and not checked['ok']:
            return
        if len(search.history) > previous:
            job, checked, reasons = search.history[-1]
            del search.history[previous:]
    if turns:
        if not search.left or not checked['ok']:
            return
        resolved = _turn_layout(trial, capture['layout'], turns, original)
        job = _retain_growth((resolved, _repair_options(candidate, checked)), job)
        _, checked, error = search.score([job])[0]
        if error or _crossed_turns(trial, checked) or _added_warnings(start, checked) or _more_signals(start, checked):
            return
    if checked['ok'] and check_rules.protected_kept(start, checked):
        search.remember(job, checked, ['alternate initial shape: ' + ', '.join(displaced or blocked or turns)] + reasons)
        return True


def _plan_layout(spec, resolved, out, args, wrap, plan):
    """Solve on type metrics and path coordinates. No output figure exists here."""
    import layout_repair
    import octet_draw
    timing = plan.setdefault('timings_s', {})
    seed = resolved, wrap({})
    data = octet_draw.score([seed], out, timing=timing, **args)[0]
    if isinstance(data, Exception):
        raise data
    t = time.monotonic()
    fig = check_rules.scored_figure(data)
    fig.prepared = data.get('prepared')
    start = check_rules.run_checks(fig, scoring=True)
    timing['checks'] = time.monotonic() - t
    search = _Search(out, fig, args, plan, wrap)
    search.cache[search.key(seed)] = fig, start, None
    notes = []
    displaced = list(layout_repair.displaced_terminals(spec, fig, _affected_panels(start))) if start['failed'] else []
    turns = _crossed_turns(spec, start) if start['ok'] else None
    if not _alternate_shape(spec, search, start, displaced=displaced, turns=turns, original=fig):
        search, notes = optimize_layout(spec, search, fig, start)
        # Keep a successful placement. Only reopen the temporary ring if the
        # external hydrogen bond still crosses the folded molecule.
        best = search.history[-1][1] if search.history else start
        if 'bond_crossing' in best['failed']:
            blocked = sorted(set(layout_repair.blocked_contacts(spec, best)))
            if blocked:
                search.remaining = max(search.remaining, OPEN_DRAWS)
            _alternate_shape(spec, search, start, blocked=blocked)
    job, current, reasons = search.history[-1] if search.history else ((resolved, {}), start, [])
    if search.left and current['ok'] and _near_count(current) and not any(
            s[0] == 'route' for s in current.get('signals') or ()):
        placed = search.cache[search.key((job[0], wrap(job[1])))][0]
        bends = _bend_jobs(placed, current, job)
        _, checked, candidate, why = search.improve(bends, placed, current, job, 'arrow clearance')
        if why and _near_count(checked) < _near_count(current) and not _added_warnings(current, checked):
            search.remember(candidate, checked, reasons + why)
        elif alternative := _wedge_clearance(spec, search, placed, current, job):
            search.remember(*alternative, reasons + ['arrow clear of hashed wedge'])
    plan['seed'] = _verdict(start)
    plan['evaluations'] = 1 + plan.pop('draws')
    plan['spacing_evaluations'] = plan.pop('room_draws')
    if not search.history:
        return (resolved, {}), notes, search
    job, predicted, reasons = search.history.pop()
    plan['accepted'] = reasons
    plan['predicted'] = _verdict(predicted)
    return job, notes + reasons, search


def _export_choice(search, original, initial, draw, notes):
    """Keep the original until a scored layout passes the complete file checks."""
    import octet_draw
    out = search.out
    for (resolved, options), predicted, reasons in reversed(search.history):
        try:
            with tempfile.TemporaryDirectory(dir=out, prefix='.candidate-') as tmp:
                dest = Path(tmp)
                draw(resolved, dest, options=options, **search.args)
                _complete(dest)
                chosen = check_rules.load_figure(dest)
                chosen.name = original.name
                full = check_rules.run_checks(chosen)
                if ('cdxml' in full['failed'] or not check_rules.protected_kept(initial, full)
                        or not check_rules.protected_kept(predicted, full)
                        or check_rules.figure_key(full) > check_rules.figure_key(predicted)
                        or not set(full['failed']).issubset(initial['failed'])
                        or check_rules.figure_key(full) > check_rules.figure_key(initial)):
                    notes.append('candidate rejected on read-back: ' + ', '.join(full['failed']))
                    continue
                for name in OUTPUTS:
                    os.replace(dest / name, out / name)
                search.stats['accepted'] = reasons
                search.stats['selected'] = _verdict(predicted)
                known = set(original.resolved.get('notes', []))
                return chosen, full, notes + reasons + [n for n in resolved.get('notes', []) if n not in known]
        except (check_rules.InputError, octet_draw.OctetError, ValueError) as exc:
            notes.append('candidate export failed: %s' % exc)
    return original, initial, notes


def _crowded_arrows(result):
    """Use the same findings to request and to verify a shorter route."""
    near = set()
    checks = result['checks']
    for name in ('overlap_arrow_bond', 'overlap_arrow_text', 'overlap_arrow_arrow'):
        for x in checks.get(name, {}).get('findings', []):
            if name != 'overlap_arrow_arrow' or x.kind in ('touch', 'heads'):
                near.update(x.arrows)
    for w in checks.get('arrows_clear', {}).get('warnings', []):
        if w.kind in ('arrow', 'label', 'bond'):
            near.update(w.arrows)
    for x in checks.get('arrows_shape', {}).get('findings', []):
        if x.kind == 'loop':
            near.update(x.arrows)
    return near


def _local_arrows(fig, result):
    """Crowded local arrows and other local arrows that share one of their atoms."""
    near = _crowded_arrows(result)
    local = {}
    for panel in fig.resolved['panels']:
        for c in panel['curved']:
            a, b = c['from'], c['to']
            if (a['kind'] == 'bond' and b['kind'] == 'atom' and b['refs'][0] in a['refs']) or \
                    (a['kind'] == 'atom' and b['kind'] == 'bond' and a['refs'][0] in b['refs']):
                local[c['id']] = set(a['refs']) | set(b['refs'])
    chosen = {i for i in near if i in local}
    return sorted(chosen | {i for i, atoms in local.items() if any(atoms & local[j] for j in chosen)})


ROOM_PT = check_rules.LETTER_CLEAR_PT           # the letters of two atoms that are not bonded, and a charge circle and another atom's letters or
                        # bonds, keep this apart (check_rules.LETTER_CLEAR_PT); two bonded atoms' labels are left to the
                        # label-bond checks
ROOM_MARK_PT = 3.0      # the other marks (numbers, lone-pair and radical dots) of two atoms of one molecule keep this apart
ROOM_CHECKED = 5.0      # a pair the checks fail (closer than ROOM_PT) counts its shortfall this many times, so that it is
                        # parted first and a small shortfall of it is still worth a drawing
ROOM_RATIOS = (1.1, 1.2, 1.3, check_rules.RULES["STRETCH_CAP"])   # a bond grown to part them reaches one of these many standard lengths (the least
                                    # growth among the best predictions; rules.STRETCH_CAP is the last)


ROOM_DRAWS = 10         # room candidates scored for a figure that passes the checks, apart from MAX_RETRY_DRAWS (one
                        # that fails scores them within MAX_RETRY_DRAWS)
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
    # A full-size number attached to the element moves with its atom, too.
    items += [(t['numbered_atom'], 'label_number', tuple(t['box'])) for t in fig.report.get('texts') or []
              if t.get('box') and t.get('numbered_atom') and mine(t['numbered_atom'])]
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
    nbr = collections.defaultdict(set)
    for b in fig.bonds:
        nbr[b['a']].add(b['b'])
        nbr[b['b']].add(b['a'])
    boxes, shifted_h = [], set()
    hydrogens = check_rules.folded_h_boxes(fig)
    for ref, kind, box in items:
        dx, dy = shift.get(ref, zero)
        moved = (box[0] + dx, box[1] + dy, box[2] + dx, box[3] + dy)
        if (ref, box) in hydrogens:
            shifted_h.add((ref, moved))
        boxes.append((ref, kind, moved))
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
            if {ka, kb} == {'label_number', 'number'}:
                continue                              # the free number is seated separately around the fixed caption
            if ka == kb == 'label':                   # as check_rules.det_overlap_text_text measures it
                full = check_rules.separate_labels(nbr[ra] & nbr[rb], a, b, (ra, a) in shifted_h or (rb, b) in shifted_h)
                note(ra, rb, check_rules.box_gap(a, b), ROOM_PT if full else ROOM_MARK_PT)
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


_Spacing = collections.namedtuple('_Spacing', 'gaps crowd shortfall smallest_failure')


def _spacing(fig):
    """Measure a scored figure once. Hypothetical moves use separate, shifted ink."""
    if not hasattr(fig, '_spacing'):
        failing = {}
        gaps = _room_gaps(fig, *_room_ink(fig), failing=failing)
        crowd = sorted((g, a, b) for (a, b), g in gaps.items())
        fig._spacing = _Spacing(gaps, crowd, sum(ROOM_PT - g for g in gaps.values()),
                                min(failing.values(), default=math.inf))
    return fig._spacing


def _room_need(fig, was):
    """Close the smallest failing gap, or gain up to half a point of total clearance."""
    return min(0.5, was, _spacing(fig).smallest_failure - 1e-6)


def _spacing_options(fig, result, crowd, done):
    """Address failed pairs before optimizing the total whitespace across panels."""
    pairs = {frozenset((x.atoms[0], other))
             for name in ('overlap_text_text', 'overlap_text_bond') if name in result['failed']
             for x in result['checks'][name]['findings'] if x.kind == 'letters near' and x.atoms
             for other in x.atoms[1:]}
    if pairs:
        targets = [c for c in crowd if frozenset(c[1:]) in pairs]
        if targets and len(targets) < len(crowd):
            was, options = _room_options(fig, targets, done)
            if options and options[0][0] <= was - _room_need(fig, was):
                return was, options
    return _room_options(fig, crowd, done)


def _branch_side(adj, start, cut):
    seen, stack = {start}, [start]
    while stack:
        x = stack.pop()
        for y in adj[x]:
            if not (x == start and y == cut) and y not in seen:
                seen.add(y)
                stack.append(y)
    return seen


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
            su = _branch_side(adj, u, v)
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
    return was_now, [(p, g, [s[0] for s in c]) for p, g, c in first + later]


def _room_job(fig, saved, grown, result):
    """A room candidate's (resolved, options): the bonds grown (all rounds so far) drawn by stretchBonds; the label
    alignments kept everywhere. A whole branch moves, so a hydrogen bond can change direction at a distant
    charged atom. Recompute charges, numbers and arrows in every panel whose geometry changed."""
    pids = {u.split('.', 1)[0] for u, _, _, _ in grown}
    resolved = copy.deepcopy(fig.resolved)
    atoms = {x['ref']: x for p in resolved['panels'] for x in p['atoms']}
    for kept in saved.get('atoms', []):
        if kept['ref'] in atoms:
            atoms[kept['ref']]['native_align'] = kept.get('align')
            if kept['ref'].split('.', 1)[0] in pids:
                atoms[kept['ref']].pop('charge_angle', None)
            elif kept.get('charge_angle') is not None:
                atoms[kept['ref']]['charge_angle'] = kept['charge_angle']
    mine = {c['id'] for p in resolved['panels'] if p['id'] in pids for c in p['curved']}
    return resolved, {**_repair_options(fig, result),
                      'stretchBonds': [{'a': u, 'b': v, 'move': m, 'ratio': r} for u, v, m, r in grown],
                      'repairArrowIds': sorted(mine),
                      'fixedCurved': _fixed_curved(saved, lambda i: i not in mine),
                      'fixedNumbers': {n['ref']: n for n in saved.get('numbers', []) if n['ref'].split('.', 1)[0] not in pids}}


TEXT_SEATS = 4          # places of a moved free text drawn at once
TEXT_CLEAR_PT = 2.0     # a moved free text keeps this much from letters and ink


def _text_hits(result):
    """The free texts named in failed overlap findings with a letter, a bond or another name."""
    return {t for n in ('overlap_text_text', 'overlap_text_bond') if n in result['failed']
            for x in result['checks'][n]['findings'] for t in x.texts}


def _text_jobs(fig, result):
    """Nearby positions for a free text whose predicted clearance was too small."""
    names = _text_hits(result)
    if not names:
        return []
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
                        seats.append((math.hypot(c[0] - at[0], c[1] - at[1]), c))     # nearest its own atom
            for _, c in sorted(seats)[:TEXT_SEATS]:
                shift = {'center': 0.0, 'left': w / 2.0, 'right': -w / 2.0}.get(t['align'], 0.0)
                resolved = copy.deepcopy(fig.resolved)
                moved = resolved['panels'][[q['id'] for q in resolved['panels']].index(p['id'])]['texts'][i]
                moved['x'], moved['y'] = (c[0] - shift) / bpt, c[1] / bpt
                jobs.append((resolved, _repair_options(fig, result)))
    return jobs[:TEXT_SEATS * 2]


def _number_variants(fig, saved, resolved, options, atoms_named):
    """Number seats beside the plain retry (resolved, options with repairNumbers) for the numbered atoms atoms_named:
    a numbered atom whose label writes H (CH2) with its H on each other side, then its bonds grown to 1.1 and 1.2
    standard lengths (as far as a local arrow's bond may grow), so that its neighbours, their marks and its own marks
    stand farther off (the arrows and numbers of its panel placed again around the moved atoms).  Returns (jobs, sides):
    sides (atom, align) or ('stretch', atom, ratio)."""
    import copy
    jobs, sides = [], []
    bonds = collections.Counter(r for p in fig.resolved['panels'] for b in p['bonds'] for r in (b['a'], b['b']))
    numbered = {n['ref'] for n in saved.get('numbers', [])}

    def free_panel(ref):
        # Moving a written H can displace a neighbouring number or an arrow,
        # just as growing a bond can. Only the affected panel needs new seats.
        pid = ref.split('.', 1)[0]
        mine = {c['id'] for p in fig.resolved['panels'] if p['id'] == pid for c in p['curved']}
        updated = dict(options, fixedCurved={k: v for k, v in options['fixedCurved'].items() if k not in mine},
                       fixedNumbers={k: v for k, v in options['fixedNumbers'].items() if not k.startswith(pid + '.')})
        if 'repairArrowIds' in options:
            updated['repairArrowIds'] = sorted(set(options['repairArrowIds']) | mine)
        return updated

    for ref, align in _label_directions(saved, numbered & atoms_named, resolved):
        if bonds.get(ref, 0) < 2 and align in ('above', 'below'):
            continue
        variant = copy.deepcopy(resolved)
        next(a for p in variant['panels'] for a in p['atoms'] if a['ref'] == ref)['native_align'] = align
        jobs.append((variant, free_panel(ref)))
        sides.append((ref, align))
    for ref in sorted(numbered):
        if bonds.get(ref) and ref in atoms_named:
            for ratio in (1.1, 1.2):
                jobs.append((resolved, dict(free_panel(ref), stretchAt={'refs': [ref], 'ratio': ratio})))
                sides.append(('stretch', ref, ratio))
    return jobs, sides


def _number_frames(spec, result):
    """Rebuild a repeated scaffold if the same number is misplaced across panels."""
    if 'number_place' not in result['failed']:
        return
    groups = {}
    for entry in result['tables']['numbers']:
        if entry['margin_pt'] >= 0:
            continue
        sid, atom = entry['ref'].rsplit(':', 1)
        sp = spec['species_by_id'][sid]
        if not any(sp.get(k) for k in ('xy', 'rotate', 'flip', 'offset', 'near', 'geometry', 'projection', 'ts')):
            groups.setdefault((sp['key'], atom), set()).add(sid)
    affected = {sid for group in groups.values() if len(group) > 1 for sid in group}
    if not affected:
        return
    for turn in (0, 180):
        trial = copy.deepcopy(spec)
        for sid in affected:
            trial['species_by_id'][sid].update(independent=True, rotate=turn)
        try:
            yield specutil.resolve(trial), {}
        except (specutil.SpecError, ValueError):
            continue


def _number_owner_jobs(fig, result):
    """Make room for misplaced numbers together, including H on adjacent labels."""
    if 'number_place' not in result['failed']:
        return []
    refs = sorted(n['ref'] for n in result['tables']['numbers'] if n['margin_pt'] < 0)
    if not refs:
        return []
    boxes = {n['ref']: n['box'] for n in fig.report['numbers'] if n['ref'] in refs and n['box']}
    blocked = set()
    for p in fig.resolved['panels']:
        for b in p['bonds']:
            for ref, other in ((b['a'], b['b']), (b['b'], b['a'])):
                if ref not in boxes:
                    continue
                pieces = fig.report['pieces'].get(other) or []
                if pieces and min(pieces, key=lambda x: check_rules.box_gap(boxes[ref], x['box']))['text'] == 'H':
                    blocked.add(other)
    if not blocked and len(refs) == 1:
        return []
    variants = [fig.resolved]
    opposite = {'left': 'right', 'right': 'left', 'above': 'below', 'below': 'above'}
    # Try the opposite side once per neighbor before considering perpendicular moves.
    align = {a['ref']: a.get('align') for a in fig.saved['atoms']}
    directions = sorted(_label_directions(fig.saved, blocked, fig.resolved),
                        key=lambda item: item[1] != opposite.get(align[item[0]]))
    for ref, side in directions[:SECOND_SIZE // 2 - 1]:
        variant = copy.deepcopy(fig.resolved)
        next(a for p in variant['panels'] for a in p['atoms'] if a['ref'] == ref)['native_align'] = side
        variants.append(variant)
    return [(v, {'stretchAt': {'refs': refs, 'ratio': ratio}}) for ratio in (1.1, 1.2) for v in variants]


def _number_spacing_jobs(fig, result):
    """Combine the best predicted spacing and the label directions for the affected numbers."""
    failed = set(result['failed'])
    numbers = failed & {'number_place', 'number_clear'}
    if not numbers or not failed & {'overlap_text_text', 'overlap_text_bond'}:
        return []
    crowd = _spacing(fig).crowd
    if not crowd:
        return []
    was, choices = _spacing_options(fig, result, crowd, set())
    if not choices or choices[0][0] > was - _room_need(fig, was):
        return []
    resolved, options = _room_job(fig, fig.saved, choices[0][2], result)
    options['ownHMinPx'] = 16
    named = {ref for n in numbers for x in result['checks'][n]['findings'] for ref in x.atoms}
    variants, _ = _number_variants(fig, fig.saved, resolved, options, named)
    return ([(resolved, options)] + variants)[:SECOND_SIZE]


def _number_round(search, cur_fig, cur, cur_job):
    """A number the kept drawing cur_fig fails (number_place, number_clear): its seat searched again, with the H of its
    atom on another side, and with its atom's bonds grown (_number_variants), scored side by side; the candidate with
    the fewest findings among those better than cur (no detector gains one, a failed one loses one; then less growth) is
    kept with its side or growth.  Returns (figure, checks, job, notes)."""
    failed = [n for n in ('number_place', 'number_clear') if n in cur['failed']]
    if not failed or search.left <= 0:
        return cur_fig, cur, cur_job, []
    saved = cur_fig.saved
    atoms_named = {r for n in failed for x in cur['checks'][n]['findings'] for r in x.atoms}
    resolved = copy.deepcopy(cur_fig.resolved)
    atoms = {a['ref']: a for p in resolved['panels'] for a in p['atoms']}
    for kept in saved.get('atoms', []):
        if kept['ref'] in atoms:
            atoms[kept['ref']]['native_align'] = kept.get('align')
            if kept.get('charge_angle') is not None:
                atoms[kept['ref']]['charge_angle'] = kept['charge_angle']
    options = {'repairNumbers': True, 'ownMarginPx': 8.5, 'ownHMinPx': 16, 'fixedCurved': _fixed_curved(saved, lambda i: True),
               'fixedNumbers': {n['ref']: n for n in saved.get('numbers', []) if n['ref'] not in atoms_named}}
    more, more_sides = _number_variants(cur_fig, saved, resolved, options, atoms_named)
    jobs = [_retain_growth(j, cur_job) for j in [(resolved, options)] + more]
    sides = [None] + more_sides
    found = search.score(jobs)
    before = _counts(cur)
    def seats(k, fig, checked):
        if any(_counts(checked)[n] < before[n] for n in failed):
            return ()
    k = _choose(cur, found, jobs, target=seats, preference=lambda i: jobs[i][1].get('stretchAt', {}).get('ratio', 1))
    if k is None:
        return cur_fig, cur, cur_job, ['number seats in the first layout (%s): no candidate gave fewer findings'
                                       % ', '.join(failed)]
    side = sides[k]
    return found[k][0], found[k][1], jobs[k], ['number seats in the first layout (%s): %s; findings %d -> %d' % (
        ', '.join(failed), 'bonds of %s grown to %.1f' % side[1:] if side and side[0] == 'stretch'
        else 'H of %s drawn %s' % side if side else 'placed again', sum(before[n] for n in failed),
        sum(_counts(found[k][1])[n] for n in failed))]


def _added_warnings(before, after):
    """An optional improvement must not introduce warnings in another check."""
    return any(len(c.get('warnings', ())) > len(before['checks'].get(name, {}).get('warnings', ()))
               for name, c in after['checks'].items())


def _room_choose(fig, result, found, jobs=None, proposals=None):
    """The scored room candidate (found: [(figure, checks, error)]) with the least shortfall among those with no
    detector gaining a finding, no stereo finding, no two molecules or arrows coming closer, no route signal the kept
    drawing has not, no pair of ink coming closer below ROOM_PT, and the summed shortfall lowered as far as _room_need
    asks: its index, or None."""
    before = _spacing(fig)
    limit = before.shortfall - _room_need(fig, before.shortfall)
    def shortfall(k, cand, checked):
        after = _spacing(cand)
        if any(g < before.gaps.get(key, ROOM_PT) - 0.1 for key, g in after.gaps.items()):
            return None
        return after.shortfall if after.shortfall <= limit else None
    def growth(k):
        return (round(proposals[k][0], 2), proposals[k][1], len(proposals[k][2])) if proposals else ()
    return _choose(result, found, jobs, target=shortfall, preference=growth, room=True)


def _grown_bonds(job):
    return [(b['a'], b['b'], b['move'], b['ratio']) for b in (job[1] if job else {}).get('stretchBonds', [])]


def _room_round(search, cur_fig, cur, cur_job):
    """Marks of two atoms of one molecule (labels, charge circles, numbers, lone pairs, radical dots; bonded atoms
    included) that stand less than ROOM_PT apart in the kept drawing cur_fig, whether the checks pass or fail: the bond
    growths predicted to part them best (_room_options) scored ROOM_BATCH at a time (no bond grown by more than
    ROOM_SHARE of one batch), each round on the drawing kept so far; a batch is scored only when its best prediction
    lowers the shortfall as far as _room_need asks, and a batch that gives no more room is followed by the next
    growths.  _room_choose keeps one.  Returns (figure, checks, job, notes)."""
    notes, tried = [], set()
    grown = _grown_bonds(cur_job)
    def sign(choice):
        return tuple(sorted((tuple(sorted(c[:2])), c[3]) for c in choice))
    while search.left > 0:
        spacing = _spacing(cur_fig)
        # When all checks already pass, a shortfall below the precision
        # of a reported clearance is not a reason to redraw the figure.
        if not spacing.crowd or (cur['ok'] and round(spacing.shortfall, 2) == 0):
            break
        gap, left, right = spacing.crowd[0]
        was, options = _spacing_options(cur_fig, cur, spacing.crowd, {frozenset(g[:2]) for g in grown})
        need = _room_need(cur_fig, was)
        batch, uses = [], collections.Counter()
        for o in options:
            if o[0] > was - need or sign(grown + o[2]) in tried:
                continue
            bonds = [frozenset(c[:2]) for c in o[2]]
            if any(uses[b] >= ROOM_SHARE for b in bonds):
                continue
            uses.update(bonds)
            batch.append(o)
            if len(batch) >= min(ROOM_BATCH, search.left):
                break
        if not batch:
            if not grown:
                notes.append('room between crowded labels (%s and %s, %.1f pt): no bond growth gives room' % (
                    left, right, gap))
            break
        tried.update(sign(grown + o[2]) for o in batch)
        jobs = [_room_job(cur_fig, cur_fig.saved, grown + choice, cur) for _, _, choice in batch]
        jobs = [_retain_growth(j, cur_job) for j in jobs]
        found = search.score(jobs)
        k = _room_choose(cur_fig, cur, found, jobs, batch)
        if k is None:
            if search.left > 0:
                continue
            notes.append('room between crowded labels (%s and %s, %.1f pt): no drawing gave more room' % (
                left, right, gap))
            break
        grown += batch[k][2]
        cur_fig, cur, cur_job = found[k][0], found[k][1], jobs[k]
        notes.append('room between crowded labels: grew %s; shortfall %.1f -> %.1f pt' % (
            ', '.join('%s-%s to %.1f' % (u, v, r) for u, v, _, r in batch[k][2]), was, _spacing(cur_fig).shortfall))
    return cur_fig, cur, cur_job, notes


GROW_RATIOS = (1.25, check_rules.RULES["STRETCH_CAP"])   # a crowded bond grows to these many standard lengths
GROW_DRAWS = 8


def _growth_jobs(fig, result, grown):
    """A bond too crowded for what belongs at it: an arrow end off the middle of its bond, leaving it from the side away
    from its target bond or between its line and another, a short hook curling past its atom (arrows_ends), or a number nearer another atom than its own
    (number_place).  Open-chain bonds grow to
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
    def open_bond(a, b):
        return b in adj[a] and b not in _branch_side(adj, a, b)
    curved = {c['id']: c for c in fig.curved}
    groups = []
    for x in result['checks'].get('arrows_ends', {}).get('findings', []):
        if x.kind == 'head past atom' and open_bond(x.atoms[1], x.atoms[0]):   # a short hook curling past its atom: room along its bond
            reached, other = x.atoms[:2]
            groups += [((other, reached, reached),), ((reached, other, other),)]
            continue
        if x.kind not in ARROW_SEAT_KINDS or not open_bond(*x.atoms[:2]):
            continue
        aid, end, (a, b) = x.arrows[0], 'end' if x.kind.startswith('end') else 'start', x.atoms[:2]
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
    for choice in choices[:GROW_DRAWS]:
        yield _room_job(fig, fig.saved, grown + choice, result)


STRETCH_RATIOS = (1.05, 1.1, 1.15, 1.2)    # a local arrow's bond grows only as far as its short hook needs
HOOK_MAX_LEN = 0.85                        # bond lengths: a longer route is a wide arc, not a short hook
HOOK_AIM_DEG = 60                          # a hook's head turned further from its atom's center does not point at it


def _pinched_hooks(resolved):
    """The ids of the curved arrows from the pair of an atom drawn without a label into one of its own bonds whose other
    atom has a label.  The pair's dots stand close to the bare vertex and the label hides a third of the bond, so at the
    standard length the arrow's two ends come closer than a short hook needs (adapter.ts: 0.42 bond lengths) and the
    arrow can only loop; these start with extra space for the hook."""
    labels = {a['ref']: a.get('label') for p in resolved['panels'] for a in p['atoms']}
    ids = []
    for panel in resolved['panels']:
        for c in panel['curved']:
            a, b = c['from'], c['to']
            if a['kind'] == 'atom' and b['kind'] == 'bond' and a['refs'][0] in b['refs'] and not labels.get(a['refs'][0]) \
                    and any(labels.get(r) for r in b['refs'] if r != a['refs'][0]):
                ids.append(c['id'])
    return ids


def _merge_hooks(hooks, options):
    """Each hook keeps its own target length even when another hook grows."""
    out = dict(options or {})
    out['compactArrows'] = sorted(set(out.get('compactArrows') or ()) | set(hooks['compactArrows']))
    ratios = {}
    for spec in (out.get('stretchArrows') or {}, hooks['stretchArrows']):
        for key in spec.get('ids', ()):
            target = spec.get('ratios', {}).get(key, spec.get('ratio', 1))
            ratios[key] = max(target, ratios.get(key, 1))
    out['stretchArrows'] = {'ids': sorted(ratios), 'ratios': ratios}
    return out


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


def _hook_round(search, cur_fig, cur, cur_job, ids):
    """Choose the shortest local hook that fits, preserving the kept bond lengths."""
    resolved = cur_job[0] if cur_job else cur_fig.resolved
    options = [{'compactArrows': ids}] + [{'compactArrows': ids, 'stretchArrows': {'ids': ids, 'ratio': r}} for r in STRETCH_RATIOS]
    untouched = {c['id'] for p in resolved['panels'] if not any(a['id'] in ids for a in p['curved'])
                 for c in p['curved']}
    if untouched:
        fixed = _fixed_curved(cur_fig.saved, untouched.__contains__)
        for option in options:
            option['fixedCurved'] = fixed
    jobs = [_retain_growth((resolved, o), cur_job) for o in options]
    found = search.score(jobs)
    def hook(k, candidate, checked):
        if (sum(_counts(checked).values()) >= sum(_counts(cur).values()) and _near_count(checked) >= _near_count(cur)
                or not _hooks_fit(candidate, ids)):
            return None
        crowded = not _crowded_arrows(checked).isdisjoint(ids)
        stretch = options[k].get('stretchArrows')
        if not (crowded and stretch):
            return crowded, stretch['ratio'] if stretch else 1
    pick = _choose(cur, found, jobs, target=hook)
    if pick is None:
        return cur_fig, cur, cur_job, {}
    return found[pick][0], found[pick][1], jobs[pick], options[pick]


def _hook_note(short):
    ratio = short.get('stretchArrows', {}).get('ratio')
    return 'short hooks: %s%s' % (', '.join(short['compactArrows']), ' (bonds %.2f standard lengths)' % ratio if ratio else '')

def _verdict(result):
    return {'failed': list(result['failed']),
            'findings': {n: result['checks'][n]['findings'] for n in result['failed']},
            'signals': list(result.get('signals', []))}


def _check_atom_labels(spec, graph):
    """Catch duplicate labels and separately drawn hydrogens before layout."""
    errors, warnings = [], []
    for panel in graph['panels']:
        for atom in panel['atoms']:
            if atom.get('number') and atom['number'] == atom.get('label'):
                errors.append('%s: "numbers" repeats the atom label %r. Remove the duplicate entry and keep '
                              'only numbers needed to identify atoms in the source.' % (atom['ref'], atom['label']))
            elif atom.get('number'):
                own = NUMBERED.match(atom.get('label') or '')
                if own and own[1] == atom['el']:
                    errors.append('%s: the label %r already shows the atom number and "numbers" adds %r. Keep one: a carbon '
                                  'takes "numbers" with the digit alone; a heteroatom takes the label or "numbers".'
                                  % (atom['ref'], atom['label'], atom['number']))
    for sp in spec['species']:
        for mp, text in sp['label'].items():
            atom = sp['graph']['atoms'][sp['map_to_index'][mp]]
            if atom['dummy'] or atom['symbol'] == 'H':
                continue
            el = re.escape(atom['symbol'])
            match = re.fullmatch(rf'{el}H([0-9]*)|H([0-9]*){el}', text)
            count = atom['display_h']
            if not match or (match[1] or match[2] or '1') == str(count):
                continue
            message = ('%s:%s: label %r shows a different H count. The structure leaves %d H for this label '
                       'after separately drawn H atoms are excluded. Remove the label and use "numbers" '
                       'for an atom number.' % (sp['id'], mp, text, count))
            if count:
                warnings.append('INPUT WARNING: ' + message)
            else:
                errors.append(message)
    if errors:
        raise specutil.SpecError(errors)
    return warnings


def _preflight(spec_path):
    spec = specutil.prepare(spec_path)
    graph = specutil.input_graph(spec)
    lines = _check_atom_labels(spec, graph)
    fig = check_rules.Figure(graph, {}, {}, None)
    result = check_rules.run_checks(fig, input_only=True)
    lines.extend(_input_warnings(spec))
    for name in result['applicable']:
        for message in result['checks'][name]['warnings']:
            lines.append('INPUT WARNING: %s: %s. Check this step against the source.' % (name, message))
    lines.extend(check_rules.step_questions(fig))
    if 'stereo' in fig.features:
        lines.extend(stereo.report(spec['input_sources'], spec['source_data']))
    return spec, result, lines


def check_input(path, log=print):
    """Check the chemistry without calculating a layout, opening a browser or writing any files."""
    try:
        _, result, lines = _preflight(path)
    except specutil.SpecError as exc:
        for problem in exc.problems:
            log('input error: ' + problem)
        return 2
    for line in lines:
        log(line)
    if not result['ok']:
        for line in check_rules.summary_lines(result):
            if line.lstrip().startswith('FIX '):
                log(line)
        log(INPUT_NEXT)
        return 1
    return 0


def _run(spec_path, out_dir, png_width=None, octet_dir=None, node_modules=None, browser_cmd=None,
        draw=None, log=print, dpi=None, capture=None):
    """The whole pipeline; returns (exit status, summary dict).  draw: the backend function (default octet_draw.draw)."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    times = {}
    input_lines = []
    t0 = time.time()
    try:
        spec, preflight, input_lines = _preflight(spec_path)
        for line in input_lines:
            if line.startswith('INPUT WARNING:'):
                log(line)
        if preflight['ok']:
            resolved = specutil.resolve(spec, capture=capture)
    except specutil.SpecError as e:
        from spec_validation import inspect_spec
        try:
            data, _ = specutil._read_json(spec_path)
            _, sources = inspect_spec(data)
            input_lines += stereo.report(sources, data)
        except specutil.SpecError:
            pass
        _failed(out, 'input error', e.problems, [], times, log, input_lines)
        return 2, {'error': str(e)}
    except Exception as e:                      # layout errors (e.g. RDKit missing) are reported, not raised
        _failed(out, 'layout error', '%s: %s' % (type(e).__name__, e), [], times, log, input_lines)
        return 2, {'error': str(e)}
    times['resolve'] = time.time() - t0
    retry_counts = {'first_layout': {'draws': 0}}
    if not preflight['ok']:
        times['total'] = time.time() - t0
        lines = check_rules.summary_lines(preflight) + input_lines + ['RESULT: CHECKS FAILED', INPUT_NEXT]
        _write_state(out, checks={'result': preflight, 'times_s': times,
                                 'retry_counts': retry_counts}, summary=lines)
        for line in lines:
            log(line)
        return 1, {'ok': False, 'times_s': times, 'failed': preflight['failed']}
    notes = list(resolved.get('notes', []))
    _write_state(out, resolved=resolved)
    t1 = time.time()
    native_backend = draw is None
    _progress('initial layout')
    # an arrow from a bare vertex's pair into its bond to a label is drawn as a short hook on its bond grown to the
    # largest of STRETCH_RATIOS from the first drawing on, every later drawing keeping it so
    pinched = _pinched_hooks(resolved) if native_backend else []
    early = {'compactArrows': pinched, 'stretchArrows': {'ids': pinched, 'ratio': STRETCH_RATIOS[-1]}} if pinched else {}
    draw_args = {'png_width': png_width, 'dpi': dpi, 'octet_dir': octet_dir, 'node_modules': node_modules,
                 'browser_cmd': browser_cmd}
    plan, exports = {}, 0
    try:
        backend = draw or _backend()
        if early:
            notes.append(_hook_note(early))
        wrap = (lambda o: _merge_hooks(early, o)) if early else (lambda o: o)

        def export(resolved, dest, options=None, **kw):
            nonlocal exports
            exports += 1
            if native_backend:
                kw['options'] = wrap(options)
                entry = search.cache.get(search.key((resolved, kw['options'])))
                if entry and entry[0].prepared is not None:
                    kw['prepared'] = entry[0].prepared
            return backend(resolved, dest, **kw)

        options = {}
        if native_backend:
            (resolved, options), planned, search = _plan_layout(spec, resolved, out, draw_args, wrap, plan)
            notes.extend(planned)
            times['layout'] = time.time() - t1
            t1 = time.time()
        _progress('first drawing')
        export(resolved, out, options=options, **draw_args)
    except Exception as e:
        _failed(out, 'drawing failed', '%s: %s' % (type(e).__name__, e), notes, times, log, input_lines)
        return 2, {'error': str(e), 'times_s': times}
    times['draw'] = time.time() - t1
    t2 = time.time()
    try:
        fig = check_rules.load_figure(out)
        fig.name = str(out.parent)
        result = check_rules.run_checks(fig)
        initial = _verdict(result)
        # A discrepancy found by full export checks is a real retry. Keep
        # its counters independent from all pre-render measurements.
        if native_backend and not result['ok']:
            search.reset_counts(retry_counts['first_layout'], (resolved, options))
            search, notes_after = optimize_layout(spec, search, fig, result, (resolved, options))
            fig, result, laid = _export_choice(search, fig, result, export, notes_after)
            notes.extend(laid)
        selected = retry_counts['first_layout'].pop('selected', None) or _verdict(result)
    except check_rules.InputError as e:
        _failed(out, 'checks could not run', str(e), notes, times, log, input_lines)
        return 2, {'error': str(e), 'times_s': times}
    times['check'] = time.time() - t2
    times['total'] = time.time() - t0
    backend_times = fig.report.get('timings_s') or {}
    ok = result['ok']
    lines = check_rules.summary_lines(result, layout_actions=bool(os.environ.get(VERSION_ENV)))
    lines.extend(input_lines)
    lines.append('stages (s): ' + ', '.join('%s %.1f' % (k, v) for k, v in times.items()))
    if backend_times:
        lines.append('backend (s): ' + ', '.join('%s %.1f' % (k, float(v)) for k, v in backend_times.items()
                                                 if isinstance(v, (int, float)) and not isinstance(v, bool)))
    raw = fig.state['report']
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
        lines.append(layout_next(result))
    audit = check_rules.audit_lines(fig.features)
    _write_state(out, state=fig.state, checks={'result': result, 'times_s': times,
                             'backend_times_s': backend_times, 'files': files, 'retry_counts': retry_counts,
                             'layout_plan': plan, 'exports': exports,
                             'initial_drawing': initial, 'first_drawing': selected},
                 summary=lines + audit)
    if capture is not None:
        capture.update(figure=fig, result=result)
    for line in lines + audit:                       # the audit items are the agent's next step
        if not line.startswith('WARNING:'):          # layout warnings stay in the saved summary
            log(line)
    return (0 if ok else 1), {'ok': ok, 'times_s': times, 'failed': result['failed']}


def check_environment(browser_cmd=None, octet_dir=None, node_modules=None, log=print):
    problems = []
    log('Python: ' + platform.python_version())
    if sys.version_info < (3, 9):
        problems.append('Python: install Python 3.9 or newer and run this script with it')
    try:
        import rdkit
        importlib.import_module('rdkit.Chem.rdCIPLabeler')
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
    a passing version with the fewest WARNING lines, else the one with the fewest FIX lines (--versions: only when the
    user asks for a layout revision or several versions)."""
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
    ap.add_argument('--check-input', action='store_true', help='check one input before layout, without writing files')
    ap.add_argument('--check-env', action='store_true', help='probe Python, RDKit, browser and font widths; no input file needed')
    ap.add_argument('--dpi', type=float, help='figure.png resolution at the true size (default: the input\'s drawing.dpi, else 600)')
    ap.add_argument('--png-width', type=int, help='figure.png width in px instead of --dpi')
    ap.add_argument('--octet', help='build the drawing page from this Octet Draw checkout (needs Node.js and esbuild; '
                                    'default: the prebuilt page in octet/dist)')
    ap.add_argument('--node-modules', help='node_modules holding esbuild, with --octet')
    ap.add_argument('--browser-cmd', help='command that runs the browser part elsewhere, e.g. "ssh HOST /path/to/python"')
    ap.add_argument('--quiet', action='store_true', help='print the result, input warnings, stereo notes and audit')
    ap.add_argument('--versions', action='store_true', help='draw several versions of the input at once (only when the user asks for a layout revision or several versions)')
    args = ap.parse_args(argv)

    def interrupted(signum, frame):
        print('progress: stopped by a signal; DIR/.state.json has no final summary, so its figure files are not checked', file=sys.stderr, flush=True)
        sys.exit(143)                              # unwinds the scratch folders and the browser job
    signal.signal(signal.SIGTERM, interrupted)
    if args.check_input:
        if len(args.spec) != 1 or args.check_env or args.versions or args.out:
            ap.error('--check-input requires just one input and no output directory')
        return check_input(args.spec[0])
    if args.check_env:
        return check_environment(args.browser_cmd, args.octet, args.node_modules)
    if not args.spec:
        ap.error('INPUT.json is required unless --check-env is used')
    if args.out is None:
        ap.error('--out DIR is required for a full run')

    def log(line):
        if (line.lstrip().startswith(('RESULT', 'FIX ', 'STEREO', 'AUDIT', '- [ ]', 'NEXT:', 'WARNING:',
                                     'INPUT WARNING:', 'input error', 'layout error',
                                     'drawing failed', 'checks could not'))
                and (not args.quiet or not line.lstrip().startswith('FIX '))):
            print(line, flush=True)
    if len(args.spec) > 1 and not args.versions:
        print('STOP: draw one input file; the script fixes the layout itself. Several versions are drawn with --versions '
              'only when the user asks for a layout revision or several versions.', flush=True)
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
