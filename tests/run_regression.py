#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Each input must pass all checks on its first and only export, without a post-render search.

    python tests/run_regression.py [-j JOBS] [--out DIR] [--layout | --examples] [--baseline DIR] [NAME ...]

NAME selects inputs whose file names contain the substring. A name matching no input fails the run.
Each figure goes to DIR/NAME with its log in DIR/NAME.log. The run reports pre-export geometry evaluations
separately from retries. A missing measurement fails the first-pass check.
--examples selects the fixed representation examples.
--layout adds the inputs in tests/layout/ (agent-written inputs whose layout went wrong).
--baseline DIR compares each drawing with an earlier run's.  The run also fails when a drawing of the run or one of
DIR's within its inputs and NAMEs is not measured in both, when a drawing fails at a stage (initial, selected, final)
a check it passed there in DIR or leaves a signal DIR's did not, whatever the other drawings gain, or when the time in
all is more than TIME_SLACK times DIR's.  A stage or the signals DIR did not record are not compared, and those it did
must be recorded by the run; more candidates are shown but do not fail the run.
Exit status 0 when every drawing passes and the comparison holds, 1 otherwise.
"""
import argparse
import collections
import concurrent.futures
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DRAW = ROOT / 'skills' / 'reaction-draw' / 'scripts' / 'draw_figure.py'
INPUTS = sorted((ROOT / 'skills' / 'reaction-draw' / 'templates').glob('*.json')) + sorted((ROOT / 'tests' / 'specs').glob('*.json'))
EXAMPLES = sorted((ROOT / 'skills' / 'reaction-draw' / 'references' / 'examples').glob('*.json'))
LAYOUT = sorted((ROOT / 'tests' / 'layout').glob('*.json'))
TIME_SLACK = 1.1        # a run may take 10% more time in all than its baseline
PREFIX = {'templates': 'template_', 'layout': 'layout_', 'examples': 'example_', 'specs': ''}
STAGES = (('initial', 'initial drawing'), ('selected', 'selected layout'), ('final', 'final drawing'))


# The release suites have a fixed membership, independent of the files present on disk.
SUITES = {
    'templates': '''
        acyl_substitution beza beza_color_element beza_color_origin cofactor_fragments hbond_active_site
        metal_substitution plp_aldimines proton_transfer radical_homolysis ts_diels_alder
    '''.split(),
    'specs': '''
        aldol_1 aldol_2 aldol_3 beza_1 beza_2 chymo_1 chymo_2 cm_1 cm_2 cmts_1 fourot_1 fourot_2 hhec_1
        hhec_2 metal_1 metal_2 orf30_1 orf30_2 polymer_sru_1 polymer_sru_10 polymer_sru_11 polymer_sru_2
        polymer_sru_3 polymer_sru_4 polymer_sru_5 polymer_sru_6 polymer_sru_7 polymer_sru_8
        polymer_sru_9 radical_1 radical_2 radical_plus_1 radical_plus_2 set79_1 set79_2 set79_3
    '''.split(),
    'layout': '''
        boat_substituents chair_stereo chair_substituents metal_geometries wheland_forms wheland_hybrid
        aldol_1 beza_1 chymo_1 chymo_2 chymo_3 chymo_4 cm_1 cm_2 cmts_1 cmts_2 metal_1 metal_2 orf30_1 orf30_2 radical_1
        styrene_1 styrene_2 styrene_3 styrene_4
    '''.split(),
    'examples': '''
        anti_elimination benzyne bridged_ring bridging_hydroxide bridging_phosphate chair chair_ts
        cobalamin_cluster cyclen cyclic_nitrilium enolate ethylene_complex flavin haworth heme_epoxide
        iron_oxo metallacyclobutane molybdenum_dithiolene nickel_pincer octahedral oxaphosphetane
        partial_charges peptide_labels phosphorane platinum_radical prenyl_diphosphate prenylated_flavin
        ring_opening ring_substituents thdp_ylide tin_radical triplet
    '''.split(),
}

def suite_names(examples, layout, picked):
    groups = ['examples'] if examples else ['templates', 'specs'] + (['layout'] if layout else [])
    return [PREFIX[k] + stem for k in groups for stem in SUITES[k] if picked(stem)]


def run(spec, out):
    name = PREFIX[spec.parent.name] + spec.stem
    log = out / (name + '.log')
    start = time.time()
    with open(log, 'w') as fh:
        rc = subprocess.call([sys.executable, str(DRAW), str(spec), '--out', str(out / name)], stdout=fh, stderr=subprocess.STDOUT)
    text = log.read_text(errors='replace')
    result = next((l for l in text.splitlines() if l.startswith('RESULT:')), 'RESULT: (none)')
    ok = rc == 0 and result == 'RESULT: all checks pass'
    why = '' if ok else result
    if ok and {p.name for p in (out / name).iterdir()} != {
            'figure.cdxml', 'figure.svg', 'figure.png', 'figure_small.png', '.state.json', '.draw.lock'}:
        ok, why = False, 'unexpected output files'
    # A failed invocation may have preserved a previous drawing and its state.
    current = rc in (0, 1) and result in ('RESULT: all checks pass', 'RESULT: CHECKS FAILED') and not any(
        line.startswith('No new drawing.') for line in text.splitlines())
    return name, ok, time.time() - start, why, measure(out / name if current else None)


def measure(dest):
    """What DIR/.state.json says of one drawing (None where it says nothing): the checks failed by the initial drawing
    (checks.initial_drawing), the selected layout (checks.first_drawing) and the final drawing (checks.result), the
    layout signals left in the final drawing, the candidates drawn and made (repeats included) by all stages, the first
    layout's reasons for keeping a candidate and the seconds the drawing took."""
    try:
        if dest is None:
            raise ValueError('no current drawing')
        checks = json.loads((dest / '.state.json').read_text(encoding='utf-8'))['checks']
    except (OSError, ValueError, KeyError, TypeError):
        return {'initial': None, 'selected': None, 'final': None, 'signals': None, 'draws': 0, 'made': 0, 'kept': [],
                'seconds': None}
    # Historical totals are still useful for comparison, but only a recorded
    # first-layout count can establish that a new run made no retries.
    counts = checks.get('retry_counts')
    if not isinstance(counts, dict) or not all(
            isinstance(c, dict) and type(c.get('draws')) is int and c['draws'] >= 0
            and type(c.get('generated', 0)) is int and c.get('generated', 0) >= 0 for c in counts.values()):
        counts = {}
    signals = checks.get('result', {}).get('signals')
    plan = checks.get('layout_plan', {})
    return {'retries_recorded': 'first_layout' in counts, 'exports': checks.get('exports'),
            'evaluations': plan.get('evaluations'), 'errors': plan.get('errors', []),
            'initial': checks.get('initial_drawing', {}).get('failed'),
            'selected': checks.get('first_drawing', {}).get('failed'),
            'final': checks.get('result', {}).get('failed'),
            'signals': None if signals is None else [s[0] + ' ' + s[1] for s in signals],
            'draws': sum(c.get('draws', 0) for c in counts.values()),
            'made': sum(c.get('generated', c.get('draws', 0)) for c in counts.values()),
            'kept': [str(r) for r in counts.get('first_layout', {}).get('accepted') or []],
            'seconds': checks.get('times_s', {}).get('total')}


def verdict(failed):
    return '?' if failed is None else 'ok' if not failed else ','.join(failed)


def line(name, ok, seconds, why, m):
    """One drawing's line of the run."""
    parts = ['%-4s %-28s %6.1f s' % ('ok' if ok else 'FAIL', name, seconds),
             '%3d drawn%s' % (m['draws'], ' (%d made)' % m['made'] if m['made'] != m['draws'] else ''),
             'initial ' + verdict(m['initial']), 'selected ' + verdict(m['selected'])]
    if m.get('exports') is not None:
        parts.append('%s layouts, %s exports' % (m['evaluations'], m['exports']))
    if m['signals']:
        parts.append('signals ' + ', '.join(m['signals']))
    if m['kept']:
        parts.append('kept ' + '; '.join(m['kept']))
    if why:
        parts.append(why)
    return '  '.join(parts)


def split(name):
    """(input set, file stem) of a drawing's name."""
    for kind in ('templates', 'layout', 'examples'):
        if name.startswith(PREFIX[kind]):
            return kind, name[len(PREFIX[kind]):]
    return 'specs', name


def drawn(base_dir):
    """The drawings an earlier run's --out directory holds (a log or a drawing directory)."""
    if not base_dir.is_dir():
        return set()
    return ({p.stem for p in base_dir.glob('*.log')}
            | {p.name for p in base_dir.iterdir() if (p / '.state.json').is_file()})


def changes(m, b):
    """(regressions, other changes) of one drawing's measure m against its baseline's b."""
    worse, other = [], []
    for key, stage in STAGES:
        if b[key] is None:
            continue
        if m[key] is None:
            worse.append('%s not recorded' % stage)
            continue
        new, gone = sorted(set(m[key]) - set(b[key])), sorted(set(b[key]) - set(m[key]))
        if new:
            worse.append('%s newly fails %s' % (stage, ','.join(new)))
        if gone:
            other.append('%s no longer fails %s' % (stage, ','.join(gone)))
    if b['signals'] is not None:
        if m['signals'] is None:
            worse.append('signals not recorded')
        else:
            now, was = collections.Counter(m['signals']), collections.Counter(b['signals'])
            if now - was:
                worse.append('new signals ' + ', '.join(sorted((now - was).elements())))
            if was - now:
                other.append('signals gone ' + ', '.join(sorted((was - now).elements())))
    if m['draws'] > b['draws']:
        other.append('candidates %d -> %d' % (b['draws'], m['draws']))
    return worse, other


def compare(rows, base_dir, in_scope=lambda name: True):
    """Lines comparing each drawing of rows (name -> measure) with base_dir's, and whether the run holds against it.
    in_scope(name): whether a drawing of base_dir was asked of this run too."""
    names = sorted(set(rows) | {n for n in drawn(base_dir) if in_scope(n)})
    lines, missing, worse, now, was = [], [], [], {}, {}
    for name in names:
        m, b = rows.get(name), measure(base_dir / name)
        gap = ('not drawn in this run' if m is None else 'not measured in the baseline' if b['seconds'] is None
               else 'not measured in this run' if m['seconds'] is None else None)
        if gap:
            missing.append(name)
            lines.append('  missing %-28s %s' % (name, gap))
            continue
        now[name], was[name] = m, b
        bad, other = changes(m, b)
        if bad:
            worse.append(name)
        if bad or other:
            lines.append('  %-7s %-28s %s' % ('worse' if bad else 'changed', name, '; '.join(bad + other)))
    total = lambda d, f: sum(f(r) for r in d.values())
    passes = lambda key: tuple(total(d, lambda r: r[key] == []) for d in (was, now))
    known = [n for n in now if was[n]['signals'] is not None and now[n]['signals'] is not None]
    sig = [sum(len(d[n]['signals']) for n in known) for d in (was, now)]
    t = [total(d, lambda r: r['seconds']) for d in (was, now)]
    lines.append('against %s (%d drawings in both): passes at the initial drawing %d -> %d (%d not recorded in the '
                 'baseline), selected layout %d -> %d, final drawing %d -> %d; signals left %d -> %d; candidates '
                 '%d -> %d; time %.0f -> %.0f s' % (
                     (base_dir, len(now)) + passes('initial') + (total(was, lambda r: r['initial'] is None),)
                     + passes('selected') + passes('final') + tuple(sig)
                     + tuple(total(d, lambda r: r['draws']) for d in (was, now)) + tuple(t)))
    if missing:
        lines.append('%d drawings are not measured in both: %s' % (len(missing), ', '.join(missing)))
    if worse:
        lines.append('%d drawings are worse than in the baseline: %s' % (len(worse), ', '.join(worse)))
    slow = t[1] > TIME_SLACK * t[0]
    if slow:
        lines.append('time is more than %d%% over the baseline' % round(100 * (TIME_SLACK - 1)))
    return lines, not (missing or worse or slow)


def first_pass(rows):
    """Every input must pass on its only export, without a post-render search."""
    failed = [name for name, m in rows.items()
              if m['initial'] != [] or m['selected'] != [] or m['final'] != []
              or m.get('exports') != 1 or not m.get('retries_recorded') or m['draws'] or m['made'] or m.get('errors')
              or not m.get('evaluations')]
    print('First pass: %d/%d on one export, %d layout evaluations before export' % (
        len(rows) - len(failed), len(rows), sum(m.get('evaluations') or 0 for m in rows.values())))
    if failed:
        print('First-pass failures: ' + ', '.join(failed))
    return bool(rows and not failed)


def input_key(spec):
    """Ignore presentation metadata and JSON formatting, retaining all drawing instructions."""
    data = {k: v for k, v in spec.items() if k not in ('name', 'source')}
    return hashlib.sha256(json.dumps(data, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('-j', '--jobs', type=int, default=os.cpu_count() or 2)
    ap.add_argument('--out', default='regression-out')
    ap.add_argument('--layout', action='store_true', help='also draw the inputs in tests/layout/')
    ap.add_argument('--examples', action='store_true', help='test the fixed representation examples only')
    ap.add_argument('--baseline', help="an earlier run's --out directory to compare with")
    ap.add_argument('names', nargs='*')
    args = ap.parse_args()
    picked = lambda stem: not args.names or any(n in stem for n in args.names)
    if args.examples and (args.layout or args.baseline):
        ap.error('--examples is a separate suite')
    inputs = EXAMPLES if args.examples else INPUTS + (LAYOUT if args.layout else [])
    unmatched = [n for n in args.names if not any(n in s.stem for s in inputs)]
    if unmatched:
        print('no input matches: ' + ', '.join(unmatched))
        return 1
    specs = [s for s in inputs if picked(s.stem)]
    expected = suite_names(args.examples, args.layout, picked)
    actual = [PREFIX[s.parent.name] + s.stem for s in specs]
    if len(set(expected)) != len(expected) or sorted(actual) != sorted(expected):
        print('Input mismatch: missing %s, unexpected %s, duplicates %s' % (
            sorted(set(expected) - set(actual)), sorted(set(actual) - set(expected)),
            sorted(n for n, count in collections.Counter(actual).items() if count > 1)))
        return 1
    out = Path(args.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    failed, rows = [], {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for name, ok, seconds, why, m in pool.map(lambda s: run(s, out), specs):
            print(line(name, ok, seconds, why, m), flush=True)
            if not ok:
                failed.append(name)
            rows[name] = m
    ms = rows.values()
    print('%d of %d drawings pass; %d pass at the initial drawing (%d not recorded), %d at the selected layout; '
          '%d post-render candidates scored (%d proposed); %d layout signals left' % (
              len(specs) - len(failed), len(specs), sum(m['initial'] == [] for m in ms),
              sum(m['initial'] is None for m in ms), sum(m['selected'] == [] for m in ms),
              sum(m['draws'] for m in ms), sum(m['made'] for m in ms), sum(len(m['signals'] or []) for m in ms)))
    if failed:
        print('failed: ' + ', '.join(failed) + ' (logs in %s)' % out)
    holds = first_pass(rows) and set(rows) == set(expected)
    if args.baseline:
        in_scope = lambda name: (split(name)[0] != 'layout' or args.layout) and picked(split(name)[1])
        lines, compared = compare(rows, Path(args.baseline).resolve(), in_scope)
        holds = holds and compared
        print('\n'.join(lines))
    return 1 if failed or not holds else 0


if __name__ == '__main__':
    sys.exit(main())
