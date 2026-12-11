#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Regression test: draw every reaction template and every input in tests/specs/, and fail unless each drawing passes
all checks.

    python tests/run_regression.py [-j JOBS] [--out DIR] [--layout] [--baseline DIR] [NAME ...]

NAME limits the run to inputs whose file name (without .json) contains it.  Each drawing goes to DIR/NAME with its log
in DIR/NAME.log.  Each line also gives whether the first drawing passed before any automatic fix ("first ok" or the
checks it failed), the candidates the automatic fixes drew, and the layout signals left in the final drawing (warnings
the layout should remove: an arrow too close to other ink, an arrow with no clean route, a chain angle far off 120).
--layout adds the inputs in tests/layout/ (agent-written inputs whose layout went wrong; not all pass yet).
--baseline DIR compares with an earlier run's output: the run also fails when the figures drawn in both have more
signals in all, fewer pass at the first drawing, or take more than TIME_SLACK times the time in all.
Exit status 0 when every drawing passes and the comparison holds, 1 otherwise.
"""
import argparse
import concurrent.futures
import json
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DRAW = ROOT / 'skills' / 'reaction-draw' / 'scripts' / 'draw_figure.py'
INPUTS = sorted((ROOT / 'skills' / 'reaction-draw' / 'templates').glob('*.json')) + sorted((ROOT / 'tests' / 'specs').glob('*.json'))
LAYOUT = sorted((ROOT / 'tests' / 'layout').glob('*.json'))
TIME_SLACK = 1.1        # a run may take 10% more time in all than its baseline
PREFIX = {'specs': '', 'layout': 'layout_'}


def run(spec, out):
    name = PREFIX.get(spec.parent.name, 'template_') + spec.stem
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
    return name, ok, time.time() - start, why, measure(out / name)


def measure(dest):
    """What DIR/.state.json says of one drawing: the first drawing's failed checks (None when unknown), the candidates
    drawn by the automatic fixes, the layout signals left in the final drawing (None when unknown) and the seconds the
    drawing took."""
    try:
        checks = json.loads((dest / '.state.json').read_text(encoding='utf-8'))['checks']
    except (OSError, ValueError, KeyError):
        return {'first': None, 'draws': 0, 'signals': None, 'seconds': None}
    signals = checks.get('result', {}).get('signals')
    return {'first': checks.get('first_drawing', {}).get('failed'),
            'draws': sum(c.get('draws', 0) for c in checks.get('retry_counts', {}).values()),
            'signals': None if signals is None else [s[0] + ' ' + s[1] for s in signals],
            'seconds': checks.get('times_s', {}).get('total')}


def compare(rows, base_dir):
    """Lines on the figures drawn both here and in base_dir, and whether the run holds against it."""
    now, was = {}, {}
    for name, m in rows.items():
        b = measure(base_dir / name)
        if b['seconds'] is not None and m['seconds'] is not None:
            now[name], was[name] = m, b
    lines, holds = [], True
    for name in sorted(now):
        m, b = now[name], was[name]
        diff = []
        if (m['first'] == []) != (b['first'] == []):
            diff.append('first %s -> %s' % ('ok' if b['first'] == [] else 'failed', 'ok' if m['first'] == [] else 'failed'))
        if b['signals'] is not None and m['signals'] is not None and sorted(m['signals']) != sorted(b['signals']):
            diff.append('signals %s -> %s' % (', '.join(b['signals']) or 'none', ', '.join(m['signals']) or 'none'))
        if diff:
            lines.append('  %-28s %s' % (name, '; '.join(diff)))
    first = [sum(r['first'] == [] for r in d.values()) for d in (was, now)]
    t = [sum(r['seconds'] for r in d.values()) for d in (was, now)]
    lines.append('against %s (%d figures in both): first-drawing passes %d -> %d; time %.0f -> %.0f s' % (
        base_dir, len(now), first[0], first[1], t[0], t[1]))
    if first[1] < first[0]:
        holds = False
        lines.append('fewer figures pass at the first drawing')
    if t[1] > TIME_SLACK * t[0]:
        holds = False
        lines.append('time is more than %d%% over the baseline' % round(100 * (TIME_SLACK - 1)))
    known = [n for n in now if was[n]['signals'] is not None and now[n]['signals'] is not None]
    if known:
        sig = [sum(len(d[n]['signals']) for n in known) for d in (was, now)]
        lines.append('signals left %d -> %d (%d figures measured in both)' % (sig[0], sig[1], len(known)))
        if sig[1] > sig[0]:
            holds = False
            lines.append('more signals are left than in the baseline')
    return lines, holds


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('-j', '--jobs', type=int, default=os.cpu_count() or 2)
    ap.add_argument('--out', default='regression-out')
    ap.add_argument('--layout', action='store_true', help='also draw the inputs in tests/layout/')
    ap.add_argument('--baseline', help="an earlier run's --out directory to compare with")
    ap.add_argument('names', nargs='*')
    args = ap.parse_args()
    out = Path(args.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    specs = [s for s in INPUTS + (LAYOUT if args.layout else []) if not args.names or any(n in s.stem for n in args.names)]
    failed, first_ok, draws, signals, rows = [], 0, 0, 0, {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for name, ok, seconds, why, m in pool.map(lambda s: run(s, out), specs):
            first = m['first']
            first_text = 'first ?' if first is None else 'first ok' if not first else 'first ' + ','.join(first)
            left = '' if not m['signals'] else ' signals ' + ', '.join(m['signals'])
            print('%-4s %-28s %6.1f s  %-3d %s%s %s' % ('ok' if ok else 'FAIL', name, seconds, m['draws'], first_text, left, why),
                  flush=True)
            if not ok:
                failed.append(name)
            first_ok += first == []
            draws += m['draws']
            signals += len(m['signals'] or [])
            rows[name] = m
    print('%d of %d drawings pass; %d pass at the first drawing; %d candidates drawn by the automatic fixes; '
          '%d layout signals left' % (len(specs) - len(failed), len(specs), first_ok, draws, signals))
    if failed:
        print('failed: ' + ', '.join(failed) + ' (logs in %s)' % out)
    holds = True
    if args.baseline:
        lines, holds = compare(rows, Path(args.baseline).resolve())
        print('\n'.join(lines))
    return 1 if failed or not holds else 0


if __name__ == '__main__':
    sys.exit(main())
