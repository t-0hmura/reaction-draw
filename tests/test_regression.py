"""Test how tests/run_regression.py reads and compares drawings, on .state.json files written to a temporary directory
(no drawing): the initial, selected and final verdicts and the candidate counts it reads, and a comparison that fails
on a drawing measured in one run only, on a check failed or a signal left anew by one drawing whatever the others gain,
and on time more than TIME_SLACK over the baseline, and holds where the baseline recorded nothing.

Usage: python tests/test_regression.py
"""
import contextlib
import io
import json
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_regression as rr  # noqa: E402


def state(root, name, final=(), selected=(), initial=(), signals=(), draws=0, seconds=10.0, legacy=False):
    """Write root/name/.state.json and root/name.log as draw_figure.py does; legacy: without the initial drawing."""
    checks = {'result': {'failed': list(final), 'signals': [[k, i, 1.0] for k, i in (s.split() for s in signals)]},
              'first_drawing': {'failed': list(selected), 'findings': {}, 'signals': []},
              'initial_drawing': {'failed': list(initial), 'findings': {}, 'signals': []},
              'retry_counts': {'first_layout': {'draws': draws, 'generated': draws + 2,
                                                'accepted': ['settled layout 2']}, 'retry_grow': {'draws': 1}},
              'times_s': {'total': seconds}}
    if legacy:
        del checks['initial_drawing']
        del checks['retry_counts']['first_layout']['generated'], checks['retry_counts']['first_layout']['accepted']
    (root / name).mkdir(parents=True, exist_ok=True)
    (root / name / '.state.json').write_text(json.dumps({'checks': checks}), encoding='utf-8')
    (root / (name + '.log')).write_text('RESULT: all checks pass\n', encoding='utf-8')


def run(base, rows, in_scope=lambda name: True):
    lines, holds = rr.compare(rows, base, in_scope)
    return holds, '\n'.join(' '.join(l.split()) for l in lines)


def check_measure(tmp):
    state(tmp, 'a', selected=['number_place'], initial=['species_gap'], signals=['route A3'], draws=4, seconds=3.0)
    m = rr.measure(tmp / 'a')
    assert (m['initial'], m['selected'], m['final']) == (['species_gap'], ['number_place'], []), m
    assert (m['signals'], m['draws'], m['made'], m['kept'], m['seconds']) == (
        ['route A3'], 5, 7, ['settled layout 2'], 3.0), m
    assert 'initial species_gap  selected number_place' in rr.line('a', True, 3.0, '', m)
    state(tmp, 'old', draws=4, legacy=True)
    m = rr.measure(tmp / 'old')
    assert (m['initial'], m['selected'], m['draws'], m['made'], m['kept']) == (None, [], 5, 5, []), m
    assert 'initial ?' in rr.line('old', True, 1.0, '', m) and 'made' not in rr.line('old', True, 1.0, '', m)
    assert rr.measure(tmp / 'none')['seconds'] is None
    for spec in rr.INPUTS + rr.LAYOUT:
        assert rr.split(rr.PREFIX[spec.parent.name] + spec.stem) == (spec.parent.name, spec.stem), spec


def check_compare(tmp):
    base = tmp / 'base'
    for name in ('a', 'b', 'layout_c'):
        state(base, name, signals=['arrows_clear A1', 'chain_angle P.m:2'], draws=4)
    rows = {n: rr.measure(base / n) for n in ('a', 'b', 'layout_c')}
    holds, text = run(base, rows)
    assert holds and 'passes at the initial drawing 3 -> 3 (0 not recorded' in text, text

    # one new signal in a is not offset by two signals gone from b
    holds, text = run(base, dict(rows, a=dict(rows['a'], signals=rows['a']['signals'] + ['route A2']),
                                 b=dict(rows['b'], signals=[])))
    assert not holds and 'worse a new signals route A2' in text and 'worse b' not in text, text
    assert 'signals left 6 -> 5' in text, text
    # a check failed anew at any stage, though another drawing passes one it failed
    for key in ('initial', 'selected', 'final'):
        holds, text = run(base, dict(rows, a=dict(rows['a'], **{key: ['number_place']})))
        assert not holds and 'newly fails number_place' in text, (key, text)
    holds, text = run(base, dict(rows, a=dict(rows['a'], initial=None)))
    assert not holds and 'initial drawing not recorded' in text, text
    holds, text = run(base, dict(rows, a=dict(rows['a'], signals=None)))
    assert not holds and 'signals not recorded' in text, text
    # more candidates are shown, not failed
    holds, text = run(base, dict(rows, a=dict(rows['a'], draws=9)))
    assert holds and 'changed a candidates 5 -> 9' in text, text
    # a drawing measured in one run only
    holds, text = run(base, {n: rows[n] for n in ('a', 'b')})
    assert not holds and 'layout_c' in text and 'not drawn in this run' in text, text
    holds, text = run(base, {n: rows[n] for n in ('a', 'b')}, lambda name: not name.startswith('layout_'))
    assert holds, text
    holds, text = run(base, dict(rows, d=rows['a']))
    assert not holds and 'not measured in the baseline' in text, text
    holds, text = run(base, dict(rows, a=dict(rows['a'], seconds=None)))
    assert not holds and 'not measured in this run' in text, text
    holds, text = run(tmp / 'nowhere', rows)
    assert not holds and '3 drawings are not measured in both' in text, text
    # the time in all may be TIME_SLACK times the baseline's
    slow = lambda s: dict(rows, a=dict(rows['a'], seconds=s))
    assert run(base, slow(13.0))[0] and not run(base, slow(13.0 + 0.1))[0]


def check_legacy(tmp):
    base = tmp / 'legacy'
    for name in ('a', 'b'):
        state(base, name, draws=4, legacy=True)
    state(tmp / 'now', 'a', initial=['species_gap'], draws=4)
    state(tmp / 'now', 'b', draws=4)
    rows = {n: rr.measure(tmp / 'now' / n) for n in ('a', 'b')}
    holds, text = run(base, rows)
    assert holds and 'passes at the initial drawing 0 -> 1 (2 not recorded in the baseline)' in text, text


def check_names(tmp):
    """main's scope: a NAME no input matches fails at once; a drawing of the baseline counts only within --layout and
    the NAMEs, and one whose input is gone fails the comparison."""
    base = tmp / 'base'
    for name in ('template_t', 'st', 'layout_c'):
        state(base, name)
    specs = [Path('x', d, n + '.json') for d, n in (('templates', 't'), ('specs', 'st'), ('layout', 'c'))]
    def drawn(spec, out):
        name = rr.PREFIX[spec.parent.name] + spec.stem
        return name, True, 1.0, '', dict(rr.measure(base / name), exports=1, evaluations=1, draws=0, made=0)
    saved = sys.argv, rr.run, rr.INPUTS, rr.LAYOUT, rr.SUITES

    def main(inputs, *args):
        sys.argv, rr.run, rr.INPUTS, rr.LAYOUT = ['run_regression.py', '--out', str(tmp / 'out')] + list(args), drawn, \
            inputs, specs[2:]
        rr.SUITES = dict(templates=['t'], specs=['st'], layout=['c'])
        try:
            with contextlib.redirect_stdout(io.StringIO()) as said:
                return rr.main(), said.getvalue()
        finally:
            sys.argv, rr.run, rr.INPUTS, rr.LAYOUT, rr.SUITES = saved
    assert main(specs[:2], 'no-such-input') == (1, 'no input matches: no-such-input\n')
    assert not (tmp / 'out').exists()
    for args in (('--baseline', str(base)), ('--baseline', str(base), '--layout'), ('--baseline', str(base), 't')):
        rc, said = main(specs[:2], *args)
        assert rc == 0, (args, said)
    rc, said = main(specs[1:2], '--baseline', str(base))
    assert rc == 1 and 'missing' in said and 'template_t' in said, said
    assert main(specs[1:2])[0] == 1
    assert main(specs[:2] + specs[:1])[0] == 1
    assert main(specs[1:2], 'st')[0] == 0
    rc, said = main(specs[:2], '--baseline', str(base), '--layout', 'c')
    assert rc == 0 and '(1 drawings in both)' in said, said


def check_first_pass(tmp):
    good = dict(initial=[], selected=[], final=[], exports=1, draws=0, made=0, evaluations=3, retries_recorded=True)
    rows = {str(n): good for n in range(100)}
    with contextlib.redirect_stdout(io.StringIO()):
        assert rr.first_pass(rows)
        for bad in [dict(initial=['number_place']), dict(selected=['number_place']), dict(final=['cdxml']),
                    dict(draws=1), dict(made=1), dict(initial=None), dict(final=None), dict(exports=2),
                    dict(exports=None), dict(evaluations=0), dict(errors=['measurement failed'])]:
            rows['0'] = dict(good, **bad)
            assert not rr.first_pass(rows), bad
        assert not rr.first_pass({})
        # Missing counts must not turn into a measured zero in the reader.
        state(tmp, 'sample')
        path = tmp / 'sample' / '.state.json'
        data = json.loads(path.read_bytes())
        checks = data['checks']
        checks.update(exports=1, layout_plan={'evaluations': 1})
        for counts, valid in [(None, False), ({}, False), ({'first_layout': {}}, False),
                              ({'first_layout': {'draws': False}}, False), ({'other': {'draws': 0}}, False),
                              ({'first_layout': {'draws': 0}}, True)]:
            if counts is None:
                del checks['retry_counts']
            else:
                checks['retry_counts'] = counts
            path.write_text(json.dumps(data), encoding='utf-8')
            assert rr.first_pass({'sample': rr.measure(path.parent)}) == valid, counts


def check_inputs(tmp):
    seen = {}
    for path in rr.INPUTS + rr.LAYOUT + rr.EXAMPLES:
        key = rr.input_key(json.loads(path.read_bytes()))
        assert key not in seen, (path, seen.get(key))
        seen[key] = path
    sample = {'format': 2, 'panels': [{'id': 'a'}]}
    assert rr.input_key(sample) == rr.input_key(dict(reversed(list(sample.items())), name='copy', source='new'))
    assert rr.input_key(sample) != rr.input_key(dict(sample, panels=[]))


def main():
    with tempfile.TemporaryDirectory() as tmp:
        for check in (check_measure, check_compare, check_legacy, check_names, check_first_pass, check_inputs):
            check(Path(tmp) / check.__name__)
    print('regression comparison: 6 groups')


if __name__ == '__main__':
    main()
