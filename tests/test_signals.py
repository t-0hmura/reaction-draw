"""Test which route signals check_rules.layout_signals reads from a drawing: the backend's "no route keeps every rule"
for an arrow is not a signal when crossing its own atom's bond (a warning) is all the arrow has, and is one when the
arrow also touches another bond (a failed overlap_arrow_bond).

Usage: python tests/test_signals.py
"""
import sys
from pathlib import Path
from types import SimpleNamespace

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'skills' / 'reaction-draw' / 'scripts'))
import check_rules  # noqa: E402

OWN = check_rules.Finding('crossing at pivot', arrows=['A3'], warning=True, exception='own atom')
ROUTE = ['arrow A3: no route keeps every rule (touches ink)']


def figure(problems):
    return SimpleNamespace(problems=problems, resolved={'panels': []}, exceptions={}, atoms={}, nbrs={})


def main():
    only_own = {'overlap_arrow_bond': {'warnings': [OWN], 'findings': []}}
    assert check_rules.layout_signals(figure(ROUTE), only_own) == [], 'a crossing at its own atom alone is no signal'
    touch = check_rules.Finding('arrow A3 touches bond MC.ser:74-MC.ser:75 (-0.00 pt)', arrows=['A3'])
    both = {'overlap_arrow_bond': {'warnings': [OWN], 'findings': [touch]}}
    assert check_rules.layout_signals(figure(ROUTE), both) == [('route', 'A3', 1.0)], 'a failed arrow keeps its signal'
    assert check_rules.layout_signals(figure(ROUTE), {}) == [('route', 'A3', 1.0)]
    for gap, expected in [(-0.01, []), (0, [('arrows_clear', 'A3', 0)]), (0.423, [('arrows_clear', 'A3', 0.42)])]:
        warning = check_rules.Finding('reworded', arrows=['A3'], value=gap, warning=True)
        assert check_rules.layout_signals(figure([]), {'arrows_clear': {'warnings': [warning]}}) == expected
    print('signals: 6 cases')


if __name__ == '__main__':
    main()
