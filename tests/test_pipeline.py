# SPDX-License-Identifier: Apache-2.0
"""The same input and a single drawing's candidates, without starting a browser."""
import copy
import hashlib
import io
import json
from pathlib import Path
import sys
import subprocess
import tempfile
from types import SimpleNamespace
import unittest
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'skills' / 'reaction-draw' / 'scripts'))
import draw_figure as dr
import octet_draw
import settle
import specutil
import layout


def load(data, **options):
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp) / 'input.json'
        p.write_text(json.dumps(dict(format=2, name='test', panels=data, **options)), encoding='utf-8')
        return specutil.load_spec(p)


class ArrowChecks(unittest.TestCase):
    def test_crossing_requires_visible_strokes(self):
        import check_rules as cr
        from svg_geometry import Shape

        xy = {'a': (0, 0), 'b': (20, 0)}
        def crosses(stops, hydrogen=False):
            ink = []
            for y, stop in enumerate(stops):
                line = Shape('bond', 'line', [(0, y), (stop, y)], False, False, .3, '')
                line.owner = ('hbond' if hydrogen else 'bond', ('a', 'b'))
                ink.append(line)
            f = SimpleNamespace(report={'curved': []}, atoms=xy, xy=xy.get, texts=lambda: [],
                                bonds=[] if hydrogen else [dict(a='a', b='b')],
                                hbonds=[('a', 'b')] if hydrogen else [], scene=lambda: {'bonds': ink})
            arc = [cr.disk_shape((10, y), .3) for y in (-5, 5)]
            return bool(cr._arrow_crossings(f, 'A', arc))

        self.assertTrue(crosses([15, 16]))
        self.assertFalse(crosses([15, 9.9]))
        self.assertFalse(crosses([10]))
        self.assertTrue(crosses([9], hydrogen=True))

    def test_route_and_export_boundaries(self):
        import check_rules as cr
        from rules import RULES
        from svg_geometry import Shape

        refs = ['P.m:%d' % m for m in range(5)]
        arrow = {'id': 'A', 'from': dict(kind='atom', refs=refs[:1]),
                 'to': dict(kind='gap', refs=refs[1:3]), 'electrons': 1}
        probes, observed, expected = [], [], []
        for kind, boundary, message in [
                ('axis', RULES['ALONG_NEAR'] * 58, 'runs along a bond'),
                ('hash', 1, 'runs over a hashed bond'),
                ('gap', 10, 'head nearer a third atom than its gap')]:
            for offset in (-0.02, 0.02):
                y = boundary + offset
                end = [40, 0]
                points = [[0, 0], [30, 0], [50, 0], [40, y if kind == 'gap' else 60], [70, 60]]
                poly = lambda x, y: [(x-1, y-1), (x+1, y-1), (x+1, y+1), (x-1, y+1)]
                polys = [poly(10, 0), poly(20, 0), poly(30, 0)]
                body = [Shape('arrow', 'poly', q, True, True, 0., '') for q in polys]
                ink, axes, hulls = [], [], []
                if kind == 'axis':
                    ink.append(Shape('bond', 'line', [(0, y), (58, y)], False, False, 0.1, ''))
                    axes.append(dict(atoms=[3, 4], p=[0, y], q=[58, y], box=[0, y, 58, y]))
                elif kind == 'hash':
                    for x in (15, 25):
                        ink.append(Shape('bond', 'poly', poly(x, y + 1), True, True, 0., ''))
                    hulls.append(dict(atoms=[3, 4], hull=[[14, y], [26, y], [26, y+2], [14, y+2]],
                                      box=[14, y, 26, y+2]))
                for line in ink:
                    line.owner = ('bond', tuple(refs[3:]))
                f = SimpleNamespace(curved=[arrow], report=dict(curved=[dict(id='A', start=None, end=end,
                                    start_ref=None, end_ref=None)], pieces={}), xy=dict(zip(refs, points)).get,
                                    atoms=dict.fromkeys(refs, {}), labeled=lambda _: False, bond_pt=58,
                                    scene=lambda: dict(bonds=ink), bonds=[dict(a=refs[3], b=refs[4], style=kind)])
                failed = (bool(cr._runs_along(f, 'A', body)) if kind == 'axis' else
                          any(cr.shape_clear(s, h, overlap_only=True) <= 0
                              for _, h in cr._hash_hulls(f) for s in body) if kind == 'hash' else
                          bool(cr.det_arrows_ends(f)))
                observed.append([message] if failed else [])
                expected.append([message] if offset < 0 else [])
                probes.append(dict(axes=axes, hulls=hulls, points=points, refs=refs, polys=polys, end=end))
        self.assertEqual(observed, expected)
        raw = subprocess.check_output(['node', str(Path(__file__).with_name('test_adapter.mjs')), '--route-cases'],
                                      input=json.dumps(dict(rules=RULES, probes=probes)), text=True)
        self.assertEqual(json.loads(raw), observed)

    def test_short_arc_heads_apart(self):
        # The check and the page judge the same heads: two short arcs, or two arcs of any length neither of which starts
        # where the other ends, keep their heads apart unless they are a pair
        import check_rules as cr
        from rules import RULES
        from svg_geometry import Shape

        limit = RULES['HEADS_APART_BONDS'] * 58
        refs = ['P.m:%d' % m for m in range(6)]
        end = lambda kind, *i: dict(kind=kind, refs=[refs[k] for k in i])
        cases = [('apart', end('atom', 0), end('atom', 1), end('atom', 2), end('atom', 3), 2, 40, True),
                 ('same source', end('atom', 0), end('atom', 1), end('atom', 0), end('atom', 3), 2, 40, False),
                 ('one forming bond', end('atom', 0), end('gap', 4, 5), end('atom', 2), end('gap', 5, 4), 1, 40, False),
                 ('long arc', end('atom', 0), end('atom', 1), end('atom', 2), end('atom', 3), 2, 70, True),
                 ('long arc from the other target', end('atom', 0), end('atom', 1), end('atom', 1), end('atom', 3), 2, 70, False)]
        probes, observed, expected = [], [], []
        for name, a_from, a_to, b_from, b_to, electrons, b_chord, counts in cases:
            for offset in (-0.02, 0.02):
                g = limit + offset
                head_a = [(40, 0), (32, -3), (32, 3)]
                head_b = [(40 + g, 0), (48 + g, -3), (48 + g, 3)]
                arcs = [dict(id='A', electrons=electrons, **{'from': a_from, 'to': a_to}),
                        dict(id='B', electrons=electrons, **{'from': b_from, 'to': b_to})]
                report = [dict(id='A', start=(0, 0), end=(40, 0)), dict(id='B', start=(40 + g + b_chord, 0), end=(40 + g, 0))]
                shapes = [('A', [Shape('arrow', 'poly', head_a, True, True, 0., '')]),
                          ('B', [Shape('arrow', 'poly', head_b, True, True, 0., '')])]
                f = SimpleNamespace(scene=lambda shapes=shapes: dict(arrows=shapes), report=dict(curved=report),
                                    curved=arcs, bond_pt=58)
                observed.append(any(x.kind == 'heads' for x in cr.det_overlap_arrow_arrow(f)))
                expected.append(counts and offset < 0)
                side = lambda e: dict(kind=e['kind'], atoms=[refs.index(r) for r in e['refs']])
                probes.append(dict(a=dict(src=side(a_from), snk=side(a_to), electrons=electrons), head_a=head_a, tip_a=[40, 0],
                                   chord_a=40, b=dict(src=side(b_from), snk=side(b_to), electrons=electrons), head_b=head_b,
                                   chord_b=b_chord))
        self.assertEqual(observed, expected)
        raw = subprocess.check_output(['node', str(Path(__file__).with_name('test_adapter.mjs')), '--head-cases'],
                                      input=json.dumps(dict(rules=RULES, probes=probes)), text=True)
        self.assertEqual(json.loads(raw), observed)
        # heads too near ask for the same room as touching arrows (longer bonds under local hooks)
        hit = cr.Finding('heads', arrows=['A', 'B'], kind='heads')
        self.assertEqual(dr._crowded_arrows(dict(checks=dict(overlap_arrow_arrow=dict(findings=[hit])))), {'A', 'B'})

    def test_tail_between_bonds(self):
        # The check and the page judge the same tails: a tail at a bond keeps TAIL_MARGIN_PT nearer its own bond's ink
        # than any other drawn bond's ink; a bond to a hidden hydrogen is not drawn and does not count
        import math
        import check_rules as cr
        from rules import RULES
        from svg_geometry import Shape

        limit, gap = RULES['TAIL_MARGIN_PT'], 10.0
        line = lambda y: [(0, y - .5), (40, y - .5), (40, y + .5), (0, y + .5)]
        atoms = {'P.m:%d' % k: dict(ref='P.m:%d' % k, hidden_h=k == 4) for k in range(5)}
        observed, expected, probes = [], [], []
        for angle in (0, 30):
            turn = lambda q: (q[0] * math.cos(math.radians(angle)) - q[1] * math.sin(math.radians(angle)),
                              q[0] * math.sin(math.radians(angle)) + q[1] * math.cos(math.radians(angle)))
            own, other, hidden = [turn(q) for q in line(0)], [turn(q) for q in line(gap)], [turn(q) for q in line(5)]
            for offset in (-0.02, 0.02):
                pt = turn((20, (gap - limit - offset) / 2))
                shapes = []
                for poly, refs in ((own, ('P.m:0', 'P.m:1')), (other, ('P.m:2', 'P.m:3')), (hidden, ('P.m:2', 'P.m:4'))):
                    s = Shape('bond', 'poly', poly, True, True, 0., '')
                    s.owner = ('bond', refs)
                    shapes.append(s)
                f = SimpleNamespace(scene=lambda shapes=shapes: dict(bonds=shapes), atoms=atoms)
                margin, near = cr._tail_margin(f, pt, ['P.m:0', 'P.m:1'])
                observed.append(margin < limit)
                expected.append(offset < 0)
                self.assertEqual(near, ('P.m:2', 'P.m:3'))
                probes.append(dict(p=pt, own=[own], others=[other]))
        self.assertEqual(observed, expected)
        raw = subprocess.check_output(['node', str(Path(__file__).with_name('test_adapter.mjs')), '--tail-cases'],
                                      input=json.dumps(dict(rules=RULES, probes=probes)), text=True)
        self.assertEqual(json.loads(raw), observed)
        # the bond an end reads as is a drawn one: a hidden hydrogen's bond nearer to it is passed over
        f = SimpleNamespace(atoms=atoms, bonds=[dict(a='P.m:0', b='P.m:1'), dict(a='P.m:0', b='P.m:4')],
                            xy=lambda r: dict(zip(atoms, [(0, 0), (40, 0), (0, 40), (40, 40), (20, 3)]))[r])
        self.assertEqual(cr._nearest_end(f, (20, 2), 'bond'), ('P.m:0', 'P.m:1'))
        # a tail between two lines asks for the same wider seating of its arrow as a tail off its bond's middle
        hit = cr.Finding('tail', arrows=['A'], kind='tail between bonds')
        self.assertIn('tail between bonds', dr.ARROW_SEAT_KINDS)
        self.assertTrue(hit.kind in dr.ARROW_SEAT_KINDS)

    def test_manual_hbond_targets(self):
        import fix_hbonds as fix
        from rules import Finding
        def pair(a, b):
            return [dict(panel='P', species=k, sid='P.'+k, atom=1) for k in (a, b)]
        first, second = pair('a', 'b'), pair('a', 'c')
        lay = SimpleNamespace(panels=[dict(id='P', species=['a', 'b', 'c'], hbonds=[first, second])])
        def targets(finding, crossing=False):
            return fix._targets(lay, dict(checks=dict(test=dict(findings=[finding]))), crossing)
        old = 'label (P.c:1) touches hbond P.b:1-P.a:1'
        changed = Finding('different wording', kind='touch', atoms=('P.c:1', 'P.b:1', 'P.a:1'),
                          hbonds=[('P.b:1', 'P.a:1')])
        for item in (old, changed):
            self.assertEqual(targets(item), [('P', first)])
            self.assertEqual(targets(item, True), [('P', first), ('P', second)])


class Inputs(unittest.TestCase):
    def test_panel_diagnostics(self):
        panel = dict(id='P', species=[dict(id='m', smiles='[CH4:1]')], eta=[{}], pseudobonds=[[]])
        with self.assertRaises(specutil.SpecError) as caught:
            load([panel])
        for field in ('eta', 'pseudobond'):
            self.assertIn(field, str(caught.exception))

    def test_coordinated_stereocenter(self):
        panels = [dict(id='P', species=[dict(id='m', smiles='[Zn+2:1][O-:2][CH:3]([F:4])[Cl:5]')])]
        with self.assertRaisesRegex(specutil.SpecError, 'atom 3 is a stereocenter'):
            load(panels)
        load(panels, expected_stereo={'P.m:3': 'unspecified'})
        with mock.patch('stereochemistry.potential_centers', side_effect=ValueError('bad center')):
            with self.assertRaisesRegex(specutil.SpecError, 'stereocenters could not be checked'):
                load(panels)

    def test_carbon_label_question(self):
        mol = dict(id='sub', smiles='[CH2:1]1[CH2:2][CH2:3]1')
        spec = load([dict(id='R', species=[dict(mol, show=[1, 2, 3])]),
                     dict(id='TS', species=[dict(mol, show=[1, 2], label={'3': 'C'})]),
                     dict(id='P', species=[dict(mol, show=[1])])])
        before = copy.deepcopy(spec)
        warning, = dr._input_warnings(spec)
        self.assertIn('INPUT WARNING: R.sub, TS.sub:', warning)
        self.assertIn('show the C symbol at every carbon?', warning)
        self.assertIn('the carbon maps from "show"', warning)
        self.assertIn('the "C" entries from "label"', warning)
        self.assertIn('example: "numbers": {"1":"1", "2":"2"}', warning)
        self.assertEqual(spec, before)

    def test_keep_existing_skeletal_numbers(self):
        mol = dict(id='sub', smiles='[CH3:21][CH2:22][CH3:23]', show=[21, 22, 23])
        panels = [dict(id=p, species=[mol]) for p in ('R', 'P')]
        numbers = {'21': '4', '22': '7'}
        spec = load(panels, numbers=numbers)
        warning, = dr._input_warnings(spec)
        self.assertIn('R.sub, P.sub:', warning)
        self.assertIn('remove "show": [21,22,23]', warning)
        self.assertIn('keep the existing top-level "numbers" unchanged', warning)
        self.assertIn('"21":"4", "22":"7"', warning)
        self.assertNotIn('example:', warning)
        del mol['show']
        skeletal = load(panels, numbers=numbers)
        self.assertEqual(skeletal['number_of'], spec['number_of'])
        self.assertEqual(list(dr._input_warnings(skeletal)), [])

    def test_show_warning_abbreviates_five_or_more_maps(self):
        for size, expected in [(4, '[4,3,2,1]'), (5, '[5,4,…,1]'), (13, '[13,12,…,1]')]:
            with self.subTest(size=size):
                show = list(range(size, 0, -1))
                chain = ''.join('[CH2:%d]' % m for m in range(2, size))
                mol = dict(id='sub', smiles='[CH3:1]' + chain + '[CH3:%d]' % size, show=show)
                spec = load([dict(id='R', species=[mol])])
                warning, = dr._input_warnings(spec)
                self.assertIn('remove "show": ' + expected + ' and ', warning)
                self.assertEqual(spec['panels'][0]['raw']['species'][0]['show'], list(range(size, 0, -1)))

    def test_no_question_for_automatic_or_selective_labels(self):
        mols = [dict(id='single', smiles='[O:1]=[C:2]=[O:3]', show=[2]),
                dict(id='pair', smiles='[CH2:4]=[CH2:5]', show=[4, 5]),
                dict(id='chain', smiles='[CH3:6][CH2:7][CH3:8]', show=[6, 8]),
                dict(id='rad', smiles='[CH3:9][CH:10][CH3:11]', show=[9, 11], radicals={'10': 1})]
        spec = load([dict(id='P', species=mols)])
        self.assertIn(10, spec['species_by_id']['P.rad']['show'])
        self.assertEqual(list(dr._input_warnings(spec)), [])

    def test_preflight_does_not_start_layout_or_browser(self):
        data = dict(format=2, name='test', panels=[
            dict(id='R', species=[dict(id='s', smiles='[CH3:1][CH2:2][CH3:3]', show=[1, 2, 3])])])
        with tempfile.TemporaryDirectory() as tmp, mock.patch.object(layout, 'compute', side_effect=AssertionError), \
                mock.patch.object(dr, '_backend', side_effect=AssertionError):
            p = Path(tmp) / 'input.json'
            p.write_text(json.dumps(data), encoding='utf-8')
            lines = []
            self.assertEqual(dr.check_input(p, lines.append), 0)
            self.assertIn('"show": [1,2,3]', lines[0])
            self.assertEqual(list(Path(tmp).iterdir()), [p])
            data['panels'][0]['species'][0]['smiles'] = '[CH3:1][OH:1]'
            p.write_text(json.dumps(data), encoding='utf-8')
            self.assertEqual(dr.check_input(p, lines.append), 2)

    def test_duplicate_atom_number_and_label(self):
        panels = [dict(id='A', species=[dict(id='co2', smiles='[O:1]=[C:2]=[O:3]', show=[2])])]
        for key in ('2', 'co2:2', 'A.co2:2'):
            with self.assertRaisesRegex(specutil.SpecError, 'A.co2:2: "numbers" repeats'):
                dr._preflight(load(panels, numbers={key: 'C'}))
        dr._preflight(load(panels, numbers={'2': '1', '3': 'Oγ'}))
        labeled = [dict(id='A', species=[dict(id='co2', smiles='[O:1]=[C:2]=[O:3]', label={'2': 'C1', '3': 'O3'})])]
        for numbers, ref in (({'2': '1'}, 'A.co2:2'), ({'3': '3'}, 'A.co2:3')):
            with self.assertRaisesRegex(specutil.SpecError, ref + ': the label .* already shows the atom number'):
                dr._preflight(load(labeled, numbers=numbers))
        dr._preflight(load(labeled))

    def test_hydrogen_count_in_label_before_layout(self):
        def check(label, keep=False):
            mol = dict(id='s', smiles='[CH3:1][O:2][H:3]', label={'1': 'CH3', '2': label},
                       keep_h=[3] if keep else [])
            return dr._preflight(load([dict(id='A', species=[mol])]))[2]

        self.assertFalse(check('OH'))
        self.assertFalse(check('HO'))
        self.assertFalse(check('O4', keep=True))
        with self.assertRaisesRegex(specutil.SpecError, 'A.s:2: label .*OH4.*numbers'):
            check('OH4', keep=True)
        with self.assertRaisesRegex(specutil.SpecError, 'H count'):
            check('OH', keep=True)
        self.assertIn('INPUT WARNING:', check('OH4')[0])

    def test_conservation_and_alkene_questions(self):
        def questions(left, right, **step):
            s = load([dict(id=k, species=[dict(id='s', smiles=smiles)]) for k, smiles in
                      [('R', left), ('P', right)]], reaction_arrows=[{'from': 'R', 'to': 'P', **step}])
            f = dr.check_rules.Figure(specutil.input_graph(specutil.prepare(s)), {}, {}, None)
            return list(dr.check_rules.step_questions(f))
        self.assertIn('charge', questions('[OH2:1]', '[OH-:1]')[0])
        self.assertIn('H count', questions('[OH2:1]', '[OH-:1]')[0])
        self.assertFalse(questions('[OH2:1]', '[OH-:1]', summary=True))
        self.assertIn('O:2', questions('[CH4:1]', '[CH3:1][OH:2]')[0])
        s = '[CH3:1][CH:2]=[CH:3][CH3:4]'
        self.assertIn('2=3', questions(s, s)[0])
        alkene = '[CH3:1]/[CH:2]=[CH:3]/[CH3:4]'
        self.assertFalse(questions(alkene, alkene))
        self.assertFalse(questions(alkene, '[CH3:4]/[CH:3]=[CH:2]/[CH3:1]'))
        self.assertIn('geometry at 2=3', questions(alkene, r'[CH3:1]/[CH:2]=[CH:3]\[CH3:4]')[0])
        self.assertFalse(questions('[CH2:1]=[CH2:2]', '[CH2:1]=[CH2:2]'))

    def test_summary_fragmentation_and_lost_label(self):
        def questions(products, **step):
            panels = [dict(id='R', species=[dict(id='azo', smiles='[CH3:1][N:2]=[N:3][CH3:4]')]),
                      dict(id='P', species=[dict(id=k, smiles=v) for k, v in products])]
            s = load(panels, reaction_arrows=[{'from': 'R', 'to': 'P', **step}])
            f = dr.check_rules.Figure(specutil.input_graph(specutil.prepare(s)), {}, {}, None)
            return list(dr.check_rules.step_questions(f))
        split = [('m1', '[CH3:1]'), ('m4', '[CH3:4]'), ('n2', '[N:2]#[N:3]')]
        q = questions(split, summary=True)
        self.assertEqual(len(q), 1)
        self.assertIn('omit the arrows breaking 1-2, 3-4 and changing 2-3', q[0])
        q = questions(split, summary=True, below='−N_{2}')
        self.assertIn('says N2 leaves, but panel P still draws it (P.n2)', q[0])
        self.assertEqual(len(questions(split[:2], summary=True, below='−N₂')), 0)
        self.assertEqual(len(questions(split[:2], summary=True, above='C3-H')), 0)

    def test_summary_charge_and_missing_product(self):
        def check(oxygen, leaving=True, summary=True):
            reactants = [dict(id='m', smiles='[CH3:1][Cl:3]'), dict(id='n', smiles='[OH-:2]')]
            products = [dict(id='m', smiles='[CH3:1]' + oxygen)]
            if leaving:
                products.append(dict(id='ion', smiles='[Cl-:3]'))
            panels = [dict(id='R', species=reactants), dict(id='P', species=products)]
            with tempfile.TemporaryDirectory() as tmp:
                p = Path(tmp) / 'input.json'
                step = {'from': 'R', 'to': 'P', 'summary': summary}
                p.write_text(json.dumps(dict(format=2, name='test', panels=panels, reaction_arrows=[step])))
                with mock.patch.object(layout, 'compute', side_effect=AssertionError):
                    _, result, lines = dr._preflight(p)
                return result['failed'], ' '.join(lines)

        self.assertEqual(check('[OH:2]'), ([], ''))
        failed, message = check('[OH2+:2]')
        self.assertFalse(failed)
        self.assertIn('R -> P', message)
        self.assertIn('charge changes from -1 to 0', message)
        self.assertIn('forming 1-2', message)
        self.assertIn('remove "summary"', check('[OH:2]', leaving=False)[1])
        self.assertIn('arrows_steps', check('[OH:2]', summary=False)[0])
        panel = dict(state={'1': (0, 0, 'O', 'atom'), '5': (0, 0, 'H', 'atom')},
                     curved=[{'id': 'a1', 'from': dict(kind='atom', refs=['A.r:1']),
                              'to': dict(kind='atom', refs=['A.h:5'])}])
        self.assertIn('O:1-H:5', dr.check_rules._missing_product(panel, {'1', '5'}))
        self.assertIsNone(dr.check_rules._missing_product(panel, {'1'}))
        self.assertIsNone(dr.check_rules._missing_product(panel, set()))

    def test_input_electron_warning_and_missing_arrow(self):
        template = Path(dr.__file__).resolve().parent.parent / 'templates'
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / 'reaction.json'
            data = json.loads((template / 'radical_homolysis.json').read_bytes())
            data['panels'][0]['arrows'].pop()
            p.write_text(json.dumps(data), encoding='utf-8')
            lines = []
            dr.check_input(p, lines.append)
            self.assertTrue(any(line.startswith('INPUT WARNING: electron_flow') for line in lines))
            data = json.loads((template / 'proton_transfer.json').read_bytes())
            data['panels'][0]['arrows'] = []
            p.write_text(json.dumps(data), encoding='utf-8')
            with mock.patch.object(layout, 'compute', side_effect=AssertionError):
                code, _ = dr.run(p, Path(tmp) / 'check', log=lines.append)
            self.assertEqual(code, 1)
            self.assertTrue(any('FIX arrows_steps' in line for line in lines))

    def test_notes_before_vertical_arrow(self):
        mol = dict(id='s', smiles='[CH3:1][CH3:2]')
        notes = [dict(text='Pocket', xy=[0, 30]), dict(text='Adjacent residue', xy=[0, 31])]
        panels = [dict(id='R', title='Reactant', species=[mol], texts=notes),
                  dict(id='P', title='Product', species=[mol])]
        f = specutil.resolve(load(panels, rows=[['R'], ['P']], reaction_arrows=[{'from': 'R', 'to': 'P'}]))
        p, arrow = f['panels'][0], f['reaction_arrows'][0]
        top, bottom = p['texts']
        self.assertLess(p['title']['y'], top['y'])
        self.assertLess(top['y'], bottom['y'])
        self.assertLess(bottom['y'], arrow['y1'])
        self.assertLess(arrow['y1'], arrow['y2'])

    def test_concave_ring_faces_the_interior(self):
        # One adjacent atom lies across the bond from the rest of the ring.
        styles = {frozenset((0, 1)): '1.5', frozenset((4, 5)): 'partial'}
        cross = [0, 1, -1, -1, -2, 0].__getitem__
        self.assertLess(octet_draw.ring_side(list(range(6)), styles, cross), 0)
        self.assertLess(octet_draw.ring_side(list(reversed(range(6))), styles, cross), 0)

    def test_projection_order_and_reload(self):
        import projections
        mol = dict(id='s', smiles='[CH2:1]1[CH2:2][CH2:3][CH2:4][CH2:5][CH2:6]1')
        def ring(kind, ids, **extra):
            return load([dict(id='R', species=[dict(mol, conformation=dict(kind=kind, atoms=ids), **extra)])])
        for ids in ([1, 1, 3, 4, 5, 6], [1, 3, 2, 4, 5, 6], [1], [True, 2, 3, 4, 5, 6]):
            with self.assertRaises(specutil.SpecError):
                ring('boat', ids)
        ids = [1, 2, 3, 4, 5, 6]
        with self.assertRaises(specutil.SpecError):
            ring('chair', ids, xy={'1': [2, 0]})
        shapes = []
        for kind in ('chair', 'boat', 'haworth'):
            resolved = specutil.resolve(ring(kind, ids))
            view = resolved['panels'][0]['projections'][0]
            shapes.append(view['points'])
            atoms = {a['ref']: a for a in resolved['panels'][0]['atoms']}
            reload = {'atoms': atoms, 'cdxml': {'atoms': copy.deepcopy(atoms)}}
            self.assertEqual(list(projections.check(view, reload)), [])
            reload['cdxml']['atoms']['R.s:4']['y'] += .5
            self.assertIn('CDXML', next(projections.check(view, reload)))
        self.assertEqual(len({repr(s) for s in shapes}), 3)

    def test_ring_tips_independent_of_template(self):
        import projections
        for kind, other in (('chair', 'boat'), ('boat', 'chair')):
            points = dict(enumerate(projections.RINGS[other]))
            atoms = {m: dict(x=x, y=y) for m, (x, y) in points.items()}
            # Even if the reference and the loaded file agree, the two
            # nominal conformations must not have the same folding direction.
            errors = list(projections.check(dict(kind=kind, points=points), dict(atoms=atoms)))
            self.assertTrue(any('tip directions' in e for e in errors))

    def test_newman_origins_and_labels(self):
        import math
        import projections
        refs = list('abcdef')
        circle = dict(kind='oval', x1=-1., x2=1., y1=-1., y2=1.)
        labels, lines = [], []
        for i, ref in enumerate(refs):
            angle = math.radians([90, 210, 330, 270, 30, 150][i])
            x, y = math.cos(angle), math.sin(angle)
            lines.append({'ref': ref, 'from': (0., 0.) if i < 3 else (x, y), 'to': (2*x, 2*y)})
            labels.append(dict(role='newman', text=ref, x=3*x, y=3*y))
        saved = dict(atoms={r: dict(el=r) for r in refs}, captions=labels, newman=[lines], boxes=[circle])
        self.assertIsNone(projections._newman(refs, saved))
        for k, key, bad in [(3, 'from', (0, 0)), (0, 'to', lines[3]['to']), (1, 'ref', 'c')]:
            trial = copy.deepcopy(saved)
            trial['newman'][0][k][key] = bad
            self.assertTrue(projections._newman(refs, trial))
        labels[0]['text'], labels[3]['text'] = labels[3]['text'], labels[0]['text']
        self.assertTrue(projections._newman(refs, saved))

    def test_wheland_contributors_and_saturated_site(self):
        path = Path(__file__).parent / 'layout'
        raw = json.loads((path / 'wheland_forms.json').read_text(encoding='utf-8'))
        ring = [1, 2, 3, 4, 5, 6]
        for i, panel in enumerate(raw['panels']):
            mol = panel['species'][0]
            mol['wheland'] = ring
            props = dict(expected_stereo=raw['expected_stereo'])
            spec = load([dict(id='A', species=[mol])], **props)
            p = specutil.input_graph(spec)['panels'][0]
            self.assertEqual(p['wheland'][0], ['A.s:%d' % j for j in ring])
            self.assertEqual([a['ref'] for a in p['atoms'] if a['charge']], ['A.s:%d' % (2 + 2*i)])
            for bad in (ring[1:] + ring[:1], ring[:-1], ring[:-1] + [1], [1, 3, 2, 4, 5, 6]):
                with self.assertRaises(specutil.SpecError):
                    load([dict(id='A', species=[dict(mol, wheland=bad)])], **props)

    def test_label_clearance_preserves_ring_proportions(self):
        import math
        raw = json.loads((Path(__file__).parent / 'layout' / 'cmts_2.json').read_text(encoding='utf-8'))
        species = raw['panels'][1]['species'][0]

        def points(show):
            sp = load([dict(id='T', species=[dict(species, show=show)])])['species'][0]
            self.assertEqual(list(sp['xy'].values()), list(sp['projection']['points'].values()))
            return sp['xy']

        def delta(xy, m):
            return tuple(xy[m][i] - xy[7][i] for i in (0, 1))

        for kind in ('chair', 'boat'):
            species['conformation']['kind'] = kind
            original, enlarged = points([]), points([7, 9])
            ratio = math.dist(enlarged[7], enlarged[9]) / math.dist(original[7], original[9])
            self.assertGreater(ratio, 1)
            for m in original:
                for x, y in zip(delta(original, m), delta(enlarged, m)):
                    self.assertAlmostEqual(x * ratio, y)

    def test_chair_with_five_membered_return_path(self):
        import math
        ring = [1, 2, 3, 4, 5, 6]
        sp = dict(id='s', smiles='[CH:1]12[CH2:2][CH:3]([CH2:7][CH2:8]2)[CH2:4][CH2:5][CH2:6]1',
                  ts=True, bond_style={'3-4': 'partial', '6-1': 'partial'},
                  conformation=dict(kind='chair', atoms=ring))
        xy = load([dict(id='T', species=[sp])])['species'][0]['xy']
        self.assertEqual(set(xy), set(range(1, 9)))
        for a, b in [(8, 7), (7, 3)]:
            self.assertAlmostEqual(math.dist(xy[a], xy[b]), math.dist(xy[1], xy[8]))
        sp['conformation']['atoms'] = ring[2:] + ring[:2]
        self.assertEqual(load([dict(id='T', species=[sp])])['species'][0]['xy'], xy)

    def test_rotation_outside_projection(self):
        import math
        mol = dict(id='s', smiles='[CH:1]1([O:7][CH3:8])[CH2:2][CH:3]([OH:9])[CH2:4][CH2:5][CH2:6]1',
                   conformation=dict(kind='chair', atoms=[1, 2, 3, 4, 5, 6], up=[9]))
        spec = specutil.prepare(load([dict(id='R', species=[mol])],
                                     expected_stereo={'s:1': 'unspecified', 's:3': 'unspecified'}))
        fig = SimpleNamespace(resolved=specutil.resolve(spec))
        def moves(mp):
            hit = SimpleNamespace(atoms=['R.s:%d' % mp], panels=['R'])
            result = dict(failed=['arrows_ends'], checks={'arrows_ends': dict(findings=[hit])})
            return list(dr._projection_moves(spec, fig, result, 'R', None))
        def point(r, mp):
            atom = next(a for a in r['panels'][0]['atoms'] if a['ref'] == 'R.s:%d' % mp)
            return atom['x'], atom['y']
        self.assertFalse(moves(9))
        options = moves(8)
        self.assertTrue(options)
        for r, _ in options:
            for a, b in [(1, 2), (1, 6), (3, 9), (1, 7), (7, 8)]:
                self.assertAlmostEqual(math.dist(point(r, a), point(r, b)),
                                       math.dist(point(fig.resolved, a), point(fig.resolved, b)), places=3)
            self.assertAlmostEqual(point(r, 3)[1] - point(r, 9)[1], 1.)

    def test_bridged_chair(self):
        import math
        from svg_geometry import crosses
        import check_rules as cr
        raw = json.loads((Path(__file__).parent / 'layout' / 'cmts_2.json').read_text(encoding='utf-8'))
        view = raw['panels'][1]['species'][0]['conformation']
        original = view['atoms'][:]
        for i in range(len(original)):
            view['atoms'] = original[i:] + original[:i]
            q = specutil.resolve(load(raw['panels'], numbers=raw['numbers']))
            p = q['panels'][1]
            self.assertFalse(cr.det_bond_crossing(cr.Figure(q, {}, None, None)))
            if i == 0:
                fixed = p['projections'][0]['points']
            self.assertEqual(p['projections'][0]['points'], fixed)
        self.assertEqual(p['projections'][0]['kind'], 'chair')
        pts = {int(a['ref'].split(':')[-1]): (a['x'], a['y']) for a in p['atoms']}
        self.assertFalse(crosses(*(pts[i] for i in (3, 6, 4, 5))))
        for a, b in [(3, 5), (5, 4), (4, 1), (1, 10)]:
            self.assertAlmostEqual(math.dist(pts[a], pts[b]), 1, delta=.2)
        self.assertLess(pts[4][1], pts[3][1])
        self.assertLess(pts[3][1], pts[9][1])
        self.assertLess(pts[6][0], pts[3][0])

    def test_chair_on_either_ring_and_space_for_methylene(self):
        import math
        raw = json.loads((Path(__file__).parent / 'layout' / 'cmts_2.json').read_text(encoding='utf-8'))
        sp = raw['panels'][1]['species'][0]

        def points(ring, show):
            sp['conformation']['atoms'], sp['show'] = ring, show
            spec = load(raw['panels'], numbers=raw['numbers'])
            return next(s['xy'] for s in spec['species'] if s.get('projection'))

        ring = [10, 2, 3, 9, 7, 13]
        plain, labelled = points(ring, []), points(ring, [9])
        self.assertEqual({i for i in plain if plain[i] != labelled[i]}, {6, 11, 12})
        self.assertGreater(min(labelled[i][0] - labelled[9][0] for i in (11, 12)), 1.65)
        self.assertAlmostEqual(math.dist(labelled[11], labelled[6]), math.dist(labelled[12], labelled[6]))
        other = points([10, 2, 3, 5, 4, 1], [])
        self.assertEqual(plain.keys(), other.keys())
        self.assertGreater(other[5][1], other[3][1])
        self.assertLess(other[9][1], other[3][1])

    def test_substituent_on_shared_chair_path(self):
        import projections
        mol = dict(id='s', ts=True,
                   smiles='[CH:1]1([OH:10])[CH:2]([O:30][C:7]([C:8](=[O:14])[O-:15])[CH2:9]2)'
                          '[C:6]([C:60](=[O:11])[O-:12])[CH:3]2[CH:5]=[CH:4]1',
                   conformation=dict(kind='chair', atoms=[2, 6, 3, 9, 7, 30]),
                   bond_style={'2-30': 'partial', '3-9': 'partial', '6-3': '1.5', '2-6': '1.5',
                               '7-9': '1.5', '7-30': '1.5'})
        sp = load([dict(id='T', species=[mol])])['species'][0]
        atoms = sp['graph']['atoms']
        edges = []
        for b in sp['graph']['bonds']:
            i, j = (atoms[b[k]]['map'] for k in ('a', 'b'))
            edges.append((i, j, b['order'], sp['bond_style'].get((i, j), sp['bond_style'].get((j, i)))))
        self.assertFalse(list(projections.conflicts(edges, sp['xy'])))

    def test_two_contacts_to_a_projected_ring(self):
        import math
        panel = json.loads((Path(__file__).parent / 'layout' / 'cmts_2.json').read_text(encoding='utf-8'))['panels'][1]
        panel['species'].append(dict(id='water', smiles='[H:21][O:22][H:23]'))
        for near, far in ((14, 15), (15, 14)):
            panel['hbonds'] = [['water:21', 'substrate:13'], ['substrate:%d' % near, 'water:23']]
            pts = load([panel])['species'][0]['xy']
            self.assertLess(math.dist(pts[13], pts[near]), math.dist(pts[13], pts[far]))

    def test_perspective_crossings(self):
        from projections import conflicts
        xy = {1: (0, 0), 2: (2, 0), 3: (1, -1), 4: (1, 1), 5: (2, .2)}
        def overlap(first, second):
            return bool(list(conflicts([first, second], xy)))
        plain, dashed = (1, 2, 1, 'plain'), (1, 2, 1, 'partial')
        self.assertTrue(overlap(plain, (3, 4, 2, 'plain')))
        self.assertTrue(overlap(plain, (1, 5, 1, 'plain')))
        self.assertFalse(overlap(dashed, (3, 4, 1, 'plain')))
        self.assertFalse(overlap(dashed, (2, 4, 1, 'partial')))
        self.assertFalse(overlap(plain, (3, 4, 1, 'plain')))

    def test_local_layout_instructions(self):
        import check_rules as cr
        for name, kind in [('bond_crossing', 'perspective overlap'), ('lone_pair_geometry', 'lone pair clearance')]:
            error = cr.Finding('example', kind=kind, atoms=['TS.sub:2'])
            result = dict(failed=[name], checks={name: dict(findings=[error])})
            self.assertIn('LAYOUT FIX: panel TS', dr.layout_next(result))
            other = cr.Finding('nearby label', atoms=['TS.sub:4'])
            result['checks']['overlap_text_text'] = dict(findings=[other])
            result['failed'].append('overlap_text_text')
            self.assertIn('LAYOUT FIX: panel TS', dr.layout_next(result))
            result['checks']['overlap_text_text']['findings'] = [cr.Finding('elsewhere', atoms=['P.sub:4'])]
            self.assertNotIn('LAYOUT FIX', dr.layout_next(result))
            result['failed'] = [name]
            result['failed'].append('stereochemistry')
            self.assertNotIn('LAYOUT FIX', dr.layout_next(result))
            result['failed'] = []
            self.assertNotIn('LAYOUT FIX', dr.layout_next(result))
            result['failed'] = [name]
            result['checks'][name]['findings'] = [cr.Finding('unrelated')]
            self.assertNotIn('LAYOUT FIX', dr.layout_next(result))

    def test_folded_h_between_two_labels_on_the_same_carbon(self):
        import check_rules as cr
        o, n, c = 'p.m:1', 'p.m:2', 'p.m:3'
        labels = [(o, 'label', 'O', (0, 0, 7, 7)), (n, 'label', 'N', (15, 0, 21, 7))]
        f = SimpleNamespace(report={'texts': []}, texts=lambda: labels, residue_atoms=lambda: {},
                            atoms={o: {'el': 'O'}, n: {'el': 'N'}},
                            bonds=[dict(a=c, b=o), dict(a=c, b=n)])
        labels.append((n, 'label', 'H', (8, 0, 14, 7)))
        self.assertEqual([m.kind for m in cr.det_overlap_text_text(f)], ['letters near'])
        items = [(r, kind, box) for r, kind, _, box in labels]
        failing = {}
        dr._room_gaps(f, items, [], failing=failing)
        self.assertIn((o, n), failing)
        self.assertFalse(dr._room_gaps(f, items, [], {n: (4, 0)}))
        labels[-1] = (n, 'label', 'H', (15, 8, 21, 15))
        self.assertFalse(cr.det_overlap_text_text(f))
        # The shared centre still permits two element symbols close together.
        labels[1] = (n, 'label', 'N', (8, 0, 14, 7))
        self.assertFalse(cr.det_overlap_text_text(f))

    def test_pair_belongs_to_oxygen_in_ho_and_oh(self):
        import check_rules as cr
        ref = 'P.a:1'
        oxygen = (-3., -3., 3., 3.)
        f = SimpleNamespace(size=10., texts=lambda: [], scene=lambda: dict(bonds=[], marks=[]),
                            atoms={ref: dict(el='O')}, xy=lambda _: (0, 0), lone_pairs=[ref], curved=[],
                            symbol_box=lambda _: oxygen)
        for side in (-1, 1):
            pieces = [dict(text='O', box=oxygen), dict(text='H', box=(side * 7 - 3, -3., side * 7 + 3, 3.))]
            for x in (12 * side, -5 * side):
                pair = dict(ref=ref, center=(x, 0.), radius=.9, dots=[(x, 1.9), (x, -1.9)])
                f.report = dict(lone_pairs=[pair], pieces={ref: pieces}, curved=[])
                hits = [v for v in cr.det_lone_pair_geometry(f) if getattr(v, 'kind', '') == 'lone pair ownership']
                self.assertEqual(bool(hits), x * side > 0)

    def test_pair_dot_to_bond_clearance(self):
        import check_rules as cr
        bond = cr.box_shape((0, 0, .6, 14.4))
        bond.owner = ('bond', ('p.s:1', 'p.s:2'))
        f = SimpleNamespace(size=10., texts=lambda: [], scene=lambda: dict(bonds=[bond], marks=[]),
                            atoms={'p.s:1': {}}, xy=lambda _: (0, 0), lone_pairs=['p.s:1'], curved=[])
        for gap in (.21, cr.CHARGE_CLEAR_PT - .01, cr.CHARGE_CLEAR_PT + .01):
            dot = (.6 + gap + .9, 4.)
            pair = dict(ref='p.s:1', center=(4., 4.), radius=.9, dots=[dot, (6., 4.)])
            f.report = dict(lone_pairs=[pair], curved=[])
            failures = [x for x in cr.det_lone_pair_geometry(f) if not getattr(x, 'warning', False)]
            self.assertEqual(bool(failures), gap < cr.CHARGE_CLEAR_PT)

    def test_product_skips_transition_state_coordinates(self):
        mol = dict(id='s', smiles='[CH2:1]1[CH2:2][CH2:3][CH2:4][CH2:5][CH2:6]1')
        xy = {'1': [0, 0], '2': [1, 0], '3': [2, 0]}
        spec = load([dict(id='R', species=[mol]), dict(id='TS', species=[dict(mol, ts=True, xy=xy)]),
                     dict(id='P', species=[mol])])
        lay = layout.Layout(specutil.prepare(spec))
        lay.xy['TS.s'] = lay.sp['TS.s']['xy']
        self.assertIsNone(lay.reference('P.s'))
        lay.xy['R.s'] = {1: (0, 0)}
        self.assertEqual(lay.reference('P.s'), 'R.s')

    def test_cross_panel_reference(self):
        source = dict(id='P', species=[dict(id='m', smiles='[CH3:1][OH:2].[Cl-:3]')], hbonds=[['m:2', 'm:3']])
        target = dict(id='Q', species=[dict(id='b', smiles='[OH2:6]')], texts=[dict(text='ion', near='P.m:3')])
        for panels in ([source, target], [target, source]):
            result = specutil.resolve(load(panels))
            p, q = sorted(result['panels'], key=lambda x: x['id'])
            ref = next(a['ref'] for a in p['atoms'] if a['el'] == 'Cl')
            self.assertEqual(q['texts'][0]['near'], ref)

    def test_partners_without_hydrogen_bonds(self):
        mix = dict(id='m', smiles='[CH3:1][Br:2].[OH-:3]')
        panel = dict(id='P', species=[mix], arrows=[{'from': 'm:3', 'to': 'm:1'}],
                     texts=[dict(text='base', near='m:3')])
        spec = load([panel])
        p = spec['panels'][0]
        self.assertEqual(len(p['species']), 2)
        self.assertEqual(spec['input_sources'], {'P.m': mix['smiles']})
        self.assertEqual(set(specutil.stereo_sources(spec)), {'P.m', 'P.m_3'})
        self.assertEqual(p['arrows'][0]['from']['sid'], 'P.m_3')
        self.assertEqual(p['arrows'][0]['to']['sid'], 'P.m')
        self.assertEqual(spec['raw']['panels'][0]['texts'][0]['near'], 'm_3:3')
        mix['bond_style'] = {'2-1': 'wavy'}
        spec = load([panel])
        self.assertEqual(spec['species_by_id']['P.m']['bond_style'], {(2, 1): 'wavy'})
        self.assertEqual(spec['species_by_id']['P.m_3']['bond_style'], {})
        # Explicit coordinates refer to the original assembly.
        mix['xy'] = {'3': [0, 2]}
        self.assertEqual(load([panel])['panels'][0]['species'], ['m'])

    def test_standalone_residue_caption(self):
        m = dict(id='m', smiles='[CH3:1][OH:2]')
        r = dict(id='r', smiles='[*:3]', residue={'3': 'Arg90'}, near=dict(atom='m:2', dir=90, dist=3))
        p = dict(id='P', species=[m, r])
        spec = load([p])
        self.assertEqual(specutil.stereo_sources(spec), {'P.m': m['smiles']})
        self.assertEqual(spec['input_sources']['P.r'], r['smiles'])
        tt, = spec['panels'][0]['texts']
        self.assertEqual((tt['text'], tt['near']['sid'], tt['near']['atom'], tt['dir'], tt['dist']),
                         ('Arg90', 'P.m', 2, 90, 3))
        panel, = specutil.resolve(spec)['panels']
        self.assertEqual([a['ref'] for a in panel['atoms']], ['P.m:1', 'P.m:2'])
        self.assertEqual([t['text'] for t in panel['texts']], ['Arg90'])
        for ref in [dict(hbonds=[['m:2', 'r:3']]), dict(arrows=[{'from': 'm:2', 'to': 'r:3'}])]:
            self.assertIn('P.r', load([dict(p, **ref)])['species_by_id'])
        r['smiles'] += '[CH3:4]'
        self.assertIn('P.r', load([p])['species_by_id'])

    def test_label_spacing_cannot_merge_unlabelled_carbons(self):
        import layout_repair as repair
        mol = dict(id='m', smiles='[CH3:1][CH2:2][CH2:3][CH2:4][CH2:5][CH2:6][CH3:7]')
        lay = layout.Layout(specutil.prepare(load([dict(id='A', species=[mol])])))
        sid = 'A.m'
        xy = {1: (0., 0.), 2: (1., 0.), 3: (1.5, .866), 4: (1., 1.732),
              5: (0., 1.732), 6: (-.5, .866), 7: (-1.5, .866)}
        lay.xy = {sid: xy}
        folded = {**xy, 7: xy[1]}
        with mock.patch.object(repair, '_alternatives', return_value=[(folded, 'turn')]), \
                mock.patch.object(repair, '_letter_shortfall', side_effect=lambda *_: float(lay.xy[sid] == xy)):
            repair.untangle_letters(lay)
        self.assertEqual(lay.xy[sid], xy)

    def test_forming_bond_gap_when_separating_labels(self):
        import layout_repair as repair
        raw = json.loads((Path(__file__).parent / 'layout' / 'cm_2.json').read_text(encoding='utf-8'))
        for ends in (['sub:9', 'sub:3'], ['sub:3', 'sub:9']):
            raw['panels'][0]['arrows'][1]['to'] = ends
            lay = layout.Layout(specutil.prepare(load(raw['panels'], numbers=raw['numbers'])))
            sid = 'R.sub'
            self.assertEqual(lay.open_gaps('R'), [])
            self.assertEqual(lay.open_gaps('R', internal=True), [(sid, 3, sid, 9)])
            lay.place(sid, lay.anchor_frame(sid))
            before = lay.xy[sid]
            self.assertTrue(lay.pair_misread(sid, before, internal=True))
            repair.untangle_letters(lay)
            self.assertFalse(lay.pair_misread(sid, lay.xy[sid], internal=True))
            self.assertTrue(lay.pair_misread(sid, before, internal=True))

    def test_gap_before_placing_the_second_species(self):
        lay = layout.Layout(specutil.prepare(Path(__file__).parent / 'layout' / 'cm_2.json'))
        lay.xy = {'R.sub': {3: (2., 0.)}}
        lay.sp['R.other'] = {'panel': 'R'}
        end = lay.panels[0]['arrows'][1]['to']
        end['members'][1]['sid'] = 'R.other'
        self.assertFalse(lay.pair_misread('R.other', {9: (0., 0.)}))
        self.assertTrue(lay.pair_misread('R.other', {9: (0., 0.), 4: (1., 0.)}))
        end['receiver'] = True
        self.assertFalse(lay.pair_misread('R.other', {9: (0., 0.), 4: (1., 0.)}))

    def test_contacts_on_a_folded_chain(self):
        import layout_repair as repair
        m = dict(id='m', smiles='[*:1][N:2]([H:3])[CH2:4][C:5](=[O:6])[N:7]([H:8])[CH2:9][CH2:11][CH2:12][CH2:13][CH2:14][O-:10]', cut=[1])
        p = dict(id='P', species=[m], hbonds=[['m:3', 'm:10'], ['m:8', 'm:10']])
        lay = layout.Layout(specutil.prepare(load([p])))
        xy = {1: (.45, 1.23), 2: (.46, .46), 3: (-.32, .26), 4: (1.38, -.08),
              5: (2.23, .58), 6: (3.17, .26), 7: (1.98, 1.55), 8: (1.11, 1.67),
              9: (2.53, 2.34), 11: (2., 3.22), 12: (1., 3.22), 13: (.5, 4.08),
              14: (-.41, 3.68), 10: (-.94, 2.82)}
        lay.xy = {'P.m': xy}
        gap = dr.check_rules.LETTER_CLEAR_PT / lay.style['bond_length_pt']
        before = repair._letter_shortfall(lay, 'P.m', gap)
        repair.untangle_letters(lay)
        self.assertLess(repair._letter_shortfall(lay, 'P.m', gap), before)
        self.assertFalse(repair.hbond_trouble(lay, 'P'))
        new = lay.xy['P.m']
        for i in (3, 8):
            self.assertAlmostEqual(layout.dist(new[i], new[10]), layout.dist(xy[i], xy[10]), delta=repair.SEAT_FIT)

    def test_turn_held_until_partners_settle(self):
        # Undoing the turn looks cheaper than moving the first partner.
        import numpy as np
        lay = SimpleNamespace(xy={'group': 1, 'left': 1, 'right': 1})
        moves = [({'group': 0, 'left': 0}, 'undo'), ({'left': 0}, 'left'), ({'right': 0}, 'right')]
        panel = SimpleNamespace(geometry=lambda sid, xx: np.array(xx),
                                score=lambda ids, g, rows: sum(g[s][rows[:, k]] for k, s in enumerate(ids)))
        with mock.patch.object(settle, '_moves', return_value=moves), \
                mock.patch.object(settle, '_whole', side_effect=lambda lay, p: sum(lay.xy.values())):
            score, changes = settle._descend(lay, 'P', list(lay.xy), panel, None, quick=True, held='group')
            self.assertEqual((score, changes), (1, ['left', 'right']))
            self.assertEqual(lay.xy, {'group': 1, 'left': 0, 'right': 0})
            score, _ = settle._descend(lay, 'P', list(lay.xy), panel, None, quick=True)
            self.assertEqual(score, 0)

    def test_residue_name_clearance_in_move_scores(self):
        import numpy as np
        one = dict(id='s', smiles='[*:1][CH2:2][OH:3]', residue={'1': 'Ser12'})
        two = dict(id='t', smiles='[*:4][CH2:5][OH:6]', residue={'4': 'Ser34'})
        lay = layout.Layout(specutil.prepare(load([dict(id='P', species=[one, two])])))
        lay.xy = {'P.s': {1: (0., 0.), 2: (-1., 0.), 3: (-1.5, .866)},
                  'P.t': {4: (0., 0.), 5: (1., 0.), 6: (1.5, .866)}}
        a, b = (lay.residue_boxes(s, xy)[0] for s, xy in lay.xy.items())
        panel = settle.Panel(lay, 'P', list(lay.xy), lay.contacts('P'))
        gaps = [layout.SPECIES_GAP + .1, layout.TEXT_APART + .1]
        seats = [{m: (x + a[2] - b[0] + g, y) for m, (x, y) in lay.xy['P.t'].items()} for g in gaps]
        geo = {'P.s': panel.geometry('P.s', [lay.xy['P.s']]), 'P.t': panel.geometry('P.t', seats)}
        close, clear = panel.score(panel.sids, geo, np.array([[0, 0], [0, 1]]))
        self.assertGreater(close, clear)

    def test_charge_display(self):
        for on in (True, False):
            spec = load([dict(id='P', species=[dict(id='a', smiles='[Na+:1]'), dict(id='b', smiles='[Cl-:2]')])])
            spec['drawing']['charge_circles'] = on
            lay = layout.Layout(specutil.prepare(spec))
            lay.xy = {'P.a': {1: (0., 0.)}, 'P.b': {2: (4., 0.)}}
            panel = settle.Panel(lay, 'P', list(lay.xy), lay.contacts('P'))
            self.assertFalse(panel.extras)
            self.assertTrue(all(a['ion_text'] and not a['circled'] for a in specutil.resolve(spec)['panels'][0]['atoms']))

    def test_metal_geometry_strokes_and_angles(self):
        """Every coordination template is drawn as its strokes and angles; a changed stroke, a stroke drawn from
        the ligand and an angle beyond the 10-degree tolerance fail, a smaller angle change warns."""
        import math
        import check_rules as cr
        raw = json.loads((Path(__file__).parent / 'layout' / 'metal_geometries.json').read_text(encoding='utf-8'))
        q = specutil.resolve(load(raw['panels']))
        self.assertFalse(cr.det_metal_geometry(cr.Figure(q, {}, None, None)))
        self.assertEqual(len({g['kind'] for p in q['panels'] for g in p['metal_geometry']}), 8)

        def found(change):
            r = json.loads(json.dumps(q))
            change(r)
            return [(x.kind, x.warning) for x in cr.det_metal_geometry(cr.Figure(r, {}, None, None))]

        def restyle(r):
            b = next(b for b in r['panels'][7]['bonds'] if b.get('style') == 'wedge')
            b['style'] = 'hash'
        self.assertEqual(found(restyle), [('metal strokes', False)])

        def reverse(r):
            b = next(b for b in r['panels'][6]['bonds'] if b.get('style') == 'wedge')
            b['a'], b['b'] = b['b'], b['a']
        self.assertEqual(found(reverse), [('metal strokes', False)])

        def turn(degrees):
            def change(r):
                g = r['panels'][3]['metal_geometry'][0]
                atoms = {a['ref']: a for a in r['panels'][3]['atoms']}
                c, a = atoms[g['center']], atoms[g['ligands'][0]]
                t = math.radians(degrees)
                dx, dy = a['x'] - c['x'], a['y'] - c['y']
                a['x'], a['y'] = c['x'] + dx * math.cos(t) - dy * math.sin(t), c['y'] + dx * math.sin(t) + dy * math.cos(t)
            return change
        self.assertEqual(found(turn(6)), [('metal angles', True)])
        self.assertEqual(found(turn(20)), [('metal angles', False)])

    def test_chain_angles_only_between_visible_bonds(self):
        import check_rules as cr
        xy = {'N': (0, 0), 'C': (1, 0), 'H': (0, 1), 'O': (0, -1)}
        f = SimpleNamespace(resolved={}, bonds=[], nbrs={'N': ['C', 'H']}, xy=xy.get,
                            atoms={r: dict(el=r) for r in xy}, exceptions={})
        self.assertTrue(cr.det_chain_angles(f))
        f.atoms['H']['hidden_h'] = True
        self.assertEqual(cr.det_chain_angles(f, True), ([], []))
        f.nbrs['N'].append('O')
        warnings, rows = cr.det_chain_angles(f, True)
        self.assertTrue(warnings)
        self.assertEqual(rows, [('N', [90.0], 30.0)])

    def test_element_label_keeps_hydrogens(self):
        species = dict(id='m', smiles='[CH3:1][NH2+:2][CH2:3][OH:4]')
        def atoms(**options):
            data = load([dict(id='P', species=[dict(species, **options)])])
            return {a['ref']: a['label'] for a in specutil.resolve(data)['panels'][0]['atoms']}
        shown = atoms(show=[1, 2, 4])
        self.assertEqual(atoms(label={'1': 'C', '2': 'N', '4': 'O'}), shown)
        self.assertIn(shown['P.m:2'], ('NH2', 'H2N'))
        self.assertEqual(atoms(label={'4': 'O4'})['P.m:4'], 'O4')

    def test_written_label_bounds(self):
        spec = load([dict(id='P', species=[dict(id='m', smiles='[CH3:1][OH:2]', label={'2': 'OH4'})])])
        lay = layout.Layout(specutil.prepare(spec))
        for x in (-1., 1.):
            box = lay.label_box('P.m', 2, {1: (x, 0.), 2: (0., 0.)})
            # The text extends away from the bond on either side of a frame.
            self.assertLess((box[0] + box[2]) * x, 0.)

    def test_label_order_during_hydrogen_placement(self):
        for name in ('P1′', "P1'", 'R″', 'peptide', 'SCoA', 'OAc', 'CO2'):
            for x in (-1, 0, 1):
                mol = dict(id='m', smiles='[CH3:1][*:2]', abbrev={'2': name},
                           xy={'1': [x, 0 if x else 1], '2': [0, 0]})
                resolved = specutil.resolve(load([dict(id='P', species=[mol])]))
                job, _ = octet_draw.build_job(resolved)
                i = job['refs'].index('P.m:2')
                atom = json.loads(job['doc'])['structure']['atoms'][i]
                if name != 'SCoA' and octet_draw.reversed_badly(name) and x > 0:
                    self.assertTrue(any(c['atom'] == i for c in job['attached']), name)
                else:
                    self.assertEqual(atom['text'], name)
                    if name == 'SCoA' and x > 0:
                        self.assertEqual((atom['label'], atom['align']), ('S', 'centre'))
                    self.assertEqual(i in job['fixedLabelAligns'], octet_draw.reversed_badly(name), name)

    def test_wrapping_without_explicit_rows(self):
        def rows(*widths):
            ids = list('ABCDEFG'[:len(widths)])
            boxes = {p: (0., 0., w, 1.) for p, w in zip(ids, widths)}
            lay = SimpleNamespace(spec={'reaction_arrows': []}, style=specutil.ACS_STYLE)
            return layout.Layout.wrap_rows(lay, ids, boxes, {}, lambda a, b: 0., lambda pid: None)[0]
        self.assertEqual(rows(8, 8, 8), [['A', 'B', 'C']])
        self.assertEqual(rows(15, 15, 15), [['A', 'B'], ['C']])
        self.assertEqual(rows(29, 24, 22), [['A'], ['B'], ['C']])
        self.assertEqual(rows(10, 10, 10, 10), [['A', 'B'], ['C', 'D']])
        self.assertEqual(rows(40, 10, 10), [['A'], ['B', 'C']])

    def test_readme_examples_fit_one_automatic_row(self):
        directory = Path(__file__).resolve().parents[1] / 'skills' / 'reaction-draw' / 'templates'
        for name, count in [('beza', 2), ('acyl_substitution', 3)]:
            with self.subTest(name=name):
                spec = specutil.load_spec(directory / (name + '.json'))
                r = specutil.resolve(spec)
                self.assertTrue(r['auto_rows'])
                arrows = r['reaction_arrows']
                self.assertEqual(len(arrows), count)
                self.assertEqual(len({a[k] for a in arrows for k in ('y1', 'y2')}), 1)
                for arrow, panel in zip(arrows, r['panels'][1:]):
                    self.assertLess(arrow['x1'], arrow['x2'])
                    self.assertLess(arrow['x2'], min(atom['x'] for atom in panel['atoms']))

    def test_single_panel_wrap_and_explicit_column(self):
        panels = [dict(id=p, species=[dict(id='m', smiles='[CH3:1][OH:2]')]) for p in 'AB']
        def resolve(**options):
            spec = load(panels, reaction_arrows=[{'from': 'A', 'to': 'B', 'length': 40}], **options)
            return specutil.resolve(spec)
        r = resolve()
        arrow, = r['reaction_arrows']
        a, b = [p['atoms'][0] for p in r['panels']]
        self.assertLess(a['y'], b['y'])
        self.assertEqual(arrow['y1'], arrow['y2'])
        self.assertLess(a['x'], arrow['x1'])
        self.assertLess(arrow['x1'], arrow['x2'])
        self.assertLess(arrow['y1'], b['y'])
        for col in (resolve(rows=[['A'], ['B']]), resolve(drawing={'last_panel_below': True})):
            arrow, = col['reaction_arrows']
            self.assertEqual(arrow['column_panels'], ['A', 'B'])
            self.assertEqual(arrow['x1'], arrow['x2'])
            self.assertLess(arrow['y1'], arrow['y2'])

    def test_wrapping_includes_the_outer_title_edges(self):
        def titles(last, length=36):
            panels = [dict(id=p, title=t, species=[dict(id='m', smiles='[CH3:1][OH:2]')])
                      for p, t in [('A', 'A'), ('B', last)]]
            spec = load(panels, reaction_arrows=[{'from': 'A', 'to': 'B', 'length': length}])
            return [p['title'] for p in specutil.resolve(spec)['panels']]
        a, b = titles('B')
        self.assertEqual(a['y'], b['y'])
        a, b = titles('A much longer title')
        self.assertLess(a['y'], b['y'])
        self.assertEqual(a['x'], b['x'])
        a, b = titles('A much longer title', 39)
        self.assertAlmostEqual(b['x'], layout.text_width(b['text'], 10, 14.4) / 2, places=4)

    def test_readable_print_width(self):
        import octet_run
        import rules
        import xml.etree.ElementTree as ET
        column = (rules.ROW_WIDTH_PT, rules.row_limit_pt(specutil.ACS_STYLE))
        self.assertEqual(column, (504., 630.))
        for w, expected in [(480, 480), (504, 504), (600, 504), (630, 504), (700, 560)]:
            svg = f'<svg width="{w}pt" height="100pt" viewBox="0 0 {w} 100"></svg>'
            self.assertEqual(octet_run.fit_svg(svg, None), svg)
            root = ET.fromstring(octet_run.fit_svg(svg, column))
            self.assertEqual(root.get('viewBox'), f'0 0 {w} 100')
            self.assertEqual(float(root.get('width')[:-2]), expected)
            self.assertAlmostEqual(float(root.get('height')[:-2]), 100 * expected / w, places=5)
            self.assertGreaterEqual(10 * expected / w, 8.)

    def test_rank_range_and_panel_reuse(self):
        mol = dict(id='m', smiles='[CH2:1]1[CH2:2][CH2:3]1', show=[1])
        spec = load([dict(id=p, species=[mol], title=p) for p in ('A', 'B')])
        original, calls = layout.Layout.place_texts, []
        def count(lay, pid):
            calls.append(pid)
            return original(lay, pid)
        with mock.patch.object(layout.Layout, 'place_texts', count):
            variants = specutil.resolve_candidates(spec, ['A'], 3)
        self.assertGreater(calls.count('A'), calls.count('B'))
        self.assertEqual(specutil.resolve_candidates(spec, ['A'], 3, first=2), variants[1:])
        arrange = layout.Layout.arrange
        with mock.patch.object(layout.Layout, 'arrange', lambda lay, **kw: arrange(lay)):
            self.assertEqual(variants, specutil.resolve_candidates(spec, ['A'], 3))

    def test_ring_rotations_preserve_geometry_and_explicit_orientation(self):
        mol = dict(id='m', smiles='[CH2:1]1[CH2:2][CH2:3]1', show=[1])
        spec = specutil.prepare(load([dict(id='P', species=[mol])]))
        base = specutil.resolve(spec)
        variants = specutil.resolve_candidates(spec, ['P'], 3)
        self.assertEqual(len(variants), 3)
        def edge(image):
            a, b = image['panels'][0]['atoms'][:2]
            return complex(b['x'] - a['x'], b['y'] - a['y'])
        for rank, image in variants:
            self.assertNotEqual(edge(base), edge(image))
            self.assertAlmostEqual(abs(edge(base)), abs(edge(image)), places=3)
            self.assertEqual(edge(image), edge(specutil.resolve(specutil._Prepared(spec, _choice={'P': rank}))))
        # Implicit labels such as OH also need room when the ring is rotated.
        plain = dict(id='m', smiles='[CH:1]1([OH:4])[CH2:2][CH2:3]1')
        self.assertTrue(specutil.resolve_candidates(load([dict(id='P', species=[plain])]), ['P'], 3))
        # A ring being closed across inherited coordinates needs new bond lengths first.
        import layout_repair as repair
        lay = layout.Layout(spec)
        ring = lay.mol['P.m']
        xy = layout.depict(ring.sp)[0]
        self.assertFalse(repair.distorted_ring(ring, xy, lay.style))
        xy[2] = xy[3]
        self.assertTrue(repair.distorted_ring(ring, xy, lay.style))
        fixed = load([dict(id='P', species=[dict(mol, rotate=30)])])
        self.assertEqual(specutil.resolve_candidates(fixed, ['P'], 3), [])

    def test_free_annotation_above_structure(self):
        spec = load([dict(id='P', species=[dict(id='m', smiles='[CH3:1][OH:2]')],
                          texts=[dict(text='Reaction intermediate', xy=[0, -0.1])])])
        lay = layout.Layout(specutil.prepare(spec))
        lay.xy = {'P.m': {1: (0., 0.), 2: (1., 0.)}}
        note = lay.place_texts('P')[0]
        self.assertLess(note['box'][3], lay.bbox(['P.m'])[1])
        self.assertAlmostEqual(note['x'], 0.)

    def test_number_next_to_wedge(self):
        # The number in O3 is a full-size caption. Its edge must clear
        # the broad end of the wedge, including when Arial is used.
        path = Path(__file__).parent / 'layout' / 'cmts_1.json'
        resolved = specutil.resolve(path)
        def offset():
            job, _ = octet_draw.build_job(resolved)
            doc = json.loads(job['doc'])
            label = next(t for t in job['attached'] if job['refs'][t['atom']] == 'R.sub:15')
            y = doc['structure']['atoms'][label['atom']]['y']
            return y - doc['captions'][label['caption']]['y']
        wedge = offset()
        for bond in resolved['panels'][0]['bonds']:
            if 'R.sub:15' in (bond['a'], bond['b']) and bond['style'] == 'wedge':
                bond['style'] = 'plain'
        self.assertGreater(wedge, offset())

    def test_resolution_order(self):
        a = load([dict(id='P', species=[dict(id='a', smiles='[Na+:1]', xy={'1': [0, 0]}),
                                       dict(id='b', smiles='[Cl-:2]', xy={'2': [4, 0]})],
                       texts=[dict(text='+', xy=[2, 0])])])
        b = load([dict(id='P', species=[dict(id='water', smiles='[OH2:3]')])])
        untouched = copy.deepcopy(a)
        first = specutil.resolve(a)
        specutil.resolve(b)
        self.assertEqual(first, specutil.resolve(a))
        self.assertEqual(a, untouched)

    def test_concave_ring_substituent(self):
        # The ring turns inward at vertex 2. Its smaller angle is outside
        # on either side of the page and with either neighbor order.
        adj = {1: [2, 5], 2: [1, 3], 3: [2, 4], 4: [3, 5], 5: [4, 1]}
        for sign in (-1, 1):
            points = {1: (-1, 0), 2: (0, sign), 3: (1, 0), 4: (1, 2 * sign), 5: (-1, 2 * sign)}
            for k in adj:
                for ends in (adj[k], adj[k][::-1]):
                    self.assertEqual(specutil.concave_vertex(k, ends, adj, points.__getitem__), k == 2)

    def test_blocked_forming_bond(self):
        # A short fishhook ends closer to its source than to the spectator,
        # but the spectator occupies the middle of the forming bond.
        a, b, other = 'P.a:1', 'P.b:2', 'P.c:3'
        points = {a: (0, 0), b: (10, 0), other: (7, 0), 'Q.c:3': (5, 0)}
        request = {'id': 'A', 'electrons': 1, 'from': dict(kind='atom', refs=[a]), 'to': dict(kind='gap', refs=[a, b])}
        drawn = dict(id='A', start_ref=None, end_ref=None, start=(1, 0), end=(3, 0))
        fig = SimpleNamespace(curved=[request], atoms={k: {} for k in points}, report=dict(curved=[drawn], pieces={}),
                              xy=points.__getitem__, labeled=lambda _: False)
        self.assertIn('blocks the middle', dr.check_rules.det_arrows_ends(fig)[0])
        points[other] = (7, 10)
        self.assertEqual(dr.check_rules.det_arrows_ends(fig), [])

    def test_space_for_numbers_preserves_labels(self):
        m = dict(id='m', smiles='[CH3:1][CH2:2][CH2:3][OH:4]')
        spec = specutil.prepare(load([dict(id='P', species=[m])]))
        spec['number_of'] = {('P.m', 1): '1'}
        original = copy.deepcopy(spec)
        planning = specutil._number_space(spec, ['P'])
        self.assertEqual(planning['species_by_id']['P.m']['show'], [1, 2])
        self.assertEqual(spec, original)
        result = specutil._assemble(spec, layout.compute(planning))
        ref = specutil.resolve(original)
        def labels(r):
            return [(a['ref'], a['label'], a['number']) for a in r['panels'][0]['atoms']]
        self.assertEqual(labels(result), labels(ref))

    def test_facing_single_point_anchors(self):
        target = ['r:1', 's:3']
        arrows = [{'from': src, 'to': target, 'electrons': 1} for src in target]
        species = [dict(id='r', smiles='[CH2:1][CH3:2]', radicals={'1': 1}, xy={'1': [0, 0]}),
                   dict(id='s', smiles='[CH2:3][CH3:4]', radicals={'3': 1}, xy={'3': [4, 0]}),
                   dict(id='t', smiles='[CH3:5][CH3:6]', xy={'5': [2, 2.5]})]
        lay = layout.Layout(specutil.prepare(load([dict(id='P', species=species, arrows=arrows)])))
        lay.xy = {'P.r': {1: (0, 0), 2: (1, 0)}, 'P.s': {3: (4, 0), 4: (3, 0)},
                  'P.t': {5: (2, 2.5), 6: (2, 1.5)}}
        old = copy.deepcopy(lay.xy)
        lay.clear_anchored_gaps()
        self.assertFalse(lay.pair_misread('P.r', lay.xy['P.r']))
        for sid, xy in lay.xy.items():
            self.assertEqual(xy[next(iter(xy))], old[sid][next(iter(xy))])
            self.assertAlmostEqual(layout.dist(*xy.values()), 1)
        lay.xy = copy.deepcopy(old)
        lay.sp['P.r']['xy'][2] = (1, 0)
        lay.clear_anchored_gaps()
        self.assertEqual(lay.xy['P.r'], old['P.r'])

    def test_room_for_two_fishhooks(self):
        radical = dict(id='r', smiles='[CH3:1][C:2]([CH3:3])[C:4]#[N:5]', radicals={'2': 1}, show=[1, 3])
        alkene = dict(id='s', smiles='[CH2:6]=[CH:7][CH3:8]', show=[6])
        target = ['r:2', 's:6']
        arrows = [{'from': source, 'to': dest, 'electrons': 1}
                  for source, dest in [('r:2', target), ('s:6=7', target[::-1])]]
        p = dict(id='P', species=[radical, alkene], arrows=arrows)
        spec = load([p])
        lay = layout.Layout(specutil.prepare(spec))
        panel = settle.Panel(lay, 'P', ['P.r', 'P.s'], [])
        want = lay.contact_dist('P.r', (2, None), 'P.s', (6, None))
        self.assertEqual(panel.gaps, {frozenset([('P.r', 2), ('P.s', 6)]): want})
        atoms = {a['ref']: (a['x'], a['y']) for a in specutil.resolve(spec)['panels'][0]['atoms']}
        self.assertGreaterEqual(layout.dist(atoms['P.r:2'], atoms['P.s:6']),
                                layout.CONTACT_BASE + layout.FISHHOOK_ROOM)

    def test_receiver_types(self):
        for n, source, dest, target in ((1, ['A'], ['A', 'B'], None), (2, ['A'], ['A', 'B'], 'B'),
                                        (2, ['A'], ['B', 'C'], None), (2, ['A', 'B'], ['A', 'B'], None)):
            self.assertEqual(specutil.receiver(n, source, dest), target)

    def test_receiver(self):
        spec = specutil.prepare(Path(__file__).parent / 'specs' / 'radical_1.json')
        before = copy.deepcopy(spec)
        lay = layout.Layout(spec)
        lay.xy = {'I2.alkoxy': {11: (-1., 0.), 12: (0., 0.)}, 'I2.hbr_init': {21: (2., 0.), 22: (3., 0.)}}
        panel = settle.Panel(lay, 'I2', list(lay.xy), lay.contacts('I2'))
        self.assertEqual([len(end) for _, end in panel.chords[:2]], [2, 2])
        self.assertEqual(spec, before)


class Search(unittest.TestCase):
    def test_number_layout_keeps_previously_resolved_panels(self):
        def check(name, panels):
            item = SimpleNamespace(panels=panels)
            return dict(failed=[name], checks={name: dict(findings=[item])})
        gap = check('species_gap', ['Q'])
        arrow = check('overlap_arrow_bond', ['E'])
        for results in [(gap, arrow), (arrow, gap), (gap, arrow, gap)]:
            self.assertEqual(dr._affected_panels(*results), ['E', 'Q'])

    def test_geometry_boundaries(self):
        import svg_geometry as geom
        from draw_figure import _branch_side
        self.assertEqual(geom.signed_box_gap((0, 0, 2, 2), (1, 1, 4, 4)), -1)
        self.assertEqual(geom.signed_box_gap((0, 0, 1, 1), (1, 0, 4, 1)), 0)
        self.assertEqual(geom.signed_box_gap((0, 0, 1, 1), (4, 5, 6, 6)), 5)
        self.assertTrue(geom.crosses((0, 0), (2, 2), (0, 2), (2, 0)))
        self.assertFalse(geom.crosses((0, 0), (1, 1), (0, 2), (1, 1)))
        self.assertFalse(geom.crosses((0, 0), (1, 0), (.5, -1e-6), (.5, 1e-6), 1e-9))
        self.assertEqual(_branch_side([[1], [0, 2], [1]], 1, 0), {1, 2})
        self.assertEqual(_branch_side([[1, 2], [0, 2], [0, 1]], 1, 0), {0, 1, 2})

    def test_input_cache_isolation(self):
        import stereochemistry
        smiles = '[CH3:1][OH:2]'
        parsed = specutil.parse_smiles(smiles)
        parsed['atoms'][0]['map'] = 8
        parsed['bonds'].clear()
        self.assertEqual(specutil.parse_smiles(smiles)['atoms'][0]['map'], 1)
        self.assertEqual(len(specutil.parse_smiles(smiles)['bonds']), 1)
        stereochemistry._reference_copy(smiles, True).GetAtomWithIdx(0).SetAtomMapNum(8)
        self.assertEqual(stereochemistry.expected('R.a', smiles)[1], ['R.a:1', 'R.a:2'])

    def test_panel_dependencies(self):
        import layout_repair
        mol = dict(id='sub', smiles='[CH3:1][OH:2]')
        raw = load([dict(id=p, species=[mol]) for p in ['R', 'P']])
        lay = layout.Layout(specutil.prepare(raw))
        lay.run()
        def key():
            return layout_repair._seat_key(lay, 'P', {})
        start = key()
        for sid in ['R.sub', 'P.sub']:
            x, y = lay.xy[sid][1]
            lay.xy[sid][1] = (x + 1e-8, y)
            self.assertNotEqual(start, key())
            lay.xy[sid][1] = (x, y)
        lay.number_sizes = {'P': [('P.sub:1', .1, .2)]}
        self.assertNotEqual(start, key())
        lay.number_sizes = {}
        self.assertEqual(start, key())
        lay.sp['P.sub']['graph']['atoms'][0]['charge'] = 1
        self.assertNotEqual(start, key())

    def test_finding_identity(self):
        def result(text, atom, kind='label mismatch'):
            hit = dr.check_rules.Finding(text, atoms=[atom], kind=kind, value=1.049, threshold=1.05)
            self.assertLess(hit.value, hit.threshold)
            return {'checks': {'labels_drawn': {'findings': [hit]}}}
        before = result('old', 'P.a:1')
        self.assertTrue(dr.check_rules.protected_kept(before, result('new', 'P.a:1')))
        self.assertFalse(dr.check_rules.protected_kept(before, result('old', 'P.a:2')))
        self.assertFalse(dr.check_rules.protected_kept(before, result('old', 'P.a:1', 'missing')))

    def test_layout_independent_of_message(self):
        cr = dr.check_rules
        f = SimpleNamespace(curved=[], atoms={'P.s:1': {}, 'Q.s:2': {}}, resolved={'panels': []})
        for text in ('names old message', 'Q.s:2 is only in the message'):
            label = cr.Finding(text, atoms=['P.s:1'], arrows=[], kind='overlap', texts=['label'])
            hit = cr._named(f, 'overlap_text_text', label)
            self.assertEqual(hit.panels, ('P',))
            result = dict(failed=[hit.check], checks={hit.check: dict(findings=[hit])})
            self.assertEqual(dr._text_hits(result), {'label'})
            self.assertEqual(cr.figure_key(result), cr.figure_key(result, 'P', ()))
            hit.kind = 'names'
            self.assertEqual(dr._text_hits(result), {'label'})

    def test_residue_once_counts_labels_not_notes(self):
        cr = dr.check_rules
        f = SimpleNamespace(atoms={'C.tyr:31': {'kind': 'residue', 'label': 'Tyr145', 'el': 'C'}, 'C.tyr:32': {'kind': 'atom', 'el': 'C'}},
                            nbrs={'C.tyr:31': ['C.tyr:32']}, bonds=[])
        def found(*texts):
            f.resolved = {'panels': [{'id': 'C', 'texts': list(texts)}]}
            return cr.det_residue_once(f)
        self.assertEqual(found({'text': 'Proposed Tyr145 regeneration by H^{+} release to bulk', 'xy': [0, 14]}), [])
        self.assertEqual(found({'text': 'Tyr145', 'near': 'C.tyr:32'}),
                         ['panel C: residue Tyr145 is shown 2 times (C.tyr); show it once'])

    def test_panel_neighbors_against_all_pairs(self):
        import itertools
        def trial(a, b):
            return (dict(choice={'A': a, 'B': b}, extra={}),)
        one, two = trial(1, 1), trial(2, 2)
        chosen = {'A': one, 'B': two}
        tried = [one[0], two[0], dr._panel_settings(chosen)]
        ranked = {'A': [one, two], 'B': [two, one]}
        # Both individual swaps have been tried. The fourth combination is
        # the only one solving the interaction in this synthetic example.
        missing = list(dr._panel_neighbors(chosen, ranked, ['B', 'A'], tried))
        self.assertEqual(missing, [trial(2, 1)[0]])
        self.assertFalse(list(dr._panel_neighbors(chosen, ranked, ['A'], tried)))
        self.assertFalse(list(dr._panel_neighbors(chosen, ranked, ['B', 'A'], tried + missing)))
        all_pairs = [trial(a, b)[0] for a, b in itertools.product((1, 2), repeat=2)]
        self.assertCountEqual(tried + missing, all_pairs)
        self.assertEqual(len(tried + missing), 4)

        current = dict(ok=False, failed=['labels_drawn'], checks={'labels_drawn': dict(findings=['missing'])})
        ok = dict(ok=True, failed=[], checks={'labels_drawn': dict(findings=[])})
        fig = SimpleNamespace(name='x')
        search = dr._Search(None, fig, {}, {}, lambda o: o)
        search.remaining = 1
        deferred = [(s, {}) for s in missing + [trial(3, 2)[0]]]
        def resolve(spec):
            return dict(panels=[], which=spec['_choice'])
        def score(batch):
            self.assertEqual(len(batch), 1)
            return [(fig, ok if r['which'] == {'A': 2, 'B': 1} else current, None) for r, opt in batch]
        with mock.patch.object(specutil, 'resolve', side_effect=resolve) as build, mock.patch.object(search, 'score', side_effect=score):
            def check(result):
                return dr._alternate_panels({}, search, deferred, fig, result, None, [])
            self.assertIsNone(check(ok))
            self.assertTrue(check(current)[1]['ok'])
            search.remaining = 0
            self.assertIsNone(check(current))
            build.assert_called_once()

    def test_equal_rank_and_reversed_proposals(self):
        current = dict(failed=['labels_drawn'], checks={'labels_drawn': dict(findings=['missing'])})
        ok = dict(failed=[], checks={'labels_drawn': dict(findings=[])})
        search = dr._Search(None, SimpleNamespace(name='x'), {}, {}, lambda o: o)
        jobs = [({'panels': [{'atoms': [dict(ref='P.a:1', x=x, y=0)]}]}, {}) for x in (1, 2, 3)]
        def all_measured(batch):
            return [(r, ok, None) for r, opt in batch]
        with mock.patch.object(search, 'score', side_effect=all_measured):
            for order in (jobs, list(reversed(jobs))):
                best = search.improve(order, None, current, None, 'test')
                self.assertEqual(best[2], jobs[0])
                tie = search.improve(order, None, ok, jobs[-1], 'test')
                self.assertEqual(tie[2], jobs[-1])

    def test_seed_and_limits_survive_readback(self):
        r = {'panels': [], 'notes': ['original']}
        fig = SimpleNamespace(name='test', resolved=r)
        search = dr._Search(None, fig, {}, {}, lambda o: o)
        cached = fig, {}, None
        key = search.key((r, {}))
        search.cache[key] = cached
        search.remaining, search.room_left = 1, 0
        search.remember((r, {'repairCharges': True}), {}, ['alternate'])
        search.reset_counts({}, (r, {}))
        search.remember((r, {}), {}, ['already exported'])
        self.assertEqual(len(search.history), 1)
        self.assertIs(search.score([(dict(r, notes=[]), {})])[0], cached)
        self.assertEqual((search.left, search.room_left), (1, 0))
        self.assertTrue(search.history[0][0][1]['repairCharges'])
        self.assertNotEqual(key, search.key((r, {'repairCharges': True})))
        self.assertNotEqual(key, search.key((dict(r, style={'font': 'Arial'}), {})))

    def test_coupled_spacing_preserves_graph_and_explicit_poses(self):
        species = dict(id='s', smiles='[CH3:1][CH2:2][CH2:3][CH3:4]', show=[1, 2, 3, 4])
        def jobs(extra):
            spec = specutil.prepare(load([dict(id='A', species=[dict(species, **extra)])], numbers={'2': '2'}))
            before = specutil.resolve(spec)
            copy_before = copy.deepcopy(before)
            fig = dr.check_rules.Figure(before, {}, {}, None)
            checks = {k: {'findings': [SimpleNamespace(atoms=('A.s:2', 'A.s:3'))]}
                      for k in ('number_place', 'overlap_text_text', 'overlap_charge')}
            result = dict(failed=list(checks), checks=checks)
            found = list(dr._coupled_layouts(spec, fig, result))
            self.assertEqual(before, copy_before)
            for r, _ in found:
                self.assertEqual(before['stereo_sources'], r['stereo_sources'])
                self.assertEqual(before['panels'][0]['bonds'], r['panels'][0]['bonds'])
                self.assertEqual([a['number'] for a in r['panels'][0]['atoms']], [None, '2', None, None])
            return found
        self.assertTrue(jobs({}))
        self.assertFalse(jobs({'xy': {'1': [0, 0], '2': [1, 0]}}))

    def test_pivot_only_on_existing_bonds(self):
        atom = dict(kind='atom', refs=['P.a:1'])
        bond = dict(kind='bond', refs=['P.a:1', 'P.a:2'])
        other = dict(kind='bond', refs=['P.a:1', 'P.a:3'])
        forming = dict(kind='gap', refs=['P.a:1', 'P.b:1'])
        def pivot(a, b):
            fig = SimpleNamespace(curved=[{'id': 'x', 'from': a, 'to': b}])
            return dr.check_rules._arrow_pivot(fig, 'x')
        for a, b in [(atom, bond), (bond, atom), (bond, other)]:
            self.assertEqual(pivot(a, b), 'P.a:1')
        for a in (atom, bond):
            self.assertIsNone(pivot(a, forming))

    def test_local_arrow_at_a_bond_or_label(self):
        arrows = [dict(id=k, **{'from': dict(kind='atom', refs=[a]), 'to': dict(kind='bond', refs=[a, b])})
                  for k, a, b in [('A', 'O', 'C'), ('B', 'N', 'C'), ('C', 'X', 'Y')]]
        fig = SimpleNamespace(resolved={'panels': [dict(curved=arrows)]})
        for kind in ('overlap_arrow_bond', 'overlap_arrow_text'):
            hit = dr.check_rules.Finding('touch', arrows=['A'])
            result = dict(checks={kind: dict(findings=[hit])})
            self.assertEqual(dr._local_arrows(fig, result), ['A', 'B'])
            self.assertEqual(dr._crowded_arrows(result), {'A'})
            self.assertFalse(dr._local_arrows(fig, dict(checks={})))
        close = dr.check_rules.Finding('near hashed bond', arrows=['A'], kind='bond', warning=True)
        self.assertEqual(dr._local_arrows(fig, dict(checks={'arrows_clear': dict(warnings=[close])})), ['A', 'B'])

    def test_ratio_by_arrow(self):
        def hooks(key, r):
            return dict(compactArrows=[key], stretchArrows=dict(ids=[key], ratio=r))
        for ratio in dr.STRETCH_RATIOS:
            merged = dr._merge_hooks(hooks('A', 1.2), hooks('B', ratio))
            self.assertEqual(merged['stretchArrows']['ratios'], {'A': 1.2, 'B': ratio})

    def test_repeated_number_placement(self):
        a, b = 'A.m', 'B.m'
        spec = dict(species_by_id={sid: dict(key='m', rotate=0) for sid in (a, b)})
        rows = [dict(ref=sid + ':7', margin_pt=-1.) for sid in (a, b)]
        result = dict(failed=['number_place'], tables=dict(numbers=rows))
        with mock.patch.object(specutil, 'resolve', side_effect=lambda s: s['species_by_id']):
            trials = list(dr._number_frames(spec, result))
            self.assertEqual([s[a]['rotate'] for s, _ in trials], [0, 180])
            self.assertTrue(all(s[k]['independent'] for s, _ in trials for k in (a, b)))
            self.assertNotIn('independent', spec['species_by_id'][a])
            rows[1]['ref'] = b + ':8'
            self.assertFalse(list(dr._number_frames(spec, result)))
            rows[1]['ref'] = b + ':7'
            spec['species_by_id'][b]['rotate'] = 30
            self.assertFalse(list(dr._number_frames(spec, result)))

    def test_numbers_blocked_by_neighbors(self):
        refs = ['P.m:1', 'Q.m:1']
        panels, saved, pieces, marks = [], [], {}, []
        for ref in refs:
            peer = ref[:-1] + '2'
            panels.append(dict(atoms=[dict(ref=ref), dict(ref=peer)], bonds=[dict(a=ref, b=peer)]))
            saved.append(dict(ref=peer, align='above', h=1))
            pieces[peer] = [dict(text='C', box=(0, 8, 1, 10)), dict(text='H', box=(0, 3, 1, 5))]
            marks.append(dict(ref=ref, box=(0, 0, 1, 1)))
        fig = SimpleNamespace(report=dict(numbers=marks, pieces=pieces), saved=dict(atoms=saved),
                              resolved=dict(panels=panels))
        failures = dict(failed=['number_place'], tables=dict(numbers=[dict(ref=r, margin_pt=-1) for r in refs]))
        jobs = dr._number_owner_jobs(fig, failures)
        self.assertLessEqual(len(jobs), dr.SECOND_SIZE)
        for p in range(2):
            self.assertTrue(any(v['panels'][p]['atoms'][1].get('native_align') == 'below'
                                and o['stretchAt']['refs'] == refs for v, o in jobs))
            self.assertNotIn('native_align', panels[p]['atoms'][1])

    def test_imine_geometry_for_blocked_hydrogen_bonds(self):
        from molecule_layout import Mol
        for mark in ('', '/', '\\'):
            smiles = '[CH3:1]' + ('/' if mark else '') + '[CH:2]=[N:3]' + mark + '[H:4]'
            sp = load([dict(id='R', species=[dict(id='s', smiles=smiles)])])['species'][0]
            mol = Mol(sp)
            self.assertEqual(settle._free_imine(mol, mol.idx[3], mol.idx[2]), not mark)

    def test_blocked_shared_hydrogen_bond(self):
        import layout_repair as repair
        from rules import Finding
        pair = ('P.a:1', 'P.b:2')
        hit = Finding('crossing', kind='hbond crosses', hbonds=(pair,), atoms=(*pair, 'P.b:3', 'P.b:4'))
        result = dict(checks=dict(bond_crossing=dict(findings=[hit])))
        sp = dict(xy={}, intra_hbonds=[(5, 2)])
        spec = dict(species_by_id={'P.b': sp})
        self.assertEqual(list(repair.blocked_contacts(spec, result)), ['P.b'])
        sp['xy'] = {2: (0, 0)}
        self.assertEqual(list(repair.blocked_contacts(spec, result)), [])
        sp.update(xy={}, intra_hbonds=[(5, 6)])
        self.assertEqual(list(repair.blocked_contacts(spec, result)), [])

    def test_displaced_terminal_coordinates(self):
        import layout_repair as repair
        coords = {'2': [0, 0], '3': [1, 0], '4': [0, 1]}
        sp = dict(id='m', smiles='[OH:1][P:2](=[O:3])([O-:4])[O-:5]', xy={**coords, '5': [-1, 0]})
        spec = load([dict(id='P', species=[sp])])
        placed = {2: (0, 0), 3: (0, 1), 4: (-1, 0), 5: (0, -1)}
        fig = SimpleNamespace(bond_pt=1., xy=lambda ref: placed[int(ref.split(':')[1])])
        def candidates():
            return list(repair.displaced_terminals(spec, fig, ['P']))
        self.assertEqual(candidates(), [])  # a rigid turn preserves the shape
        placed[3] = (1, 0)
        self.assertEqual(candidates(), ['P.m'])
        self.assertEqual(list(repair.displaced_terminals(spec, fig, ['Q'])), [])
        spec['species'][0]['ts'] = True
        self.assertEqual(candidates(), [])
        spec['species'][0]['ts'] = False
        spec['species'][0]['xy'].pop(5)
        self.assertEqual(candidates(), [])  # two links to the rest
        spec['species'][0]['xy'][5] = (-1, 0)
        spec['species'][0]['xy'][1] = (0, -1)
        self.assertEqual(candidates(), [])  # fully specified

    def test_pair_apart_90_at_a_semicircle(self):
        # no two bonds that may carry the stereobonds stand 60 degrees apart, and a lone wedge leaves the other three in
        # a semicircle: the pair 90 degrees apart, its wedge and hash by the configuration
        import math
        import molecule_layout
        turn = lambda p, d: (p[0] + math.cos(math.radians(d)), p[1] + math.sin(math.radians(d)))
        xy = {1: (0, 0), 2: turn((0, 0), 30), 3: turn((0, 0), 90), 4: turn((0, 0), 180), 5: turn((0, 0), 300)}
        xy.update({6: turn(xy[3], 150), 7: turn(xy[3], 30), 9: turn(xy[5], 0)})
        xy[8] = turn(xy[7], 90)
        for hand, styles in (('@', ('hash', 'wedge')), ('@@', ('wedge', 'hash'))):
            smiles = '[C%s:1]([CH3:2])([S+:3]([CH3:6])[CH2:7][CH3:8])([H:4])[CH2:5][F:9]' % hand
            spec = load([dict(id='P', species=[dict(id='m', smiles=smiles)])], expected_stereo={'P.m:3': 'unspecified'})
            mol = layout.Layout(spec).mol['P.m']
            for lone in ('wedge', 'hash'):
                out = molecule_layout.iupac_stereobonds(mol, xy, {frozenset((1, 4)): (lone, (1, 4))})
                self.assertEqual({tuple(sorted(e)): v[0] for e, v in out.items()}, {(1, 2): styles[0], (1, 5): styles[1]})

    def test_given_stereobond_replaces_same_type(self):
        # a hash given at a center where the pair chosen by the scripts has its own hash elsewhere: the given one alone
        def stereo(style):
            sp = dict(id='m', smiles='[C@:1]([CH3:2])([S+:3]([CH3:6])[CH2:7][CH3:8])([H:4])[CH2:5][F:9]', bond_style=style)
            panel = specutil.resolve(load([dict(id='P', species=[sp])], expected_stereo={'P.m:3': 'unspecified'}))['panels'][0]
            return sorted((b['b'], b['style']) for b in panel['bonds'] if b['a'] == 'P.m:1' and b['style'] != 'plain')
        self.assertEqual(stereo({'1-4': 'wedge'}), [('P.m:2', 'hash'), ('P.m:4', 'wedge')])
        self.assertEqual(stereo({'1-4': 'hash'}), [('P.m:4', 'hash')])

    def test_wide_turn_at_stereocenter(self):
        import math
        mol = dict(id='m', smiles='[C@:1]([CH2:2][F:3])([CH2:4][Cl:5])([CH2:6][Br:7])[H:8]', keep_h=[8])
        spec = load([dict(id='P', species=[mol])])
        spec['species'][0]['wide_turns'] = [(1, 2, 8)]
        panel = specutil.resolve(spec)['panels'][0]
        pts = {int(a['ref'].split(':')[-1]): (a['x'], a['y']) for a in panel['atoms']}
        for m in (2, 4, 6, 8):
            self.assertAlmostEqual(math.dist(pts[1], pts[m]), 1., places=3)
        self.assertAlmostEqual(math.dist(pts[2], pts[8]), math.sqrt(3), places=3)
        self.assertIn(0., [x - y for x, y in zip(pts[1], pts[8])])
        self.assertEqual(sorted(b['style'] for b in panel['bonds'] if b['style'] in ('hash', 'wedge')), ['hash', 'wedge'])

    def test_clear_turn_between_bonds(self):
        a = dict(sid='P.m', atom=1, atom2=2)
        b = dict(sid='P.m', atom=2, atom2=3)
        arc = {'id': 'A', 'from': a, 'to': b}
        sp = dict(xy={})
        spec = dict(panels=[dict(arrows=[arc])], species_by_id={'P.m': sp})
        hit = dr.check_rules.Finding('contact', arrows=['A'], exception='own atom')
        report = dict(checks=dict(overlap_arrow_bond=dict(warnings=[hit])))
        self.assertEqual(dr._crossed_turns(spec, report), {'P.m': [(2, 1, 3)]})
        for k in ('xy', 'ts', 'geometry'):
            sp[k] = {2: (0, 0)}
            self.assertFalse(dr._crossed_turns(spec, report))
            sp[k] = {}
        arc['bend'] = .3
        self.assertFalse(dr._crossed_turns(spec, report))

    def test_bond_at_written_hydrogen(self):
        n, c = 'P.m:1', 'P.m:2'
        atoms = {n: dict(ref=n, species='P.m', label='N1', h=1, x=0., y=0.),
                 c: dict(ref=c, species='P.m', label=None, h=2, x=1., y=0.)}
        panel = dict(id='P', atoms=list(atoms.values()), curved=[])
        fig = SimpleNamespace(atoms=atoms, resolved=dict(panels=[panel]), saved={})
        hit = dr.check_rules.Finding('contact', atoms=[n, c])
        checks = {name: dict(findings=[]) for name in dr.PAIR_TARGETS}
        checks['one_label_bonds']['findings'] = [hit]
        result = dict(checks=checks, failed=['one_label_bonds'])
        with mock.patch.object(dr, '_more_crossings', return_value=False):
            self.assertFalse(list(dr._pair_moves(fig, result, {'P.m'})))
            moves = list(dr._pair_moves(fig, result))
        self.assertTrue(moves)
        for res, *_ in moves:
            a, b = res['panels'][0]['atoms']
            self.assertEqual((a['x'], a['y']), (0., 0.))
            self.assertAlmostEqual(b['x'] ** 2 + b['y'] ** 2, 1.)

    def test_parallel_donor_turns_before_translation(self):
        a, b = 'P.m:1', 'P.m:2'
        atoms = {a: dict(ref=a, species='P.m', x=0., y=0.), b: dict(ref=b, species='P.m', x=1., y=0.)}
        arc = {'id': 'A', 'from': dict(kind='atom', refs=[a]), 'to': dict(kind='atom', refs=['P.n:3']), 'electrons': 2}
        panel = dict(id='P', atoms=list(atoms.values()), curved=[arc])
        fig = SimpleNamespace(atoms=atoms, resolved=dict(panels=[panel]), saved={})
        hit = dr.check_rules.Finding('contact', kind='parallel', atoms=[a, b], arrows=['A'])
        checks = {name: dict(findings=[]) for name in dr.PAIR_TARGETS}
        checks['overlap_arrow_bond']['findings'] = [hit]
        result = dict(checks=checks, failed=['overlap_arrow_bond'])
        with mock.patch.object(dr, '_more_crossings', return_value=False):
            res, options, *_ = next(dr._pair_moves(fig, result))
        donor, neighbor = res['panels'][0]['atoms']
        self.assertEqual((donor['x'], donor['y']), (0., 0.))
        self.assertNotEqual(neighbor['y'], 0.)
        previous = (fig.resolved, dict(repairCharges=True))
        self.assertTrue(dr._retain_growth((res, options), previous)[1]['repairCharges'])

    def test_opposing_transfers_use_both_acceptors(self):
        def arc(name, donor, acceptor):
            return {'id': name, 'from': dict(kind='atom', refs=[donor]),
                    'to': dict(kind='gap', refs=[donor, acceptor]), 'electrons': 2}
        a, b, c, d = 'P.x:1', 'P.x:2', 'P.y:3', 'P.y:4'
        arcs = [arc('A', a, d), arc('B', c, b)]
        panel = dict(curved=arcs)
        fig = SimpleNamespace(resolved=dict(panels=[panel]),
                              atoms={r: dict(species=r.split(':')[0]) for r in (a, b, c, d)})
        hit = dr.check_rules.Finding('contact', arrows=['A', 'B'])
        result = dict(checks=dict(overlap_arrow_arrow=dict(findings=[hit])))
        self.assertEqual(list(dr._pair_pivots(fig, result)), [(b, 'A'), (d, 'B')])
        panel['hbonds'] = [[a, c]]
        self.assertFalse(list(dr._pair_pivots(fig, result)))
        panel['hbonds'] = []
        arcs[1] = arc('B', b, c)
        self.assertFalse(list(dr._pair_pivots(fig, result)))

    def test_species_gap_also_reported_as_a_label_collision(self):
        a, b = 'A.zn:1', 'A.water:2'
        atoms = {a: dict(x=0., y=0., species='A.zn'), b: dict(x=1., y=0., species='A.water')}
        panel = dict(id='A', atoms=list(atoms.values()), curved=[])
        fig = SimpleNamespace(svg_text=None, resolved=dict(panels=[panel]), atoms=atoms, bond_pt=14.4,
                              xy=lambda ref: (atoms[ref]['x'], 0.))
        hit = dr.check_rules.Finding('gap', atoms=(a, b), kind='species gap', value=4.76)
        failed = dict(ok=False, failed=['overlap_text_text', 'species_gap'],
                      checks=dict(species_gap=dict(findings=[hit])))
        search = mock.Mock(left=4)
        search.improve.return_value = (fig, dict(ok=True, failed=[], checks={}), None, [])
        with mock.patch.object(dr, '_panel_proposals', return_value=None), \
                mock.patch.object(dr, '_room_round', side_effect=lambda _, f, c, j: (f, c, j, [])):
            dr.optimize_layout(dict(number_of={}), search, fig, failed)
        jobs = search.improve.call_args.args[0]
        self.assertGreater(next(jobs)[0]['panels'][0]['atoms'][1]['x'], 1.)

    def test_spacing_with_anchored_text(self):
        a, b = 'P.left:1', 'P.right:2'
        atoms = {a: dict(x=0., y=0., species='P.left'), b: dict(x=1., y=0., species='P.right')}
        panels = [dict(id='P', atoms=list(atoms.values()), texts=[dict(near=b, x=2., y=0.)])]
        fig = SimpleNamespace(resolved=dict(panels=panels), atoms=atoms, bond_pt=14.4,
                              xy=lambda ref: (atoms[ref]['x'], atoms[ref]['y']))
        finding = SimpleNamespace(kind='species gap', atoms=(a, b), value=7.)
        checks = {'checks': {'species_gap': {'findings': [finding]}}}
        moved, _ = next(dr._separate_products(fig, checks, None))
        p = moved['panels'][0]
        self.assertGreater(p['atoms'][1]['x'], 1.)
        self.assertAlmostEqual(p['texts'][0]['x'] - p['atoms'][1]['x'], 1.)
        self.assertEqual(p['atoms'][0], atoms[a])
        self.assertEqual(panels[0]['texts'][0]['x'], 2.)
        panels[0]['texts'][0].pop('near')
        self.assertEqual(list(dr._separate_products(fig, checks, None)), [])

    def test_charge_between_two_hydrogen_bonds(self):
        a, b, c = 'P.a:1', 'P.b:2', 'P.c:3'
        xy = {a: (0., 0.), b: (2., 1.), c: (2., -1.)}
        atoms = {r: dict(x=x, y=y, species=r[:-2], ref=r) for r, (x, y) in xy.items()}
        panel = dict(id='P', atoms=list(atoms.values()), hbonds=[[a, b], [c, a]])
        circle = dict(ref=a, kind='circle', center=(.6, 0.), outer_d=.5)
        fig = SimpleNamespace(resolved={'panels': [panel]}, atoms=atoms, bond_pt=1.,
                              xy=xy.get, report=dict(charges=[circle]))
        hits = [dr.check_rules.Finding('near', atoms=[a], hbonds=[pair], value=.4) for pair in panel['hbonds']]
        result = dict(checks=dict(overlap_charge=dict(findings=hits)))
        moved, _ = next(dr._separate_products(fig, result, None))
        anchor, upper, lower = moved['panels'][0]['atoms']
        self.assertEqual(anchor, atoms[a])
        self.assertGreater(upper['y'], 1.)
        self.assertLess(lower['y'], -1.)
        fixed, _ = next(dr._separate_products(fig, result, None, {'P.b'}))
        self.assertEqual(fixed['panels'][0]['atoms'][1], atoms[b])
        self.assertLess(fixed['panels'][0]['atoms'][2]['y'], -1.)
        panel['hbonds'].append([b, c])
        self.assertEqual(list(dr._separate_products(fig, result, None)), [])

    def test_label_touching_an_unrelated_hydrogen_bond(self):
        a, b, c = 'P.a:1', 'P.b:2', 'P.c:3'
        fig = SimpleNamespace(atoms={r: dict(species=r[:-2]) for r in (a, b, c)})
        finding = SimpleNamespace(atoms=(a, b, c), hbonds=[(b, c)], value=-.7)
        result = dict(checks=dict(overlap_text_bond=dict(findings=[finding])))
        self.assertEqual(list(dr._spacing_pairs(fig, result)), [(b, a, -.7, None)])
        fig.atoms[a]['species'] = 'P.c'
        self.assertEqual(list(dr._spacing_pairs(fig, result)), [])

    def test_gap_on_opposite_sides_of_a_hydrogen_bond(self):
        refs = ('P.a:1', 'P.a:2', 'P.b:3', 'P.b:4')
        atoms = {r: dict(x=float(i), y=0., species=r[:-2], ref=r) for i, r in enumerate(refs)}
        panel = dict(id='P', atoms=list(atoms.values()), hbonds=[[refs[1], refs[2]]])
        fig = SimpleNamespace(resolved={'panels': [panel]}, atoms=atoms, bond_pt=14.4,
                              xy=lambda ref: (atoms[ref]['x'], 0.))
        hit = SimpleNamespace(kind='species gap', atoms=(refs[0], refs[3]), value=6.9)
        result = dict(checks=dict(species_gap=dict(findings=[hit])))
        with mock.patch.object(dr.check_rules, 'species_ink', return_value=({}, {})), \
                mock.patch.object(dr, '_gap_shifts', return_value=[(.1, 0.)] * len(dr.GAP_MARGINS)):
            moved, _ = next(dr._separate_products(fig, result, None))
        after = moved['panels'][0]
        self.assertEqual(after['hbonds'], panel['hbonds'])
        self.assertEqual([a['x'] for a in after['atoms']], [0., 1., 2.1, 3.1])

    def test_spacing_moves_hydrogen_bond_partners_and_releases_routes(self):
        a, b, c = 'P.a:1', 'P.b:2', 'P.c:3'
        atoms = {r: dict(x=float(i), y=0., species=r[:-2], ref=r) for i, r in enumerate((a, b, c))}
        panel = dict(id='P', atoms=list(atoms.values()), hbonds=[[b, c]], curved=[dict(id='A')])
        fig = SimpleNamespace(resolved={'panels': [panel]}, atoms=atoms, bond_pt=14.4,
                              xy=lambda ref: (atoms[ref]['x'], 0.))
        finding = SimpleNamespace(kind='species gap', atoms=(a, b), value=6.)
        result = {'checks': {'species_gap': {'findings': [finding]}}}
        saved = dict(fixedCurved={'A': {}, 'B': {}}, fixedNumbers={a: {}, 'Q.m:1': {}})
        ink = {r: [(r, SimpleNamespace(bbox=(x, 0., x + 2., 1.)))] for r, x in zip((a, b, c), (0, 8, 15))}
        with mock.patch.object(dr.check_rules, 'species_ink', return_value=({}, ink)):
            v, opt = next(dr._separate_products(fig, result, (fig.resolved, saved)))
            left, middle, right = v['panels'][0]['atoms']
            self.assertGreater(middle['x'], 1.)
            self.assertAlmostEqual(right['x'] - middle['x'], 1.)
            self.assertEqual(left, atoms[a])
            self.assertEqual(set(opt['fixedCurved']), {'B'})
            self.assertEqual(set(opt['fixedNumbers']), {'Q.m:1'})
            self.assertEqual(set(saved['fixedCurved']), {'A', 'B'})
            panel['hbonds'].append([a, c])
            self.assertEqual(list(dr._separate_products(fig, result, None)), [])

    def test_arrow_search_scoped_to_moved_panels(self):
        panels = [dict(id=p, atoms=[dict(ref=p + '.m:1'), dict(ref=p + '.m:2')],
                       bonds=[dict(a=p + '.m:1', b=p + '.m:2')], curved=[dict(id=p + '1')])
                  for p in 'PQR']
        fig = SimpleNamespace(resolved={'panels': panels})
        saved = {'numbers': [dict(ref='Q.m:1')]}
        resolved, options = dr._room_job(fig, saved, [('P.m:1', 'P.m:2', 'P.m:2', 1.1)], {'failed': []})
        jobs, _ = dr._number_variants(fig, saved, resolved, options, {'Q.m:1'})
        self.assertEqual(options['repairArrowIds'], ['P1'])
        self.assertEqual(jobs[0][1]['repairArrowIds'], ['P1', 'Q1'])

    def test_charges_after_branch_motion(self):
        # A hydrogen bond to a remote charged atom changes direction when
        # a branch moves. Its angle is reusable only in untouched panels.
        atoms = [dict(ref='P.m:1'), dict(ref='P.m:2'), dict(ref='P.m:3', charge_angle=240)]
        fig = SimpleNamespace(resolved={'panels': [dict(id='P', atoms=atoms, curved=[]),
                                                   dict(id='Q', atoms=[dict(ref='Q.m:3')], curved=[])]})
        saved = {'atoms': [dict(ref=ref, charge_angle=240) for ref in ('P.m:3', 'Q.m:3')]}
        result, options = dr._room_job(fig, saved, [('P.m:1', 'P.m:2', 'P.m:2', 1.1)], {'failed': ['overlap_charge']})
        self.assertTrue(options['repairCharges'])
        self.assertNotIn('charge_angle', result['panels'][0]['atoms'][2])
        self.assertEqual(result['panels'][1]['atoms'][0]['charge_angle'], 240)
        self.assertEqual(atoms[2]['charge_angle'], 240)

    def test_spacing_measurement_and_choice(self):
        before, a, b = [SimpleNamespace(resolved={'panels': []}) for _ in range(3)]
        ok = dict(ok=True, failed=[], checks={})
        def measure(fig, *args, failing):
            amount = 1. if fig is before else .4 if fig is a else .1
            return {('x', 'y'): dr.ROOM_PT - amount}
        with mock.patch.object(dr, '_room_ink', return_value=([], [])), \
                mock.patch.object(dr, '_room_gaps', side_effect=measure) as gaps:
            for pair in ((a, b), (b, a)):
                results = [(f, ok, None) for f in pair]
                self.assertIs(pair[dr._room_choose(before, ok, results)], b)
            self.assertEqual(gaps.call_count, 3)

    def test_required_spacing_before_whitespace(self):
        a, b, c = 'P.m:1', 'P.m:2', 'P.m:3'
        finding = dr.check_rules.Finding('near', kind='letters near', atoms=[a, b, c])
        result = dict(failed=['overlap_text_bond'], checks=dict(overlap_text_bond=dict(findings=[finding])))
        pairs = [(-8., 'Q.m:1', 'Q.m:2'), (-1., c, a)]
        with mock.patch.object(dr, '_room_options', return_value=(6., [(0., 1., [])])) as options, \
                mock.patch.object(dr, '_room_need', return_value=.5):
            dr._spacing_options(None, result, pairs, set())
            options.assert_called_once_with(None, [pairs[1]], set())
            options.reset_mock()
            dr._spacing_options(None, dict(failed=[]), pairs, set())
            options.assert_called_once_with(None, pairs, set())

    def test_clearance_bends_keep_the_endpoints(self):
        arc = dict(id='A', bend=-.45, **{'from': [1., 2.], 'to': [4., 6.]})
        fig = SimpleNamespace(bond_pt=14.4, curved=[dict(id='A', electrons=2)], saved=dict(curved=[arc]))
        warning = SimpleNamespace(kind='bond', arrows=['A'], threshold=.504)
        result = dict(checks=dict(arrows_clear=dict(warnings=[warning])))
        def candidates():
            return [opt['fixedCurved']['A'] for _, opt in dr._bend_jobs(fig, result, ({}, {}))]
        left, right = candidates()
        for changed, sign in [(left, -1), (right, 1)]:
            self.assertEqual(changed['from'], [1., -2.])
            self.assertEqual(changed['to'], [4., -6.])
            self.assertAlmostEqual((changed['bend'] - arc['bend']) * 5 * fig.bond_pt, sign * warning.threshold / 2)
        warning.kind, warning.arrows = 'arrow', ['A', 'B']
        fig.curved.append(dict(id='B', electrons=2))
        left, right = candidates()
        for changed, sign in [(left, -1), (right, 1)]:
            self.assertAlmostEqual((changed['bend'] - arc['bend']) * 5 * fig.bond_pt, sign * warning.threshold)
        fig.curved[-1]['bend'] = .3
        self.assertEqual(candidates(), [])
        warning.kind, warning.arrows = 'bond', ['A']
        for overrides in [dict(bend=.45), dict(electrons=1)]:
            fig.curved = [dict(id='A', **overrides)]
            self.assertEqual(candidates(), [])

    def test_close_fishhooks_keep_both_tips_and_their_sources(self):
        target = dict(kind='gap', refs=['br', 'c'])
        arrows = [dict(id='A', electrons=1, to=target),
                  dict(id='B', electrons=1, to=dict(kind='gap', refs=['c', 'br']))]
        saved = [dict(id=k, bend=b, **{'from': [x, 2.], 'to': [t, 3.]})
                 for k, b, x, t in [('A', -.6, 1., 3.), ('B', .38, 5., 3.1)]]
        unrelated = dict(saved[0], id='C')
        fig = SimpleNamespace(curved=arrows, saved=dict(curved=saved + [unrelated]))
        warnings = [SimpleNamespace(kind='arrow', arrows=ids) for ids in [('A', 'B'), ('B', 'A')]]
        result = dict(checks=dict(arrows_clear=dict(warnings=warnings)))
        def proposals():
            return [opt['fixedCurved'] for _, opt in dr._bend_jobs(fig, result, ({}, {}))]
        choices = proposals()
        self.assertEqual([(p['A']['bend'], p['B']['bend']) for p in choices],
                         [(-.18, .38), (-.3, .38), (-.6, .18), (-.6, .3)])
        for choice in choices:
            self.assertEqual(set(choice), {'A', 'B'})
            for old in saved:
                for key in ['from', 'to']:
                    x, y = old[key]
                    self.assertEqual(choice[old['id']][key], [x, -y])
        for override in [dict(bend=-.6), dict(electrons=2), dict(to=dict(kind='gap', refs=['br', 'x']))]:
            fig.curved = [dict(arrows[0], **override), arrows[1]]
            self.assertEqual(proposals(), [])
        fig.curved = arrows
        warnings.clear()
        self.assertEqual(proposals(), [])

    def test_warnings_from_optional_spacing(self):
        before = {'checks': {'chain_angle': {'warnings': ['angle']}}}
        after = {'checks': {'label_bonds': {'warnings': ['overlong']}}}
        self.assertTrue(dr._added_warnings(before, after))
        self.assertFalse(dr._added_warnings(before, before))
        self.assertFalse(dr._added_warnings(after, {'checks': {'label_bonds': {}}}))

    def test_charge_search_after_multiple_layout_changes(self):
        # Tighter spacing in one panel must not discard the finer charge
        # search used in a different panel before the next branch move.
        start = ({}, {'repairCharges': True, 'fixedNumbers': {'P.m:1': 1}})
        change = ({}, {'repairCharges': False, 'stretchBonds': [{'ratio': 1.2}]})
        first = dr._retain_growth(change, start)
        second = dr._retain_growth(({}, {}), first)
        self.assertTrue(second[1]['repairCharges'])
        self.assertNotIn('fixedNumbers', second[1])
        self.assertFalse(change[1]['repairCharges'])
        self.assertFalse(dr._retain_growth(change, None)[1]['repairCharges'])

    def test_priority_at_a_shared_bond(self):
        panel = dict(curved=[{'id': key} for key in ('local', 'transfer', 'end')])
        other = dict(curved=[{'id': 'other'}])
        fig = SimpleNamespace(resolved=dict(panels=[panel, other]), saved={})
        for side in ('start', 'end'):
            finding = dr.check_rules.Finding('off middle', kind=side + ' off middle', arrows=['transfer'])
            result = dict(failed=['arrows_ends'], checks=dict(arrows_ends=dict(findings=[finding])))
            (job, options), = dr._placement_jobs(fig, result)
            self.assertEqual([c['id'] for c in job['panels'][0]['curved']], ['transfer', 'local', 'end'])
            self.assertEqual(options['repairArrowIds'], ['end', 'local', 'transfer'])
            self.assertEqual(job['panels'][1], other)
            self.assertEqual(panel['curved'][0]['id'], 'local')

    def test_unchanged_routes_during_hook_placement(self):
        a = dict(id='A', **{'from': (1., 2.), 'to': (3., 4.)})
        panels = [dict(curved=[a]), dict(curved=[dict(a, id='B')])]
        fig = SimpleNamespace(resolved=dict(panels=panels), saved=dict(curved=[a, dict(a, id='B')]))
        search = mock.Mock()
        search.score.return_value = []
        with mock.patch.object(dr, '_choose', return_value=None):
            dr._hook_round(search, fig, {}, None, ['A'])
        for _, options in search.score.call_args[0][0]:
            self.assertEqual(set(options['fixedCurved']), {'B'})

    def test_hydrogen_folded_into_a_numbered_label(self):
        atom = dict(ref='A.n:1', h=0, align='left')
        saved = dict(atoms=[atom])
        for count, expected in ((0, []), (1, ['right', 'above', 'below'])):
            resolved = dict(panels=[dict(atoms=[dict(atom, display_h=count)])])
            choices = dr._label_directions(saved, {'A.n:1'}, resolved)
            self.assertEqual([side for _, side in choices], expected)

    def test_arrow_end_label_directions(self):
        a = dict(ref='P.m:1', h=1, align='left')
        saved = {'atoms': [a, dict(a, ref='P.m:2')]}
        fig = SimpleNamespace(resolved={'panels': [dict(atoms=[dict(a)])]}, saved=saved)
        finding = SimpleNamespace(atoms=['P.m:1'], kind='head past atom')
        result = dict(failed=['arrows_ends'], checks={'arrows_ends': dict(findings=[finding])})
        jobs = list(dr._placement_jobs(fig, result))
        self.assertEqual({r['panels'][0]['atoms'][0]['native_align'] for r, _ in jobs}, {'right', 'above', 'below'})
        self.assertNotIn('native_align', fig.resolved['panels'][0]['atoms'][0])

    def test_cache_and_budget(self):
        stats = {}
        search = dr._Search(None, SimpleNamespace(name='test'), {}, stats, lambda o: o)
        jobs = [({'panels': [{'atoms': [dict(ref='A.a:1', x=i, y=0)], 'bonds': []}]}, {}) for i in range(50)]
        with mock.patch.object(octet_draw, 'score', side_effect=lambda batch, *a, **k: [{'reload': {}}] * len(batch)), \
                mock.patch.object(dr.check_rules, 'scored_figure', side_effect=lambda *a: SimpleNamespace()), \
                mock.patch.object(dr.check_rules, 'run_checks', return_value={}):
            a, b = search.score([jobs[0], (dict(jobs[0][0], notes=['another path']), {})])
            self.assertIs(a, b)
            found = search.score(list(reversed(jobs)) + [jobs[0]])
            self.assertEqual([i for i, (f, _, _) in enumerate(reversed(found[:-1])) if f is not None],
                             list(range(dr.MAX_RETRY_DRAWS)))
            self.assertEqual(sum(1 for f, _, _ in found[:-1] if f is not None), dr.MAX_RETRY_DRAWS)
            self.assertIs(found[-1], a)
            self.assertEqual(search.left, 0)
            search.room = True
            self.assertEqual(sum(f is not None for f, _, _ in search.score(jobs[30:])), dr.ROOM_DRAWS)
            self.assertEqual(stats['draws'], 40)
            self.assertEqual(stats['duplicates'], 3)
            search.room = False
            self.assertEqual(search.left, 0)

    def test_reopened_ring_after_spent_search(self):
        # the layout search spends the whole allowance and an external hydrogen bond still crosses the folded molecule:
        # reopening its ring is still drawn
        import layout_repair as repair
        crossing = dict(ok=False, failed=['bond_crossing'], checks={'bond_crossing': dict(findings=[])})
        seen = []
        def spend(spec, search, fig, start):
            search.remaining = 0
            search.history.append((({}, {}), crossing, []))
            return search, []
        with mock.patch.object(octet_draw, 'score', return_value=[{'reload': {}}]), \
                mock.patch.object(dr.check_rules, 'scored_figure', return_value=SimpleNamespace(name='test')), \
                mock.patch.object(dr.check_rules, 'run_checks', return_value=crossing), \
                mock.patch.object(dr, 'optimize_layout', side_effect=spend), \
                mock.patch.object(dr, '_crossed_turns', return_value=None), \
                mock.patch.object(dr, '_affected_panels', return_value=set()), \
                mock.patch.object(repair, 'displaced_terminals', return_value=[]), \
                mock.patch.object(repair, 'blocked_contacts', return_value=['P.b']), \
                mock.patch.object(dr, '_alternate_shape', side_effect=lambda spec, search, start, **k: seen.append(
                    (k.get('blocked'), search.left))):
            dr._plan_layout({}, {}, None, {}, lambda o: o, {})
        self.assertEqual(seen[-1], (['P.b'], dr.OPEN_DRAWS))

    def test_degenerate_and_transient_candidates(self):
        search = dr._Search(None, SimpleNamespace(name='test'), {}, {}, lambda o: o)
        atoms = [dict(ref=k, x=0, y=0) for k in ('x', 'y')]
        invalid = dict(panels=[dict(atoms=atoms, bonds=[dict(a='x', b='y')])]), {}
        valid = dict(panels=[]), {}
        with mock.patch.object(octet_draw, 'score', side_effect=[[OSError('no reply')], [{'reload': {}}]]) as score, \
                mock.patch.object(dr.check_rules, 'scored_figure', return_value=SimpleNamespace()), \
                mock.patch.object(dr.check_rules, 'run_checks', return_value={}):
            first, other = search.score([invalid, valid])
            self.assertIn('zero-length bond', first[-1])
            self.assertIn('no reply', other[-1])
            self.assertIsNotNone(search.score([valid])[0][0])
            self.assertEqual(score.call_count, 2)
            self.assertEqual(search.remaining, dr.MAX_RETRY_DRAWS - 2)

    def test_rejected_export(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            for name in dr.OUTPUTS:
                (out / name).write_text('{"resolved":{}}', encoding='utf-8')
            good = dict(ok=True, failed=[], checks={})
            bad = dict(ok=False, failed=['cdxml'], checks={})
            old = SimpleNamespace(name='test', resolved={})
            search = dr._Search(out, old, {}, {}, lambda o: o)
            search.remember(({}, {}), good, ['choice'])
            def draw(resolved, dest, **opts):
                for name in dr.OUTPUTS:
                    (dest / name).write_text('rejected', encoding='utf-8')
            with mock.patch.object(dr.check_rules, 'load_figure', return_value=SimpleNamespace()), \
                    mock.patch.object(dr.check_rules, 'run_checks', return_value=bad):
                fig, checked, notes = dr._export_choice(search, old, good, draw, [])
            self.assertIs(fig, old)
            self.assertIs(checked, good)
            self.assertIn('cdxml', notes[0])
            # The initial export fixed a collision, but still had a misplaced arrow.
            # An older candidate must not reintroduce the collision on retry.
            initial = dict(ok=False, failed=['arrows_ends'], checks={})
            stale = dict(ok=False, failed=['arrows_ends', 'overlap_text_text'], checks={})
            search.history.clear()
            search.remember(({}, {}), stale, ['earlier layout'])
            with mock.patch.object(dr.check_rules, 'load_figure', return_value=SimpleNamespace()), \
                    mock.patch.object(dr.check_rules, 'run_checks', return_value=stale):
                fig, checked, notes = dr._export_choice(search, old, initial, draw, [])
            self.assertIs(fig, old)
            self.assertIs(checked, initial)
            self.assertIn('overlap_text_text', notes[0])
            self.assertEqual((out / 'figure.cdxml').read_text(), '{"resolved":{}}')


class Resources(unittest.TestCase):
    def test_bundle(self):
        package = Path(octet_draw.__file__).parent
        record = json.loads((package / 'dist' / 'octet-adapter.json').read_bytes())
        for file, key in ((package / 'adapter.ts', 'adapter_sha256'),
                          (package / 'dist' / record['page'], 'page_sha256')):
            self.assertEqual(hashlib.sha256(file.read_bytes().replace(b'\r\n', b'\n')).hexdigest(), record[key])

    def test_invalid_input_preserves_previous_set(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            for name in dr.OUTPUTS:
                (out / name).write_bytes(b'previous')
            orphan = out / '.draw-work-interrupted'
            orphan.mkdir()
            (orphan / '.owner').write_bytes(orphan.name.encode())
            messages = []
            code, _ = dr.run(out / 'missing.json', out, log=messages.append)
            self.assertEqual(code, 2)
            self.assertFalse(orphan.exists())
            self.assertIn('previous output', messages[-1])
            self.assertTrue(all((out / name).read_bytes() == b'previous' for name in dr.OUTPUTS))

    def test_measurement_rejects_rendered_candidates(self):
        import octet_run
        with tempfile.TemporaryDirectory() as tmp, mock.patch.object(octet_run, '_adapter_page') as open_page:
            path = Path(tmp) / 'metrics.json'
            req = dict(html='adapter', out=str(path), jobs=[{}])
            page = open_page.return_value
            browser = SimpleNamespace(version='test')
            for key in ('svg', 'cdxml', 'oct'):
                page.evaluate.return_value = [{'geometry': [], key: 'unexpected file'}]
                with self.assertRaisesRegex(ValueError, 'returned a drawing'):
                    octet_run.score_jobs(browser, req)
                self.assertFalse(path.exists())
            page.evaluate.return_value = [dict(geometry=[], report={}, reload={}, prepared={})]
            octet_run.score_jobs(browser, req)
            self.assertEqual(set(json.loads(path.read_bytes())[0]), {'geometry', 'report', 'reload', 'prepared'})
            self.assertEqual(open_page.call_args[0][2], 'measureLayouts')

    def test_adapter_page_load(self):
        import octet_run
        api = SimpleNamespace(TimeoutError=TimeoutError)
        html = Path(__file__).resolve()
        with mock.patch.dict(sys.modules, {'playwright.sync_api': api}):
            for entry in ('measureLayouts', 'drawFigure', 'readCdxml'):
                for step in ('goto', 'wait_for_function'):
                    browser, first, second = mock.Mock(), mock.Mock(), mock.Mock()
                    browser.new_page.side_effect = [first, second]
                    getattr(first, step).side_effect = TimeoutError()
                    self.assertIs(octet_run._adapter_page(browser, html, entry, []), second)
                    first.close.assert_called_once()
                    first.evaluate.assert_not_called()
                    second.close.assert_not_called()
            for error, attempts in ((TimeoutError, 2), (ValueError, 1)):
                browser = mock.Mock()
                page = browser.new_page.return_value
                page.goto.side_effect = error()
                with self.assertRaises(error):
                    octet_run._adapter_page(browser, html, 'measureLayouts', [])
                self.assertEqual(page.close.call_count, attempts)

    def test_bad_browser_response(self):
        for line in ('{"ok":false}', '', 'invalid'):
            key = ('test', 'test')
            s = octet_draw._Session.__new__(octet_draw._Session)
            s.proc = mock.Mock(stdin=io.StringIO(), stdout=io.StringIO(line))
            s.err = io.StringIO()
            octet_draw._IDLE[key] = [s]
            with self.assertRaises((octet_draw.OctetError, ValueError)):
                octet_draw._ask(*key, {})
            self.assertFalse(octet_draw._IDLE.pop(key))
            self.assertTrue(s.proc.stdin.closed and s.proc.stdout.closed and s.err.closed)
            s.proc.wait.assert_called_once()

    def test_interrupted_publication(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            stage = out / '.draw-ready'
            stage.mkdir()
            for n in dr.OUTPUTS:
                (out / n).write_bytes(b'old')
                (stage / n).write_bytes(b'new')
            replace = dr.os.replace
            def interrupt(a, b):
                if a.name == 'figure.svg':
                    raise InterruptedError()
                replace(a, b)
            with mock.patch.object(dr.os, 'replace', side_effect=interrupt), self.assertRaises(InterruptedError):
                dr._publish(out)
            self.assertFalse((out / '.state.json').exists())
            self.assertFalse(any(n.read_bytes() == b'old' for n in out.iterdir() if n.is_file()))
            dr._publish(out)
            self.assertFalse(stage.exists())
            self.assertTrue(all((out / n).read_bytes() == b'new' for n in dr.OUTPUTS))


if __name__ == '__main__':
    unittest.main()
