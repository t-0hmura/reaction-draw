"""Test that the layout keeps the input's geometry: the E/Z the SMILES specifies survives the folds toward an
intramolecular hydrogen bond (the shortest case and twenty chains H-O-(CH2)a-CH=CH-(CH2)b-O-, E and Z) and the
repair moves; bonded atoms given one point are an input error; a free "+" stays one pair however often the same
input is laid out; and a pair of fishhooks aims at the middle of the bond they form, a pair at its receiving atom.

Usage: python tests/test_geometry.py
"""
import json
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'skills' / 'reaction-draw' / 'scripts'))
import layout  # noqa: E402
import molecule_layout  # noqa: E402
import layout_repair  # noqa: E402
import settle  # noqa: E402
import specutil  # noqa: E402
import stereochemistry  # noqa: E402

CHAINS = [(1, 1), (2, 1), (2, 2), (3, 2), (3, 3), (4, 3), (4, 4), (1, 3), (2, 4), (5, 2)]


def load(data):
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / 'spec.json'
        path.write_text(json.dumps(dict(data, format=2)), encoding='utf-8')
        return specutil.load_spec(path)


def one(smiles, hbonds=(), **species):
    return {'name': 'geometry', 'panels': [{'id': 'P', 'species': [dict(species, id='m', smiles=smiles)],
                                             'arrows': [], 'hbonds': [list(h) for h in hbonds]}]}


def chain(a, b, z):
    """H-O-(CH2)a-CH=CH-(CH2)b-O- with its double bond, the hydrogen bond and the E/Z the SMILES writes."""
    parts, n = ['[H:1][O:2]'] + ['[CH2:%d]' % k for k in range(3, 3 + a)], 3 + a
    parts += ['/[CH:%d]=[CH:%d]%s' % (n, n + 1, '\\' if z else '/')] + ['[CH2:%d]' % k for k in range(n + 2, n + 2 + b)]
    end = n + 2 + b
    return ''.join(parts) + '[O-:%d]' % end, (n, n + 1), ('m:1', 'm:%d' % end), 'Z' if z else 'E'


def drawn_ez(smiles, pair, hbond):
    """The CIP label the SMILES gives the bond, and the one read off the resolved figure's coordinates alone."""
    (_, want), _, _ = stereochemistry.expected('P.m', smiles)
    resolved = specutil.resolve(load(one(smiles, [hbond])))
    atoms = {a['ref']: a for p in resolved['panels'] for a in p['atoms'] if a.get('kind') != 'center'}
    bonds = [b for p in resolved['panels'] for b in p['bonds']]
    key = tuple(sorted('P.m:%d' % k for k in pair))
    _, got = stereochemistry.perceived(atoms, bonds)
    assert not stereochemistry.compare(resolved, atoms, bonds, 'test'), smiles
    return want[key], got.get(key)


def test_inherited_alkene_with_mapped_hydrogens():
    # After elimination, a hidden H and a methyl group can inherit the same side of the new double bond.
    inherited = {1: (0, 0), 2: (.5, -.866), 3: (1.5, -.866), 6: (0, -1.732), 9: (.5, .866),
                 11: (-1, 0), 10: (-1, 1), 13: (-1.866, .5)}
    for slash in ('/', '\\'):
        sm = '[H:6][C:2](=[O:3])/[C:1]([H:9])=[C:11]([H:13])' + slash + '[CH3:10]'
        spec = specutil.prepare(load(one(sm)))
        lay = layout.Layout(spec)
        mol = lay.mol['P.m']
        assert layout.ez_wrong(mol, inherited, True)
        assert lay.kept_shape('P.m', inherited) is None
        fitted = lay.keep_ez('P.m', inherited)
        assert not layout.ez_wrong(mol, fitted, True)
        resolved = specutil.resolve(spec)
        panel = resolved['panels'][0]
        for coords, valid in ((fitted, True), (inherited, False)):
            atoms = {}
            for atom in panel['atoms']:
                x, y = coords[int(atom['ref'].split(':')[-1])]
                atoms[atom['ref']] = dict(atom, x=x, y=y)
            issues = stereochemistry.compare(resolved, atoms, panel['bonds'], 'test')
            if valid:
                assert not issues, issues
            else:
                assert any('straddle' in s for s in issues), issues


def test_hbond_chains():
    cases = [('[H:1][O:2]/[CH:3]=[CH:4]/[O-:5]', (3, 4), ('m:1', 'm:5'), 'E')]
    cases += [chain(a, b, z) for a, b in CHAINS for z in (False, True)]
    for smiles, pair, hbond, label in cases:
        assert drawn_ez(smiles, pair, hbond) == (label, label), smiles
    return len(cases)


def test_fold_guard():
    """fold_path keeps the E bond of the shortest case even when only turning it Z brings the H to its acceptor."""
    spec = load(one('[H:1][O:2]/[CH:3]=[CH:4]/[O-:5]'))
    mol = layout.Mol(spec['species_by_id']['P.m'])
    xy = {mol.map[i]: p for i, p in layout.zigzag(mol)[0].items()}
    path = [0, 1, 2, 3, 4]                  # H ... O-, the atoms between the hydrogen bond's ends
    assert not layout.ez_wrong(mol, xy, True)
    span = lambda q: layout.dist(q[1], q[5])
    kept = layout.fold_path(mol, xy, (), path, span, depth=3)
    assert kept is None or not layout.ez_wrong(mol, kept, True)
    # Skipping the expensive part of the score preserves the same fold.
    penalty = lambda q: abs(q[3][0] - q[5][0])
    full = layout.fold_path(mol, xy, (), path, lambda q: span(q) + penalty(q), depth=3)
    assert layout.fold_path(mol, xy, (), path, span, depth=3, penalty=penalty) == full
    real, molecule_layout.ez_wrong = molecule_layout.ez_wrong, lambda *a, **k: set()
    try:
        free = layout.fold_path(mol, xy, (), path, span, depth=3)
    finally:
        molecule_layout.ez_wrong = real
    assert free is not None and layout.ez_wrong(mol, free, True), 'without the check the fold turns the bond'
    flat = dict(xy)
    flat[4] = xy[3]
    assert layout.ez_wrong(mol, flat, True) == {frozenset((2, 3))}, 'a zero-length double bond draws no E/Z'

    # Folding an amide toward a contact must not swing C–N onto C=O.
    spec = load(one('[NH2:1][C:2](=[O:3])[CH3:4]'))
    mol = layout.Mol(spec['species_by_id']['P.m'])
    xy = {1: (-.5, .866), 2: (0., 0.), 3: (-.5, -.866), 4: (1., 0.)}
    path = mol.path(mol.idx[1], mol.idx[4])
    fold = layout.fold_path(mol, xy, {3}, path, lambda q: layout.dist(q[1], xy[3]), depth=1)
    assert not layout.shape_defects(mol, fold or xy)

    # The temporary ring can already have crowded the carbonyl before folding.
    mol.sp['intra_hbonds'] = [(1, 3)]
    start = {mol.idx[m]: q for m, q in xy.items()}
    start[mol.idx[3]] = (.5, .866)
    placed = layout.iupac_positions(mol, start)
    assert all(placed[mol.idx[m]] == xy[m] for m in (1, 2, 4))
    assert not layout.shape_defects(mol, {mol.map[i]: q for i, q in placed.items()})


def test_repair_guard():
    """layout_repair accepts a move that keeps the E/Z and refuses one that turns it (a branch mirrored over C3=C4)."""
    spec = load(one('[CH3:1]/[CH:2]=[CH:3]/[CH2:4][OH:5]'))
    lay = layout.Layout(spec)
    mol = lay.mol['P.m']
    lay.xy = {'P.m': {mol.map[i]: p for i, p in layout.zigzag(mol)[0].items()}}
    xy = lay.xy['P.m']
    original = {'P.m': dict(xy)}
    axis = layout.ang(xy[3][0] - xy[2][0], xy[3][1] - xy[2][1])
    turned = layout_repair._turn(xy, 3, {4, 5}, 0, mirror=True, axis=axis)
    tilted = layout_repair._turn(xy, 4, {5}, 20)
    assert layout.ez_wrong(mol, turned, True) and not layout.ez_wrong(mol, tilted, True)
    assert layout_repair._allowed(lay, 'P.m', tilted, original)
    assert not layout_repair._allowed(lay, 'P.m', turned, original)
    assert not layout_repair._hand_shape_kept(lay, 'P.m', turned, original)
    assert lay.ez_kept('P.m', xy, turned), 'a move may mend a bond'


def test_same_point():
    for ts in (True, False):
        data = one('[CH3:1][NH:2][CH3:3]', xy={'1': [0, 0], '2': [0, 0], '3': [1, 0]}, ts=ts)
        try:
            specutil.resolve(load(data))
        except specutil.SpecError as e:
            assert e.problems == ['P.m: atoms 1 and 2 are bonded but their "xy" are one point; '
                                  'give them places about one bond apart'], e.problems
        else:
            raise AssertionError('bonded atoms at one point laid out')


def test_free_plus():
    """A "+" text between Na+ and Cl- is one plus pair each time the same loaded input is laid out (also after
    another figure, and on arrange again), and the input's own plus list stays as written."""
    ions = {'name': 'plus', 'panels': [{'id': 'P', 'arrows': [], 'texts': [{'text': '+', 'xy': [2, 0]}], 'species': [
        {'id': 'na', 'smiles': '[Na+:1]', 'xy': {'1': [0, 0]}}, {'id': 'cl', 'smiles': '[Cl-:1]', 'xy': {'1': [4, 0]}}]}]}
    spec, other = load(ions), load(one('[CH3:1][OH:2]'))
    plus = lambda out: [(t['text'], round(t['x'], 6), round(t['y'], 6)) for t in out['panels']['P']['texts']]
    first = plus(layout.compute(spec))
    assert len(first) == 1 and first[0][0] == '+'
    layout.compute(other)
    for _ in range(2):
        assert plus(layout.compute(spec)) == first
    assert spec['panels'][0]['plus'] == []
    lay = layout.Layout(spec)
    lay.run()
    assert plus(lay.arrange()) == first


def test_salt_and_radical():
    # Retrying a chain without the temporary hydrogen-bond ring keeps the ion and the specified E/Z.
    salt = one('[H:1][O:2]/[CH:3]=[CH:4]/[O-:5].[Na+:6]', [('m:1', 'm:5')], rotate=1)
    lay = layout.Layout(specutil.prepare(load(salt)))
    lay.run()
    assert set(lay.xy['P.m']) == set(range(1, 7))
    assert not layout.ez_wrong(lay.mol['P.m'], lay.xy['P.m'], True)
    lay = layout.Layout(specutil.prepare(load(one('[CH3:1][NH2+:2]'))))
    lay.run()
    panel = settle.Panel(lay, 'P', list(lay.xy), lay.contacts('P'))
    assert not panel.extras and len(panel.signs) == 1
    sid, m, nbrs, width = panel.signs[0]
    assert (sid, m, nbrs) == ('P.m', 2, [1]) and 0 < width < settle.SIGN_W * panel.height


def arrow_ends(species, arrows):
    spec = load({'name': 'hooks', 'panels': [{'id': 'P', 'species': species, 'arrows': arrows}]})
    results = []
    for data in (spec, specutil.prepare(spec)):
        lay = layout.Layout(data)
        lay.run()
        panel = settle.Panel(lay, 'P', list(lay.xy), lay.contacts('P'))
        chords = [(sorted(a), sorted(b)) for a, b in panel.chords]
        results.append((chords, [tuple(round(c, 6) for c in end) for _, end in lay.arrow_lines('P')]))
    assert results[0] == results[1], results
    return results[0][1]


def test_arrow_lines():
    """Two fishhooks forming the bond between atoms at x = 0 and 2 both aim at x = 1; a pair at its receiver."""
    hooks = arrow_ends([{'id': 'a', 'smiles': '[Br:1]', 'xy': {'1': [0, 0]}}, {'id': 'b', 'smiles': '[Br:2]', 'xy': {'2': [2, 0]}}],
                       [{'id': 'A1', 'from': 'a:1', 'to': ['a:1', 'b:2'], 'electrons': 1},
                        {'id': 'A2', 'from': 'b:2', 'to': ['a:1', 'b:2'], 'electrons': 1}])
    assert hooks == [(1.0, 0.0), (1.0, 0.0)], hooks
    pair = arrow_ends([{'id': 'a', 'smiles': '[OH-:1]', 'xy': {'1': [0, 0]}}, {'id': 'b', 'smiles': '[CH3+:2]', 'xy': {'2': [2, 0]}}],
                      [{'id': 'A1', 'from': 'a:1', 'to': ['a:1', 'b:2']}])
    assert pair == [(2.0, 0.0)], pair


def chair_listings(smiles):
    """(isomer SMILES with maps, ring maps clockwise from an upper atom, axial maps, equatorial maps) for each chair
    conformer RDKit embeds, seen from either face: the substituent positions read in 3D."""
    import math
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers
    out = set()
    for iso in EnumerateStereoisomers(Chem.MolFromSmiles(smiles)):
        for a in iso.GetAtoms():
            a.SetAtomMapNum(a.GetIdx() + 1)
        mh = Chem.AddHs(iso)
        ring = list(mh.GetRingInfo().AtomRings()[0])
        order = [ring[0]]
        while len(order) < 6:
            order.append(next(n.GetIdx() for n in mh.GetAtomWithIdx(order[-1]).GetNeighbors()
                              if n.GetIdx() in ring and n.GetIdx() not in order))
        cids = list(AllChem.EmbedMultipleConfs(mh, 12, randomSeed=7))
        AllChem.MMFFOptimizeMoleculeConfs(mh)
        for cid in cids:
            P = mh.GetConformer(cid).GetPositions()
            c = sum(P[i] for i in order) / 6
            n = [0., 0., 0.]
            for i, j in zip(order, order[1:] + order[:1]):     # the ring normal, counterclockwise order seen from +n
                u0, v0 = P[i] - c, P[j] - c
                n = [n[0] + u0[1] * v0[2] - u0[2] * v0[1], n[1] + u0[2] * v0[0] - u0[0] * v0[2],
                     n[2] + u0[0] * v0[1] - u0[1] * v0[0]]
            size = math.hypot(*n)
            z = [sum((P[i] - c)[k] * n[k] for k in range(3)) / size for i in order]
            if not all(z[i] * z[(i + 1) % 6] < 0 and abs(z[i]) > .15 for i in range(6)):     # a chair
                continue
            for sign in (1, -1):
                up = [s * sign > 0 for s in z]
                # clockwise seen from the face above
                seq = order[::-1] if sign > 0 else order
                seq = seq[[up[order.index(i)] for i in seq].index(True):] + seq[:[up[order.index(i)] for i in seq].index(True)]
                axial, equatorial = [], []
                for a in seq:
                    for nb in mh.GetAtomWithIdx(a).GetNeighbors():
                        j = nb.GetIdx()
                        if j in ring or nb.GetAtomicNum() == 1:
                            continue
                        d = P[j] - P[a]
                        cos = sum(d[k] * n[k] for k in range(3)) / math.dist(P[j], P[a]) / math.hypot(*n)
                        (axial if abs(cos) > .7 else equatorial).append(j + 1)
                out.add((Chem.MolToSmiles(iso), tuple(i + 1 for i in seq), tuple(axial), tuple(equatorial)))
    return sorted(out)


def test_chair_faces():
    """A chair drawn from 3D axial and equatorial positions keeps the SMILES configuration; an equatorial
    substituent moved to the axial position of its ring atom draws another stereoisomer."""
    n = 0
    for base in ('CC1CCCCC1C', 'OC1CCCC(Cl)C1', 'CC1CCCCC1(F)Cl', 'CC1CC(O)CCC1Br'):
        for smiles, ring, axial, equatorial in chair_listings(base):
            for moved in (None, *equatorial[:1]):
                ax = [m for m in axial if moved is None] + ([moved] if moved else [])
                eq = [m for m in equatorial if m != moved]
                if moved:
                    anchor = next(r for r in ring if r in [b.GetOtherAtomIdx(moved - 1) + 1 for b in
                                  __import__('rdkit.Chem', fromlist=['Chem']).MolFromSmiles(smiles).GetAtomWithIdx(moved - 1).GetBonds()])
                    if any(m in axial for m in [b.GetOtherAtomIdx(anchor - 1) + 1 for b in
                           __import__('rdkit.Chem', fromlist=['Chem']).MolFromSmiles(smiles).GetAtomWithIdx(anchor - 1).GetBonds()]):
                        continue
                view = {'kind': 'chair', 'atoms': list(ring), 'axial': ax, 'equatorial': eq}
                try:
                    resolved = specutil.resolve(load(one(smiles, conformation=view)))
                except (ValueError, specutil.SpecError):
                    assert moved, (smiles, view)
                    continue
                atoms = {a['ref']: a for p in resolved['panels'] for a in p['atoms'] if a.get('kind') != 'center'}
                bonds = [b for p in resolved['panels'] for b in p['bonds']]
                assert not any(b.get('style') in ('wedge', 'hash') for b in bonds), (smiles, view)
                found = stereochemistry.compare(resolved, atoms, bonds, 'test')
                assert bool(found) == bool(moved), (smiles, view, found)
                n += 1
    return n


def test_boat_tips():
    """At the two tips of a boat, cis-1,4-dimethylcyclohexane has both methyl groups flagpole or both bowsprit, the
    trans isomer one of each; the other combination draws the other isomer."""
    cis, trans = '[CH3:7][C@H:1]1[CH2:2][CH2:3][C@@H:4]([CH3:8])[CH2:5][CH2:6]1', '[CH3:7][C@H:1]1[CH2:2][CH2:3][C@H:4]([CH3:8])[CH2:5][CH2:6]1'
    n = 0
    for smiles, same in ((cis, True), (trans, False)):
        for axial, equatorial in (([7, 8], []), ([], [7, 8]), ([7], [8]), ([8], [7])):
            view = {'kind': 'boat', 'atoms': [1, 2, 3, 4, 5, 6], 'axial': axial, 'equatorial': equatorial}
            resolved = specutil.resolve(load(one(smiles, conformation=view)))
            atoms = {a['ref']: a for p in resolved['panels'] for a in p['atoms'] if a.get('kind') != 'center'}
            bonds = [b for p in resolved['panels'] for b in p['bonds']]
            found = stereochemistry.compare(resolved, atoms, bonds, 'test')
            assert bool(found) == (same != (len(axial) != 1)), (smiles, view, found)
            n += 1
    return n


def main():
    n = test_hbond_chains()
    test_inherited_alkene_with_mapped_hydrogens()
    test_fold_guard()
    test_repair_guard()
    test_same_point()
    test_free_plus()
    test_salt_and_radical()
    test_arrow_lines()
    chairs = test_chair_faces() + test_boat_tips()
    print('geometry: %d chair and boat drawings, ' % chairs + '%d E/Z chains, inherited E and Z with explicit H, folds, repairs, one-point bonds, free plus, salt, radical sign, arrow ends' % n)


if __name__ == '__main__':
    main()
