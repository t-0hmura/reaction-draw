#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Compare SMILES stereo with saved coordinates and directed wedges, independently of layout.

Atom maps identify corresponding atoms only: they are cleared before priority assignment.
Comparing the drawing with the SMILES, both graphs use a neutral, H-free dummy atom for every
abbreviation/residue stub.  R/S and E/Z of the real molecule (expected_stereo, STEREO lines) expand
the abbreviations in ABBREV_SMILES; a stub of unknown structure is ranked lowest and highest, and a
label that changes between the two depends on it.  CIP labels are computed with rdCIPLabeler, not
legacy mapped-SMILES _CIPCode values.
"""
import functools
import math


def wide_end(ref, far, nbrs, el, ring_atoms):
    """True when a single stereobond from ref (a center with an implicit H and three drawn neighbors) to far leaves the
    implicit H ambiguous: far carries more than two heavy neighbors, unless it is a tert-butyl carbon or a plain ring
    atom of a ring the stereobond leaves (an unsubstituted ring such as phenyl, also when ref is on another ring, as in
    an epoxide: IUPAC 2006 ST-1.2).  The layout picks its stereobond with this rule (layout.iupac_stereobonds) and
    stereo_display checks it.  nbrs(x): the atoms bonded to x; el(x): its element; ring_atoms: the atoms in rings."""
    heavy = [n for n in nbrs(far) if el(n) != 'H']
    tert_butyl = el(far) == 'C' and len(heavy) == 4 and all(len(nbrs(n)) == 1 for n in heavy if n != ref)
    ring_bond, seen, todo = False, {far}, [n for n in heavy if n != ref and n in ring_atoms] if ref in ring_atoms else []
    while todo and not ring_bond:              # ref-far lies on a ring when ref is reached from far without that bond
        x = todo.pop()
        ring_bond = x == ref
        if x not in seen:
            seen.add(x)
            todo.extend(n for n in nbrs(x) if n in ring_atoms and n not in seen)
    simple_ring = far in ring_atoms and not ring_bond and all(len(nbrs(n)) == 2 for n in heavy if n in ring_atoms and n != ref)
    return len(heavy) > 2 and not tert_butyl and not simple_ring


@functools.lru_cache(maxsize=1)
def _rdkit():
    try:
        from rdkit import Chem
        from rdkit.Chem import rdCIPLabeler
    except ImportError as exc:
        raise ValueError('stereochemistry checking needs RDKit') from exc
    return Chem, rdCIPLabeler


def _labels(mol, refs):
    Chem, labeler = _rdkit()
    # The legacy ranker intentionally treats atom maps as distinguishing properties.
    # Keep the correspondence in refs, outside the molecule used to calculate CIP.
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    for obj in list(mol.GetAtoms()) + list(mol.GetBonds()):
        if obj.HasProp('_CIPCode'):
            obj.ClearProp('_CIPCode')
    labeler.AssignCIPLabels(mol)
    atoms = {refs[a.GetIdx()]: a.GetProp('_CIPCode') for a in mol.GetAtoms() if a.HasProp('_CIPCode')}
    bonds = {tuple(sorted((refs[b.GetBeginAtomIdx()], refs[b.GetEndAtomIdx()]))): b.GetProp('_CIPCode')
             for b in mol.GetBonds() if b.HasProp('_CIPCode') and b.GetBondTypeAsDouble() == 2.0}
    return atoms, bonds


@functools.lru_cache(maxsize=512)
def _reference(smiles, sanitize):
    """An unmodified reference only. Never cache a graph rebuilt from the exported drawing."""
    Chem, _ = _rdkit()
    params = Chem.SmilesParserParams()
    params.removeHs, params.sanitize = False, sanitize
    return Chem.MolFromSmiles(smiles, params)


def _reference_copy(smiles, sanitize):
    Chem, _ = _rdkit()
    mol = _reference(smiles, sanitize)
    return Chem.Mol(mol) if mol is not None else None


def _metal_reference(smiles):
    from iupac_features import METALS
    import re
    return '->' in smiles or '<-' in smiles or any(e in METALS for e in re.findall(r'\[\d*([A-Z][a-z]?)', smiles))


def _sanitize(mol, relaxed):
    Chem, _ = _rdkit()
    if not relaxed:
        Chem.SanitizeMol(mol)
        return
    mol.UpdatePropertyCache(strict=False)
    Chem.SanitizeMol(mol, sanitizeOps=Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES)


def expected(sid, smiles, relaxed=False):
    """The specified CIP labels and correspondence, with explicit H atoms preserved."""
    Chem, _ = _rdkit()
    relaxed = relaxed or _metal_reference(smiles)
    mol = _reference_copy(smiles, not relaxed)
    if mol is None:
        raise ValueError('%s: RDKit cannot read the reference SMILES' % sid)
    if relaxed:
        _sanitize(mol, True)
    refs = ['%s:%d' % (sid, a.GetAtomMapNum()) for a in mol.GetAtoms()]
    if any(a.GetAtomMapNum() <= 0 for a in mol.GetAtoms()) or len(set(refs)) != len(refs):
        raise ValueError('%s: the reference needs a unique atom map on every atom' % sid)
    stubs = {refs[a.GetIdx()] for a in mol.GetAtoms() if a.GetAtomicNum() == 0}
    for atom in mol.GetAtoms():
        if refs[atom.GetIdx()] in stubs:
            atom.SetFormalCharge(0)
            atom.SetNumExplicitHs(0)
            atom.SetNoImplicit(True)
    return _labels(mol, refs), refs, stubs


def potential_centers(sid, smiles, relaxed=False, names=None):
    """Tetrahedral stereogenic atoms, including unspecified centers; maps only identify atoms.  With names (stub_names),
    the stubs in ABBREV_SMILES are expanded first, as chemical() does."""
    Chem, _ = _rdkit()
    relaxed = relaxed or _metal_reference(smiles)
    mol = _reference_copy(smiles, not relaxed and names is None)
    if mol is None:
        raise ValueError('%s: cannot read stereogenic-atom reference' % sid)
    refs = ['%s:%d' % (sid, a.GetAtomMapNum()) for a in mol.GetAtoms()]
    if names is not None:
        mol, refs, _ = _expand(sid, mol, names)
        _sanitize(mol, relaxed)
    elif _metal_reference(smiles):
        _sanitize(mol, True)
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    if relaxed:
        mol.UpdatePropertyCache(strict=False)
        Chem.FastFindRings(mol)
    return {refs[i] for i, _ in Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
            if ':~' not in refs[i]}


_AROMATIC = {}


def alkene_views(smiles):
    """Potential acyclic alkene stereo, ignoring map IDs when comparing substituents."""
    if '=' not in smiles:
        return
    Chem, _ = _rdkit()
    from rdkit import rdBase
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return  # e.g. a relaxed transition-metal valence
    maps = [a.GetAtomMapNum() for a in mol.GetAtoms()]
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    for site in Chem.FindPotentialStereo(mol):
        if site.type != Chem.StereoType.Bond_Double:
            continue
        bond = mol.GetBondWithIdx(site.centeredOn)
        ends = bond.GetBeginAtom(), bond.GetEndAtom()
        if not bond.IsInRing() and all(a.GetAtomicNum() == 6 for a in ends):
            pair = tuple(sorted(maps[a.GetIdx()] for a in ends))
            if site.specified != Chem.StereoSpecified.Specified:
                yield pair, (), None
                continue
            # Compare the same substituent on each end, even if the next
            # panel writes the SMILES in the opposite direction.
            sides = list(site.controllingAtoms)
            parity = site.descriptor == Chem.StereoDescriptor.Bond_Trans
            neighbors = []
            for i, atom in enumerate(ends):
                ligands = [maps[k] for k in sides[2*i:2*i+2] if k < len(maps)]
                if len(ligands) == 2 and ligands[0] > ligands[1]:
                    parity = not parity
                neighbors.append((maps[atom.GetIdx()], tuple(sorted(ligands))))
            yield pair, tuple(sorted(neighbors)), parity


def aromatic_pairs(smiles):
    """Aromatic bonds of a SMILES as {frozenset(('map', 'map'))}; a Kekule form and its aromatic ring give the same set."""
    if smiles not in _AROMATIC:
        Chem, _ = _rdkit()
        from rdkit import rdBase
        params = Chem.SmilesParserParams()
        params.removeHs, params.sanitize = False, False
        out = set()
        with rdBase.BlockLogs():
            mol = Chem.MolFromSmiles(smiles, params)
            if mol is not None:
                try:
                    mol.UpdatePropertyCache(strict=False)
                    Chem.SanitizeMol(mol, sanitizeOps=Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES)
                except (ValueError, RuntimeError):
                    mol = None
            if mol is not None:
                out = {frozenset((str(b.GetBeginAtom().GetAtomMapNum()), str(b.GetEndAtom().GetAtomMapNum())))
                       for b in mol.GetBonds() if b.GetIsAromatic()}
        _AROMATIC[smiles] = out
    return _AROMATIC[smiles]


def ring_junctions(sid, smiles, relaxed=False):
    """Fused bonds and bridged-ring atoms from the reference graph, without coordinates."""
    Chem, _ = _rdkit()
    params = Chem.SmilesParserParams()
    params.removeHs, params.sanitize = False, not relaxed
    mol = Chem.MolFromSmiles(smiles, params)
    if mol is None:
        raise ValueError('%s: cannot read ring-junction reference' % sid)
    if relaxed:
        mol.UpdatePropertyCache(strict=False)
        Chem.GetSymmSSSR(mol)
    refs = ['%s:%d' % (sid, a.GetAtomMapNum()) for a in mol.GetAtoms()]
    rings = [set(r) for r in mol.GetRingInfo().AtomRings()]
    fused, bridged = set(), set()
    for i, ring in enumerate(rings):
        for other in rings[i + 1:]:
            shared = ring & other
            if len(shared) == 2:
                a, b = sorted(shared)
                if mol.GetBondBetweenAtoms(a, b):
                    fused.add(tuple(sorted((refs[a], refs[b]))))
            elif len(shared) > 2:
                bridged.update(refs[a] for a in shared)
    return fused, bridged


# One-attachment abbreviations with a fixed structure; the first atom attaches. Used to rank substituents for R/S.
ABBREV_SMILES = {
    'Me': 'C', 'Et': 'CC', 'Pr': 'CCC', 'nPr': 'CCC', 'iPr': 'C(C)C', 'Bu': 'CCCC', 'nBu': 'CCCC', 'iBu': 'CC(C)C',
    'sBu': 'C(C)CC', 's-Bu': 'C(C)CC', 'tBu': 'C(C)(C)C', 't-Bu': 'C(C)(C)C', 'Ph': 'c1ccccc1', 'Bn': 'Cc1ccccc1',
    'Ac': 'C(C)=O', 'Ts': 'S(=O)(=O)c1ccc(C)cc1', 'Ms': 'S(C)(=O)=O', 'Tf': 'S(=O)(=O)C(F)(F)F',
    'OMe': 'OC', 'OEt': 'OCC', 'OAc': 'OC(C)=O', 'OBn': 'OCc1ccccc1', 'OTs': 'OS(=O)(=O)c1ccc(C)cc1',
    'OMs': 'OS(C)(=O)=O', 'OTf': 'OS(=O)(=O)C(F)(F)F', 'OTBS': 'O[Si](C)(C)C(C)(C)C',
    'OP': 'OP(=O)(O)O', 'OPP': 'OP(=O)(O)OP(=O)(O)O', 'OPPP': 'OP(=O)(O)OP(=O)(O)OP(=O)(O)O',
    'NHAc': 'NC(C)=O', 'NHBoc': 'NC(=O)OC(C)(C)C'}


def stub_names(sid, spec):
    """{ref: text} of the abbreviation and residue stubs of one species appearance in the raw input."""
    import re
    names = {}
    for index, panel in enumerate((spec or {}).get('panels') or []):
        if not isinstance(panel, dict):
            continue
        for species in panel.get('species') or []:
            if not isinstance(species, dict) or str(panel.get('id', 'P%d' % (index + 1))) + '.' + str(species.get('id')) != sid:
                continue
            for block in (species.get('residue'), species.get('abbrev')):
                for key, value in (block or {}).items() if isinstance(block, dict) else ():
                    text = value.get('text') if isinstance(value, dict) else value
                    if isinstance(text, str):
                        names['%s:%s' % (sid, key)] = re.sub(r'[^A-Za-z0-9-]', '', text)
    return names


def _expand(sid, base, names):
    """A writable copy of base whose stubs named in ABBREV_SMILES are expanded in place, its refs (added atoms are
    "sid:~n"), and the indices of the other stubs (neutral, H-free dummies)."""
    Chem, _ = _rdkit()
    refs = ['%s:%d' % (sid, a.GetAtomMapNum()) for a in base.GetAtoms()]
    unknown = []
    rw = Chem.RWMol(base)
    for atom in base.GetAtoms():
        if atom.GetAtomicNum() != 0:
            continue
        stub = rw.GetAtomWithIdx(atom.GetIdx())
        stub.SetFormalCharge(0)
        stub.SetNumExplicitHs(0)
        stub.SetNoImplicit(True)
        text = ABBREV_SMILES.get(names.get(refs[atom.GetIdx()], ''))
        if not text:
            unknown.append(atom.GetIdx())
            continue
        frag = Chem.MolFromSmiles(text)
        Chem.Kekulize(frag, clearAromaticFlags=True)
        index = {0: atom.GetIdx()}
        first = frag.GetAtomWithIdx(0)
        stub.SetAtomicNum(first.GetAtomicNum())
        stub.SetNoImplicit(False)
        for fa in list(frag.GetAtoms())[1:]:
            index[fa.GetIdx()] = rw.AddAtom(Chem.Atom(fa.GetAtomicNum()))
            refs.append('%s:~%d' % (sid, len(refs)))
        for fb in frag.GetBonds():
            rw.AddBond(index[fb.GetBeginAtomIdx()], index[fb.GetEndAtomIdx()], fb.GetBondType())
    return rw, refs, unknown


def chemical(sid, smiles, names, relaxed=False):
    """R/S and E/Z of the real molecule, and the labels that depend on a stub of unknown structure.

    Stubs named in ABBREV_SMILES are expanded in place (the stub becomes the attaching atom, so the
    chirality tags keep their neighbor order).  Other stubs are ranked lowest (dummy) and highest.
    """
    Chem, _ = _rdkit()
    relaxed = relaxed or _metal_reference(smiles)
    params = Chem.SmilesParserParams()
    params.removeHs = False
    params.sanitize = False
    base = Chem.MolFromSmiles(smiles, params)
    if base is None:
        raise ValueError('%s: RDKit cannot read the reference SMILES' % sid)
    rw, refs, unknown = _expand(sid, base, names)

    def labels(z):
        mol = Chem.RWMol(rw)
        for i in unknown:
            mol.GetAtomWithIdx(i).SetAtomicNum(z)
        _sanitize(mol, relaxed)
        atoms, bonds = _labels(mol, refs)
        return ({k: v for k, v in atoms.items() if ':~' not in k},
                {k: v for k, v in bonds.items() if not any(':~' in r for r in k)})

    low = labels(0)
    high = labels(118) if unknown else low
    depends = {k for part in (0, 1) for k in set(low[part]) | set(high[part]) if low[part].get(k) != high[part].get(k)}
    return low, depends


def _covered_stereo(sid, spec):
    """Expected labels applying to this appearance, including global and local keys."""
    covered = set()
    def add(block, local=False):
        if not isinstance(block, dict):
            return
        for key, label in block.items():
            if label not in ('R', 'S', 'r', 's', 'E', 'Z'):
                continue
            target = str(key)
            if ':' in target:
                species, target = target.rsplit(':', 1)
                if species != sid and species != sid.split('.', 1)[-1]:
                    continue
            elif not local:
                continue
            try:
                maps = [int(m) for m in target.split('=')]
            except ValueError:
                continue
            if len(maps) in (1, 2):
                covered.add(tuple(sorted(maps)))
    add(spec.get('expected_stereo'))
    panels = spec.get('panels')
    for index, panel in enumerate(panels if isinstance(panels, list) else []):
        if not isinstance(panel, dict):
            continue
        species_list = panel.get('species')
        for species in species_list if isinstance(species_list, list) else []:
            if not isinstance(species, dict):
                continue
            key = str(species.get('id'))
            own = str(panel.get('id', 'P%d' % (index + 1))) + '.' + key
            if own == sid:
                add(species.get('expected_stereo'), local=True)
    return covered


def report(sources, spec=None):
    """Map-free CIP labels once per species; retain panel names when labels differ."""
    groups = {}
    for sid, smiles in sources.items():
        ts = any((s.get('ts') or 'coord' in (s.get('bond_style') or {}).values()) and sid == str(p.get('id')) + '.' + str(s.get('id'))
                 for p in (spec or {}).get('panels', []) for s in p.get('species', [])
                 if isinstance(s, dict))
        (atoms, bonds), depends = chemical(sid, smiles, stub_names(sid, spec), relaxed=ts)
        key = sid.split('.', 1)[-1]
        local = lambda ref: key + ref[len(sid):]
        labels = ['%s %s' % (local(ref), '?' if ref in depends else label) for ref, label in sorted(atoms.items())]
        labels += ['%s=%s %s' % (local(pair[0]), pair[1].rsplit(':', 1)[1], '?' if pair in depends else label)
                   for pair, label in sorted(bonds.items())]
        group = groups.setdefault(key, {'labels': {}, 'appearances': set(), 'missing': False, 'depends': False})
        group['depends'] = group['depends'] or bool(depends)
        group['appearances'].add(tuple(labels))
        for label in labels:
            group['labels'].setdefault(label, []).append(sid.split('.', 1)[0])
        if labels and spec is not None:
            covered = _covered_stereo(sid, spec)
            required = {(int(ref.rsplit(':', 1)[1]),) for ref in atoms}
            required.update(tuple(sorted(int(ref.rsplit(':', 1)[1]) for ref in pair)) for pair in bonds)
            if required - covered:
                group['missing'] = True
    lines = []
    for key, group in groups.items():
        if not group['labels']:
            continue
        if not lines:
            lines.append('STEREO (SMILES; atom maps cleared before CIP assignment):')
        labels = [label + (' (panels %s)' % ', '.join(panels) if len(group['appearances']) > 1 else '')
                  for label, panels in group['labels'].items()]
        lines.append('STEREO: ' + '; '.join(labels))
        if group['depends']:
            lines.append('STEREO: note: in %s, ? marks R/S or E/Z that depends on an abbreviation or residue stub; '
                         'write that group in full in the SMILES to fix the label' % key)
        if group['missing']:
            lines.append('STEREO: note: %s has specified stereocenters or stereo double bonds without expected_stereo; '
                         'add the missing entries from the compound\'s standard name or a database entry' % key)
    return lines


def ambiguous_end(a, b, neighbors, xy):
    """Both substituents at one end of a double bond must straddle its axis, even for a hidden H."""
    others = [i for i in neighbors if i != b]
    if len(others) != 2 or any(i not in xy for i in (a, b, *others)):
        return False
    x, y = xy[a]
    dx, dy = xy[b][0] - x, xy[b][1] - y
    left, right = (dx * (xy[i][1] - y) - dy * (xy[i][0] - x) for i in others)
    return left * right >= 0


def perceived(atoms, bonds, stubs=(), relaxed=False):
    """CIP labels inferred only from drawn atoms/bonds, x/y (y down) and wedge tips.

    atoms: {ref: {el, charge, h, x, y}}; bonds: [{a, b, order, style}].
    No chirality tag or double-bond stereo from the reference is copied here.
    """
    Chem, _ = _rdkit()
    refs = sorted(atoms)
    indices = {ref: i for i, ref in enumerate(refs)}
    rw = Chem.RWMol()
    for ref in refs:
        a = atoms[ref]
        stub = ref in stubs
        atom = Chem.Atom(0 if stub else a['el'])
        atom.SetFormalCharge(0 if stub else int(a.get('charge') or 0))
        atom.SetIsotope(int(a.get('isotope') or 0))
        atom.SetNumRadicalElectrons(int(a.get('radical') or 0))
        h = 0 if stub else a.get('h')
        if h is not None:
            atom.SetNoImplicit(True)
            atom.SetNumExplicitHs(int(h))
        rw.AddAtom(atom)
    types = {1.0: Chem.BondType.SINGLE, 2.0: Chem.BondType.DOUBLE, 3.0: Chem.BondType.TRIPLE,
             1.5: Chem.BondType.AROMATIC}
    for b in bonds:
        i, j = indices[b['a']], indices[b['b']]
        order = float(b['order'])
        if order not in types:
            raise ValueError('unsupported stereo bond order %s' % order)
        rw.AddBond(i, j, Chem.BondType.ZERO if b.get('coord') else types[order])
        bond = rw.GetBondBetweenAtoms(i, j)
        if order == 1.5:
            bond.SetIsAromatic(True)
            rw.GetAtomWithIdx(i).SetIsAromatic(True)
            rw.GetAtomWithIdx(j).SetIsAromatic(True)
        bond.SetBondDir({'wedge': Chem.BondDir.BEGINWEDGE, 'hash': Chem.BondDir.BEGINDASH}.get(
            b.get('style'), Chem.BondDir.NONE))
    mol = rw.GetMol()
    if relaxed:
        mol.UpdatePropertyCache(strict=False)
    Chem.SanitizeMol(mol, sanitizeOps=(Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES)
                     if relaxed else Chem.SanitizeFlags.SANITIZE_ALL)
    conf = Chem.Conformer(len(refs))
    conf.Set3D(False)
    for ref, i in indices.items():
        a = atoms[ref]
        x, y = float(a['x']), float(a['y'])
        if not math.isfinite(x) or not math.isfinite(y):
            raise ValueError('%s: non-finite saved coordinates' % ref)
        conf.SetAtomPosition(i, (x, -y, 0.0))
    mol.AddConformer(conf, assignId=True)
    Chem.AssignChiralTypesFromBondDirs(mol, replaceExistingTags=True)
    Chem.DetectBondStereochemistry(mol)
    return _labels(mol, refs)


def compare(resolved, atoms, bonds, when):
    """Find stereo differences for every species; missing references/coordinates fail closed.

    Compare all R/S (also r/s) centers, including unexpected drawn centers.  For double
    bonds compare only E/Z specified by the SMILES: unspecified geometry is unconstrained.
    """
    sources = resolved.get('stereo_sources')
    if sources is None:
        return [when + ': no SMILES stereo reference; redraw from the input file']
    out = []
    species = {a['species'] for p in resolved['panels'] for a in p['atoms'] if a.get('kind') != 'center'}
    if species != set(sources):
        return [when + ': SMILES stereo references do not cover exactly the figure species']
    owners = {a['ref']: a['species'] for p in resolved['panels'] for a in p['atoms']}
    relaxed = {a.get('species') for p in resolved['panels'] for a in p['atoms'] if a.get('ts') or a.get('preserve_h')}
    for sid, smiles in sources.items():
        try:
            is_ts = sid in relaxed
            (want_a, want_b), refs, stubs = expected(sid, smiles, relaxed=is_ts)
            have_refs = {ref for ref in atoms if owners.get(ref) == sid}
            if set(refs) != have_refs:
                raise ValueError('saved atom correspondence differs from the SMILES')
            group = {ref: atoms[ref] for ref in refs}
            edges = [b for b in bonds if b['a'] in group and b['b'] in group]
            original_edges = {frozenset((b['a'], b['b'])): b for p in resolved['panels'] for b in p['bonds']}
            edges = [dict(b, order=original_edges[frozenset((b['a'], b['b']))]['haptic_order'])
                     if original_edges.get(frozenset((b['a'], b['b'])), {}).get('haptic') else b for b in edges]
            from iupac_features import METALS
            edges = [dict(b, coord=True) if original_edges.get(frozenset((b['a'], b['b'])), {}).get('style') == 'coord' or original_edges.get(frozenset((b['a'], b['b'])), {}).get('coord')
                     or group[b['a']]['el'] in METALS or group[b['b']]['el'] in METALS else b for b in edges]
            is_ts = is_ts or any(b.get('coord') for b in edges)
            # Dashed doubles are a display of the input single/double TS graph.
            # Their saved style and drawn order are checked independently.
            if is_ts:
                original = {frozenset((b['a'], b['b'])): b for p in resolved['panels'] for b in p['bonds']}
                edges = [dict(b, order=original[frozenset((b['a'], b['b']))]['order'])
                         if original.get(frozenset((b['a'], b['b'])), {}).get('style') == '1.5' else b for b in edges]
            # A chair or boat gives the configuration of a ring atom by the face its drawn substituent points to.
            import projections
            drawn = {k: (v['x'], v['y']) for k, v in group.items()}
            seated = {}
            for panel in resolved['panels']:
                for view in panel.get('projections', []):
                    if set(view['points']) <= group.keys():
                        seated.update(projections.stereo_styles(view, drawn))
            Chem, _ = _rdkit()
            source = Chem.MolFromSmiles(smiles, sanitize=False)
            tagged = {'%s:%d' % (sid, a.GetAtomMapNum()) for a in source.GetAtoms()
                      if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED} if source else set()
            flat = []
            for b in edges:
                for (anchor, sub), style in seated.items():
                    if {b['a'], b['b']} == {anchor, sub} and anchor in tagged and (b.get('style') or 'plain') == 'plain':
                        b = dict(b, a=anchor, b=sub, style=style)
                flat.append(b)
            got_a, got_b = perceived(group, flat, stubs, relaxed=is_ts)
            if want_b:
                xy = {k: (v['x'], v['y']) for k, v in group.items()}
                adj = {k: [] for k in group}
                for edge in edges:
                    if not edge.get('coord'):
                        adj[edge['a']].append(edge['b'])
                        adj[edge['b']].append(edge['a'])
                for a, b in want_b:
                    if ambiguous_end(a, b, adj[a], xy) or ambiguous_end(b, a, adj[b], xy):
                        out.append('%s: %s=%s: substituents at one end do not straddle the double bond' % (when, a, b))
            for ref in sorted(set(want_a) | set(got_a)):
                if want_a.get(ref) != got_a.get(ref):
                    out.append('%s: %s CIP %s, SMILES specifies %s' % (
                        when, ref, got_a.get(ref, 'unspecified'), want_a.get(ref, 'unspecified')))
            for pair, label in sorted(want_b.items()):
                if label != got_b.get(pair):
                    out.append('%s: %s=%s CIP %s, SMILES specifies %s' % (
                        when, pair[0], pair[1], got_b.get(pair, 'unspecified'), label))
        except (ValueError, KeyError, TypeError, RuntimeError) as exc:
            out.append('%s: %s stereochemistry could not be checked: %s' % (when, sid, exc))
    return out
