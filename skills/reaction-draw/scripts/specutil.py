#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Shared helpers of the drawing scripts: spec loading, resolve(spec) -> the resolved figure, a small SMILES reader and
colors.

  load_spec(path)    read and check a spec file
  resolve(spec)      spec (path or loaded dict) -> the resolved figure ("format": "resolved/1"): every atom, bond, curved
                     arrow, text, box and reaction arrow with coordinates, which a drawing backend draws as it is

The spec formats are documented in scripts/README.md, the resolved figure in resolve().  Coordinates are in bond lengths
(1.0 = one bond = 14.4 pt in ACS style); x grows to the right and y DOWN.  Standard library only, plus RDKit for the
automatic layout (layout.py).
"""
import collections
import copy
import iupac_features
from spec_data import (
    ACS_STYLE, CAP_HEIGHT, DEFAULT_ELEMENT_COLORS, KNOWN_ABBREV_ELEMENT, LABEL_CONTRAST, LINE_CONTRAST,
    NO_DEFAULT_ELEMENT_COLOR, ORIGIN_COLORS, PRIMES, RESOLVED_FORMAT, SpecError, V2_PANEL_KEYS,
    V2_SPECIES_KEYS, V2_TOP_KEYS, _assemble, _end, _read_json, _residue_captions, _separate_partners,
    arrow_chord, atom_kind, auto_pair_notes, charge_display, concave_vertex, contrast_on_white,
    drawing_options, frozen, gap_receiver, hbond_hydrogens, kekulize_smiles, label_text,
    load_spec_v2, lone_pair_source_error, markup_runs, normalize_polymer, order_forming_ends, parse_ref,
    parse_smiles, plain_text, png_size, receiver, ref_text, resolve_colors, stereo_hydrogens, stereo_sources
)


def load_spec(path):
    """Read and check a spec file; the result is described in load_spec_v2."""
    data, path = _read_json(path)
    from spec_validation import inspect_spec
    problems, sources = inspect_spec(data)
    if problems:
        raise SpecError(problems)
    spec = _residue_captions(load_spec_v2(data, path), path)
    spec = _separate_partners(spec, path)
    # expected_stereo names the input species, before layout splits them.
    spec['input_sources'] = sources
    spec['source_data'] = data
    spec['drawing'] = drawing_options(data.get('drawing'))
    return spec


class _Prepared(dict):
    """A private normalized input shared read-only by the candidate generators."""


def prepare(spec):
    if isinstance(spec, _Prepared):
        return spec
    spec = _Prepared(copy.deepcopy(spec) if isinstance(spec, dict) else load_spec(spec))
    iupac_features.resolve_new_bond_heads(spec)
    order_forming_ends(spec)
    problems = [problem for panel in spec['panels']
                for problem in iupac_features.electron_flow_errors(panel['arrows'], spec['species_by_id'],
                    pair_counts=collections.Counter('%s:%s' % (a['sid'], a['atom']) for a in panel['lone_pairs']))]
    if problems:
        raise SpecError(problems)
    iupac_features.prepare_hydrogens(spec)
    return spec


def input_graph(spec):
    """Use the same graph as the renderer, without running the layout engine.
    The figure reader needs coordinate slots, unused by the five input checks.
    """
    empty = (0., 0.)
    species = spec['species_by_id']
    return _assemble(spec, {
        'xy': {sid: dict.fromkeys(sp['map_to_index'], empty) for sid, sp in species.items()},
        'bond_style': {sid: {frozenset(pair): (style, pair) for pair, style in sp['bond_style'].items()}
                       for sid, sp in species.items()},
        'panels': {p['id']: dict(title=empty, boxes=[], texts=[]) for p in spec['panels']},
        'reaction_arrows': spec['reaction_arrows'], 'move': {}})


def resolve(spec, capture=None):
    """Resolve a path or a loaded spec in bond lengths with x right and y down."""
    import layout
    spec = prepare(spec)
    lay = layout.Layout(spec)
    resolved = _assemble(spec, lay.run())
    if capture is not None:
        capture['layout'] = lay
    return resolved


def _number_space(spec, panels):
    """Estimate space around numbered carbons as if they and their neighbors had labels."""
    planning = copy.deepcopy(spec)
    changed = False
    for sp in planning['species']:
        if sp['panel'] not in panels or sp['xy']:
            continue
        atoms = sp['graph']['atoms']
        centers = {i for i, a in enumerate(atoms) if (sp['id'], a['map']) in spec['number_of']}
        nearby = set(centers)
        for b in sp['graph']['bonds']:
            if b['a'] in centers or b['b'] in centers:
                nearby.update((b['a'], b['b']))
        for i in sorted(nearby):
            atom = atoms[i]
            if atom['symbol'] == 'C' and atom['map'] not in sp['show']:
                sp['show'].append(atom['map'])
                changed = True
    return planning if changed else None


def resolve_candidates(spec, panels, count, reserve_numbers=False, *, first=1):
    """settle's other layouts of the panels (ranks first .. count, each panel at the same rank or its last one), resolved like
    resolve: the layout is computed once and only assembled again with each rank's places.  [(rank, resolved)]."""
    import layout
    spec = prepare(spec)
    choice = dict(spec.get('_choice', {}))
    for pid in panels:
        choice.setdefault(pid, 0)
    # Only the geometry sees the larger footprints. Assemble every candidate
    # from the input to preserve exactly which labels and numbers were requested.
    planning = _number_space(spec, panels) if reserve_numbers else spec
    if planning is None:
        return []
    lay = layout.Layout(dict(planning, _choice=choice))
    lay.run()
    found = {p: f for p, f in getattr(lay, 'settle_found', {}).items() if p in panels}
    base, notes, out = copy.deepcopy(lay.xy), list(lay.notes), []
    panel_cache = {} if count > first and len(lay.panels) > 1 else None
    for k in range(first, count + 1):
        if not any(k < len(f) for f in found.values()):
            break
        lay.xy, lay.notes = copy.deepcopy(base), list(notes)
        for p, f in found.items():
            lay.xy.update(copy.deepcopy(f[min(k, len(f) - 1)][1]))
        lay.project_views(found)
        out.append((k, _assemble(spec, lay.arrange(panel_cache=panel_cache))))
    return out
