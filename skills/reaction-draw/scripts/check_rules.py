#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Check a drawn figure against the drawing rules and against the figure it was drawn from.

  python check_rules.py OUTDIR [--json OUT.json] [--quiet]

OUTDIR is what draw_figure.py writes: .state.json (resolved layout, backend measurements, saved data and checks)
and figure.svg. No browser is
needed.  Exit status 0 when every check passes, 1 when a check fails, 2 on bad input.

Each check is a detector (DETECTORS below, described in the repository's docs/checks.md); only the detectors that the
figure's features make relevant run.

The report and reload formats are documented in the repository's docs/backend.md (the backend writes them). Coordinates
of report are points in the frame of the SVG's user units; resolved is in bond lengths (y down).
"""
import argparse
import collections
import copy
import itertools
import json
import math
import re
import statistics
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import svg_geometry as co  # noqa: E402
from rules import RULES, Finding  # noqa: E402  (the limits below that the drawing page aims at too)
import stereochemistry as stereo  # noqa: E402
sys.path.insert(1, str(Path(__file__).resolve().parent / "octet"))
from octet_draw import delocalized_ring, ring_side  # noqa: E402  (the backend's ring choice for 1.5 bonds)
from octet_draw import label_readings  # noqa: E402  (the orders a label may be read in)

ANGLE_TOL = 10.0               # degrees from 120 (chains) and from the four-bond layout
ATOM_CLEAR = 0.4               # minimum distance between unbonded atoms, in bond lengths
LENGTH_TOL_PT = 0.3            # a standard bond may differ this much from style.bond_length_pt
STRETCH_MAX = RULES['STRETCH_MAX'] # a bond a short local curved arrow sits on may grow to this many standard lengths
LINE_SHOW, LINE_DOT = 0.6, 0.25  # two-label bonds (bond lengths): line shown after lengthening; below LINE_DOT a line reads as a dot (adapter.ts)
CIRCLE_TOL_PT = 0.15           # outer diameter of a charge circle against the default
CIRCLE_RATIO = 0.34            # Octet: circle radius (center line) = 0.34 x label size
CHARGE_GAP_MAX_PT = 3.0        # a circle this close (or closer) to its own symbol letter is next to it
CHARGE_CLEAR_PT = RULES['CHARGE_CLEAR_PT'] # a circle keeps this much from other ink, arrows and other atoms' text
LETTER_CLEAR_PT = RULES['LETTER_CLEAR_PT'] # a circle keeps this much from another atom's letters and bonds, the letters of two
                               # atoms that are not bonded (nor bonded to one atom) keep this much apart, and an atom's letters keep this much from
                               # the bonds of its molecule that end neither at it nor at an atom bonded to it (closer ones
                               # look touching)
CIRCLE_OWN_OVERLAP_PT = RULES['CIRCLE_OWN_OVERLAP_PT'] # a circle may reach this far into its own letter's glyph box (the box's corners are
                               # empty for round letters such as O); deeper, it covers the letter
NUMBER_CLEAR_PT = 1.2          # an atom number keeps this much white from bonds, arrows, circles and other texts (glyph ink
                               # to ink, measured exactly here; place numbers with a little more room)
NUMBER_OWN_MARGIN_PT = RULES['NUMBER_OWN_MARGIN_PT']     # the nearest other atom / number / circle is at least this much farther than the own atom
NUMBER_LETTER_CLEAR_PT = RULES['NUMBER_LETTER_CLEAR_PT']   # no other atom's letters, nor the H written with its own, closer than this to a number (not between two labels)
SIZE_TOL_PT = 0.05
HEAD_AT_ATOM = RULES['HEAD_AT_ATOM']  # a head at a bond carried on to another bond this near its own atoms points at the atom (rules.py)
WRAP_RATIO_MAX = RULES['WRAP_RATIO_MAX']  # the same round the far end of a neighbouring bond (rules.py)
ARC_RATIO_MAX = RULES['ARC_RATIO_MAX'] # a curved arrow's length / the distance between its ends (half circle 1.57; 220 degrees 2.0)
ARC_RATIO_MIN = 1.06   # a curved arrow at least this long for the distance between its ends (an arc bulging 0.15 of it)
COLUMN_ANGLE_TOL = 2.0         # degrees from vertical for reaction arrows joining panels in one column
FONT_TOL = 0.01                # text widths of the drawing font against Arial's (measured: Liberation Sans 1.000, the
                               # fallback sans-serif font of a machine without it 1.07)
CAP = 0.716                    # cap height of Arial per em
LONE_PAIR_TAIL_MAX_PT = 2.0     # tail to the midpoint of its drawn pair, including the visible white gap

DETECTORS = ('overlap_text_text', 'overlap_text_bond', 'overlap_arrow_text', 'overlap_arrow_bond', 'overlap_arrow_arrow',
             'overlap_charge', 'graph', 'stereochemistry', 'charges', 'hydrogens', 'labels_drawn', 'arrows_count', 'arrows_ends', 'arrows_lone_pair', 'arrows_head', 'arrows_color',
             'arrows_shape', 'column_arrows', 'chain_angles', 'four_bond', 'charge_circled', 'charge_own_atom', 'charge_size', 'ion_text',
             'number_size', 'number_place', 'number_clear', 'number_on_h', 'label_bonds', 'one_label_bonds', 'bond_lengths',
             'colors', 'cdxml', 'frame', 'partial_dashes', 'delocalized_bonds', 'ts_brackets', 'polymer_sru',
             'charge_open', 'lone_pair_geometry', 'ring_substituents', 'carbon_labels', 'stereo_display', 'hbond_dots',
             'radical_marks', 'electron_flow', 'isotopes', 'hydrogen_display', 'coordination', 'metal_geometry', 'residue_codes', 'residue_once', 'reaction_kinds', 'radical_direction', 'figure_style', 'species_gap', 'bond_crossing', 'plus_place',
             'arrows_steps', 'arrows_clear')
# A declaration is an OR of features; undeclared extensions run always.
DETECTOR_FEATURES = {
    'overlap_text_text': ('always',), 'overlap_text_bond': ('bonds',),
    'overlap_arrow_text': ('arrows',), 'overlap_arrow_bond': ('arrows',), 'overlap_arrow_arrow': ('arrows',),
    'overlap_charge': ('charges',), 'graph': ('always',), 'stereochemistry': ('stereo',),
    'charges': ('charges',), 'hydrogens': ('always',), 'labels_drawn': ('always',),
    'arrows_count': ('arrows',), 'arrows_ends': ('curved',), 'arrows_lone_pair': ('lone_pairs',),
    'arrows_head': ('arrows',), 'arrows_color': ('arrows',), 'arrows_shape': ('curved',),
    'column_arrows': ('multi_panel',), 'chain_angles': ('bonds',), 'four_bond': ('four_bond',),
    'charge_circled': ('charges',), 'charge_own_atom': ('charges',), 'charge_size': ('charges',), 'ion_text': ('ions',),
    'number_size': ('numbers',), 'number_place': ('numbers',), 'number_clear': ('numbers',), 'number_on_h': ('numbers',),
    'label_bonds': ('bonds',), 'one_label_bonds': ('bonds',), 'bond_lengths': ('bonds',),
    'colors': ('color',), 'cdxml': ('always',), 'frame': ('always',),
    'partial_dashes': ('partial',), 'delocalized_bonds': ('delocalized',), 'ts_brackets': ('ts',), 'polymer_sru': ('polymer',),
    'charge_open': ('charges',), 'lone_pair_geometry': ('lone_pairs',), 'ring_substituents': ('rings',),
    'carbon_labels': ('carbon',), 'stereo_display': ('stereo',), 'hbond_dots': ('hbonds',),
    'radical_marks': ('radicals',), 'electron_flow': ('curved',), 'isotopes': ('isotopes',),
    'hydrogen_display': ('explicit_h',), 'coordination': ('metals',), 'metal_geometry': ('metals',),
    'residue_codes': ('residues',), 'residue_once': ('residues', 'residue_texts'), 'reaction_kinds': ('reaction_arrows',),
    'radical_direction': ('radicals',), 'figure_style': ('always',), 'species_gap': ('species_pairs',), 'bond_crossing': ('bonds',), 'plus_place': ('plus',),
    'arrows_steps': ('reaction_arrows',), 'arrows_clear': ('curved',),
}


def _gap_group(atom, neighbors):
    """A free ion needs its own white space even in a dot-separated species."""
    if atom.get('ion_text') and not neighbors.get(atom['ref']):
        return atom['ref']
    return atom['species']


def figure_features(resolved):
    """Derive applicability from resolved chemistry and requested display, never from a filename."""
    from iupac_features import METALS
    features = {'always'}
    panels = resolved.get('panels', [])
    atoms = [a for p in panels for a in p['atoms']]
    bonds = [b for p in panels for b in p['bonds']]
    curved = [a for p in panels for a in p.get('curved', [])]
    degrees = collections.Counter(r for b in bonds for r in (b['a'], b['b']))
    flags = {
        'bonds': bool(bonds), 'carbon': any(a['el'] == 'C' and a.get('kind', 'atom') == 'atom' for a in atoms),
        'four_bond': any(n >= 4 for n in degrees.values()), 'charges': any(a.get('charge') for a in atoms),
        'ions': any(a.get('ion_text') for a in atoms), 'numbers': any(a.get('number') for a in atoms),
        'radicals': any(a.get('radical') for a in atoms), 'isotopes': any(a.get('isotope') for a in atoms),
        'explicit_h': any(a['el'] == 'H' for a in atoms), 'residues': any(a.get('kind') == 'residue' for a in atoms),
        'residue_texts': any(RESIDUE_NAME.search(t.get('text') or '') for p in panels for t in p.get('texts', [])),
        'ts': any(a.get('ts') for a in atoms), 'partial': any(b.get('style') == 'partial' for b in bonds),
        'polymer': any(bx.get('polymer') for p in panels for bx in p.get('boxes', [])),
        'delocalized': any(b.get('style') == '1.5' for b in bonds),
        'hbonds': any(p.get('hbonds') or p.get('pseudobonds') for p in panels),
        'lone_pairs': any(p.get('lone_pairs') for p in panels),
        'curved': bool(curved), 'reaction_arrows': bool(resolved.get('reaction_arrows')),
        'arrows': bool(curved or resolved.get('reaction_arrows')), 'multi_panel': len(panels) > 1,
        'species_pairs': any(len({_gap_group(a, degrees) for a in p['atoms']}) > 1 for p in panels),
        'plus': any(t.get('text') == '+' for p in panels for t in p.get('texts', [])),
        'color': bool(resolved.get('colors')) or any(a.get('color') for a in atoms) or any(b.get('color') for b in bonds),
        'metals': any(a['el'] in METALS or a.get('oxidation') is not None or a.get('center') for a in atoms)
                  or any(b.get('coord') or b.get('style') == 'coord' for b in bonds)
                  or any(p.get('metal_geometry') or p.get('eta') or p.get('polyhedron') for p in panels),
    }
    # Stereo display includes unspecified potential centers and explicitly wavy double bonds.
    flags['stereo'] = any(b.get('style') in ('wedge', 'hash', 'wavy') for b in bonds)
    for sid, smiles in (resolved.get('stereo_sources') or {}).items():
        relaxed = any(a.get('ts') for a in atoms if a.get('species') == sid) or flags['metals']
        labels = stereo.expected(sid, smiles, relaxed=relaxed)[0]
        if any(labels) or stereo.potential_centers(sid, smiles, relaxed=relaxed):
            flags['stereo'] = True
    # A graph cycle is sufficient for ring-substituent applicability.
    parent = {}
    def root(a):
        parent.setdefault(a, a)
        if parent[a] != a:
            parent[a] = root(parent[a])
        return parent[a]
    flags['rings'] = False
    for b in bonds:
        x, y = root(b['a']), root(b['b'])
        if x == y:
            flags['rings'] = True
        else:
            parent[x] = y
    features.update(k for k, present in flags.items() if present)
    return features


def applicable_detectors(f):
    features = getattr(f, 'features', None)
    if features is None:
        features = figure_features(f.resolved)
        f.features = features
    return [name for name in DETECTORS if features.intersection(DETECTOR_FEATURES.get(name, ('always',)))]


def audit_lines(features):
    """Return the applicable human audit, keeping the checklist's wording."""
    rows = ['AUDIT (check by eye):']
    for line in (Path(__file__).resolve().parent.parent / 'references' / 'audit-checklist.md').read_text(encoding='utf-8').splitlines():
        if not line.startswith('- [ ] '):
            continue
        match = re.search(r' \[features: ([^]]+)\]$', line)
        tags = match.group(1).split(',') if match else ['always']
        if features.intersection(tags):
            rows.append(line[:match.start()] if match else line)
    return rows


ADVISORY = {'ring_substituents', 'radical_direction', 'plus_place', 'arrows_clear'}


SINGLE_KINDS = ('single', 'reaction')    # a "single" reaction arrow of the resolved figure is Octet's "reaction" arrow


class InputError(Exception):
    """Missing or unreadable input (exit status 2)."""


# ------------------------------------------------------------------------------------------ small geometry
box_gap = co.signed_box_gap


def pt_box_gap(p, b):
    dx = max(b[0] - p[0], 0.0, p[0] - b[2])
    dy = max(b[1] - p[1], 0.0, p[1] - b[3])
    if dx == 0 and dy == 0:
        return -min(p[0] - b[0], b[2] - p[0], p[1] - b[1], b[3] - p[1])
    return math.hypot(dx, dy)


def box_shape(b, desc=''):
    pts = [(b[0], b[1]), (b[2], b[1]), (b[2], b[3]), (b[0], b[3])]
    return co.Shape('glyph', 'poly', pts, True, True, 0.0, desc, quad=True)


def disk_shape(c, r, desc=''):
    pts = [(c[0] + r * math.cos(2 * math.pi * k / 32), c[1] + r * math.sin(2 * math.pi * k / 32)) for k in range(32)]
    return co.Shape('mark', 'poly', pts, True, True, 0.0, desc)


def shape_clear(a, b, overlap_only=False):
    # Shape.bbox includes stroke half-widths; keep another 1 pt for contact checks.
    # Distance-based checks keep the original cutoff and exact nearby clearances.
    if co.bbox_gap(a.bbox, b.bbox) > (1.0 if overlap_only else 30):
        return 99.0
    return co.clearance(a, b)


def _union_bbox(shapes):
    if not shapes:
        return None
    return (min(s.bbox[0] for s in shapes), min(s.bbox[1] for s in shapes), max(s.bbox[2] for s in shapes), max(s.bbox[3] for s in shapes))


def _far(box, b, limit):
    """True when the bbox of every shape inside box (a union of their bboxes) is more than limit from bbox b: then
    co.bbox_gap is above limit for each of them too."""
    return box is not None and max(box[0] - b[2], b[0] - box[2], box[1] - b[3], b[1] - box[3]) > limit


SLACK = 1e-6    # pt added to the limit of the array prefilters below, so that rounding never drops a box an exact test keeps


def _boxes(items):
    """An (n, 4) array of boxes (x1, y1, x2, y2): the bboxes of shapes, or boxes as they are."""
    return np.array([getattr(x, 'bbox', x) for x in items], dtype=float).reshape(-1, 4)


def _near_pairs(a, b, limit):
    """For each row of the (n, 4) box array a, the indices (ascending) of the rows of b that may lie within limit of it:
    neither axis gap is above limit (plus SLACK).  Two boxes, and anything inside them (shapes and their clearance),
    are never nearer than either axis gap, so every box that a distance test keeps at limit is among these: a loop that
    runs its exact test over them finds what it finds over all of b, in the same order, and the many far boxes cost
    one array pass instead of one call each."""
    out = [[] for _ in range(len(a))]
    if len(a) and len(b):
        dx = np.maximum(b[None, :, 0] - a[:, None, 2], a[:, None, 0] - b[None, :, 2])
        dy = np.maximum(b[None, :, 1] - a[:, None, 3], a[:, None, 1] - b[None, :, 3])
        rows, cols = np.nonzero(~((dx > limit + SLACK) | (dy > limit + SLACK)))   # a NaN is kept for the exact test
        for i, j in zip(rows.tolist(), cols.tolist()):
            out[i].append(j)
    return out


def _near(boxes, b, limit):
    """_near_pairs for one box b (a point is the box (x, y, x, y))."""
    return _near_pairs(np.array([b], dtype=float), boxes, limit)[0]


def _seg_box(p, q):
    """Box of the segment p-q."""
    return (min(p[0], q[0]), min(p[1], q[1]), max(p[0], q[0]), max(p[1], q[1]))


def _center(b):
    return ((b[0] + b[2]) / 2.0, (b[1] + b[3]) / 2.0)


def _min_clear(a, shapes, limit, overlap_only=True):
    """min(shape_clear(a, s, overlap_only) for s in shapes) where that is limit or less: a piece more than limit from a
    along x or y keeps more than limit from it, and 99 stands in for it.  Like min(), it fails on no shapes."""
    return min([shape_clear(a, s, overlap_only) for s in shapes if not _far(s.bbox, a.bbox, limit + SLACK)]
               or [99.0 for _ in shapes[:1]])


def angle_of(p, q):
    return math.degrees(math.atan2(-(q[1] - p[1]), q[0] - p[0])) % 360.0


def adiff(a, b):
    d = abs(a - b) % 360.0
    return min(d, 360.0 - d)


def norm_color(c):
    if c is None:
        return None
    c = str(c).strip().lower()
    m = re.match(r'^rgb\(\s*(\d+)\s*,\s*(\d+)\s*,\s*(\d+)\s*\)$', c)
    if m:
        c = '#%02x%02x%02x' % tuple(int(x) for x in m.groups())
    if c in ('', 'black', '#000', '#000000', 'none'):
        return None
    return c


def _num(v, default=None):
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def _box(v):
    if v is None:
        return None
    if len(v) != 4 or any(_num(x) is None for x in v):
        return None
    x1, y1, x2, y2 = (float(x) for x in v)
    return (min(x1, x2), min(y1, y2), max(x1, x2), max(y1, y2))


def _pt(v):
    if v is None:
        return None
    return (float(v[0]), float(v[1]))


def _lost_count(v):
    """Octet's "lost" (what a reader could not keep), {kind: count} -> a count."""
    return sum(int(x) if isinstance(x, (int, float)) else 1 for x in (v or {}).values())


def _refs(v):
    """What an arrow end reads as, {'kind', 'refs': [...]} -> tuple of refs (sorted for bonds)."""
    if v is None:
        return None
    v = list(v['refs'])
    return tuple(sorted(v)) if len(v) == 2 else tuple(v)


# ------------------------------------------------------------------------------------------ inputs
class Figure(object):
    """Everything the detectors read, in points (report frame) where geometry is involved."""

    def __init__(self, resolved, report, reload, svg_text, name='figure', cdxml_text=None):
        if resolved.get('format') != 'resolved/1':
            raise InputError('the resolved figure must have "format": "resolved/1"')
        self.name = name
        self.cdxml_text = cdxml_text
        self.resolved = resolved
        self.style = resolved['style']
        self.bond_pt = float(self.style.get('bond_length_pt', 14.4))
        self.pair_tail_max = LONE_PAIR_TAIL_MAX_PT * self.bond_pt / 14.4   # the tail's distance from its pair grows with the bond length
        self.size = float(self.style.get('font_size_pt', 10.0))      # label size
        self.atoms = {}
        self.bonds = []
        self.curved = []
        self.exceptions = {}
        self.hbonds, self.lone_pairs = [], []
        for p in resolved['panels']:
            for a in p['atoms']:
                self.atoms[a['ref']] = a
            for b in p['bonds']:
                self.bonds.append(b)
            for c in p['curved']:
                self.curved.append(c)
            self.exceptions.update(p.get('angle_exceptions') or {})
            self.hbonds += [tuple(h) for h in p.get('hbonds') or []]
            self.lone_pairs += list(p.get('lone_pairs') or [])
        self.nbrs = {r: [] for r in self.atoms}
        for b in self.bonds:
            self.nbrs[b['a']].append(b['b'])
            self.nbrs[b['b']].append(b['a'])
        self.features = figure_features(resolved)
        reported = {c['id'] for c in (report or {}).get('curved', [])}
        self.unrouted = {m[1] for problem in (report or {}).get('problems', [])
                         if (m := re.fullmatch(r'arrow (\S+): no route found', problem)) and m[1] not in reported}
        self.report = self._norm_report(report or {})
        self.problems = list((report or {}).get('problems', []))        # the backend's own notes on routes it could not keep clean
        self.routes = {r.get('id'): r for r in (report or {}).get('routes', [])}   # the router's own measures, by arrow
        self.reload = self._norm_reload(reload or {})
        self.svg_text = svg_text
        self._scene = None

    # ---- normalization of the backend's files (the Octet backend's report.json and reload.json, docs/backend.md)
    def _norm_report(self, rep):
        out = {'atoms': {}, 'bonds': [], 'curved': [], 'numbers': [], 'charges': [], 'lone_pairs': [], 'texts': [], 'pieces': {},
               'timings_s': rep.get('timings_s') or {}, 'font': rep.get('font_check')}
        for ref, a in (rep.get('atoms') or {}).items():
            out['atoms'][ref] = {'xy': (float(a['x_pt']), float(a['y_pt'])), 'box': _box(a.get('label_box_pt'))}
        out['radicals'] = copy.deepcopy(rep.get('radicals') or [])
        for b in rep.get('bonds') or []:
            if b.get('hidden_h'):
                continue
            if b.get('hbond') or b.get('order') == 0:          # hydrogen bonds are listed with the bonds, order 0
                continue
            out['bonds'].append({'key': tuple(sorted((b['a'], b['b']))), 'a': b['a'], 'b': b['b'],
                                 'length': _num(b.get('length_pt')), 'visible': _num(b.get('visible_line_pt')),
                                 'lengthened': bool(b.get('lengthened')),
                                 'stretched_for': b.get('stretched_for'), 'stretch_ratio': _num(b.get('stretch_ratio'))})
        for c in rep.get('curved') or []:
            out['curved'].append({'id': c.get('id'), 'start': _pt(c.get('start_pt')), 'end': _pt(c.get('end_pt')),
                                  'start_ref': _refs(c.get('start_ref')), 'end_ref': _refs(c.get('end_ref')),
                                  'length': _num(c.get('length_pt'))})
        for n in rep.get('numbers') or []:
            out['numbers'].append({'ref': n.get('ref'), 'text': n.get('text'), 'box': _box(n.get('box_pt')),
                                   'size': _num(n.get('size_pt'))})
        for pair in rep.get('lone_pairs') or []:
            out['lone_pairs'].append({'ref': pair.get('ref'), 'center': _pt(pair.get('center_pt')),
                                      'radius': _num(pair.get('radius_pt'), .09 * self.size), 'dots': [_pt(p) for p in pair.get('dots_pt', [])]})
        for c in rep.get('charges') or []:
            out['charges'].append({'ref': c.get('ref'), 'kind': c.get('kind'), 'center': _pt(c.get('center_pt')),
                                   'outer_d': _num(c.get('outer_d_pt')), 'box': _box(c.get('box_pt')), 'text': c.get('text')})
        for t in rep.get('texts') or []:
            if t.get('role') == 'number':                        # numbers are read from "numbers"
                continue
            out['texts'].append({'text': t.get('text'), 'box': _box(t.get('box_pt')), 'role': t.get('role'), 'ref': t.get('ref'),
                                 'numbered_atom': t.get('numbered_atom')})
        for p in rep.get('label_pieces') or []:                  # glyph ink of each piece of an atom label
            box = _box(p.get('box_pt'))
            if p.get('ref') and box:
                out['pieces'].setdefault(p['ref'], []).append({'text': p.get('text') or '', 'box': box, 'size': _num(p.get('size_pt'))})
        return out

    def _norm_reload(self, rl, nested=False):
        out = {'atoms': {}, 'bonds': {}, 'arrows': [], 'numbers': [], 'captions': [], 'present': bool(rl),
               'lost': _lost_count(rl.get('lost')), 'lost_raw': rl.get('lost') or None, 'cdxml': None,
               'boxes': copy.deepcopy(rl.get('boxes') or [])}
        out['hbonds'] = copy.deepcopy(rl.get('hbonds') or [])
        out['delocalized'] = copy.deepcopy(rl.get('delocalized') or [])
        out['newman'] = copy.deepcopy(rl.get('newman') or [])
        for a in rl.get('atoms') or []:
            h = a.get('h')
            out['atoms'][a['ref']] = {'el': a.get('el'), 'label': a.get('text'),
                                 'charge': int(a.get('charge') or 0), 'circled': a.get('circled'), 'h': None if h is None else int(h),
                                 'color': norm_color(a.get('color')), 'kind': a.get('kind'),
                                 'shown': a.get('shown'), 'x': a.get('x'), 'y': a.get('y'), 'pairs': int(a.get('pairs') or 0),
                                 **{key: a.get(key) for key in ('isotope', 'radical', 'hidden_h', 'center', 'oxidation')}}
        for b in rl.get('bonds') or []:
            out['bonds'][tuple(sorted((b['a'], b['b'])))] = {'order': _num(b.get('order')), 'style': b.get('style', 'plain'),
                                                         'color': norm_color(b.get('color')),
                                                         'first': b['a']}   # the narrow end of a wedge or hash
        # arrows: Octet's reload lists "curved" (kind curved | fishhook; heads "start" and "end") and "straight"
        for a in rl.get('curved') or []:
            okind = a.get('kind') or 'curved'
            out['arrows'].append({'kind': 'curved', 'okind': okind, 'id': a.get('id'),
                                  'head': a.get('end') or ('half' if okind == 'fishhook' else 'full'),
                                  'tail': a.get('start') or 'none', 'color': norm_color(a.get('color', '#000000'))})
        for a in rl.get('straight') or []:
            out['arrows'].append({'kind': a.get('kind') or 'reaction', 'okind': a.get('kind'), 'id': a.get('id'),
                                  'segments': copy.deepcopy(a.get('segments') or []),
                                  'head': a.get('head') or 'full', 'tail': 'none',
                                  'coords': tuple(_num(a.get(k)) for k in ('x1', 'y1', 'x2', 'y2')),
                                  'color': norm_color(a.get('color', '#000000'))})
        for n in rl.get('numbers') or []:
            out['numbers'].append({'ref': n.get('ref'), 'text': n.get('text'), 'size': _num(n.get('size'))})
        for c in rl.get('captions') or []:
            out['captions'].append({'text': c.get('text'), 'role': c.get('role'), 'size': _num(c.get('size')),
                                    'color': norm_color(c.get('color')), 'x': c.get('x'), 'y': c.get('y')})
        if not nested and isinstance(rl.get('cdxml_only'), dict):
            out['cdxml'] = self._norm_reload(rl['cdxml_only'], nested=True)
        return out

    # ---- geometry in points
    def xy(self, ref):
        a = self.report['atoms'].get(ref)
        if a:
            return a['xy']
        r = self.atoms[ref]
        return (r['x'] * self.bond_pt, r['y'] * self.bond_pt)

    def label_box(self, ref):
        a = self.report['atoms'].get(ref)
        return a['box'] if a else None

    def label_parts(self, ref):
        """Glyph-ink boxes of an atom's label: its pieces (C, H, 3 of CH3) when the report lists them, else the label box."""
        pieces = self.report['pieces'].get(ref)
        if pieces:
            return [p['box'] for p in pieces]
        box = self.label_box(ref)
        return [box] if box else []

    def gap_to_atom(self, box, ref):
        """Gap from a box to an atom as a reader sees it: to the nearest glyph of its label, or to its point."""
        parts = self.label_parts(ref) if self.labeled(ref) else []
        if parts:
            return min(box_gap(box, b) for b in parts)
        return pt_box_gap(self.xy(ref), box)

    def symbol_box(self, ref):
        """Box of the element symbol letter(s) of a labeled atom, or None for a skeletal atom: the glyph ink of the
        label piece that is the symbol (the report's label_pieces), else an estimate centered on the atom."""
        a = self.atoms[ref]
        if not a.get('label') or not self.label_box(ref):
            return None
        x, y = self.xy(ref)
        pieces = self.report['pieces'].get(ref) or []
        cands = [p for p in pieces if p['text'] == a['el']] if a.get('kind', 'atom') == 'atom' else pieces
        if cands:
            return min(cands, key=lambda p: pt_box_gap((x, y), p['box']))['box']
        sym = a['el'] if a.get('kind', 'atom') == 'atom' else a['label'][:1]
        w = sum(_ARIAL.get(ch, 600) for ch in sym) / 1000.0 * self.size
        h = CAP * self.size
        return (x - w / 2, y - h / 2, x + w / 2, y + h / 2)

    def labeled(self, ref):
        return bool(self.atoms[ref].get('label'))

    def scene(self):
        if self._scene is None:
            self._scene = read_svg_ink(self.svg_text) if self.svg_text else {'bonds': [], 'arrows': [], 'marks': []}
            self._assign_ink()
        return self._scene

    def _assign_ink(self):
        """Give every ink polygon an owner, including measured radical dots."""
        sc = self._scene
        circles = [(c['ref'], c['center'], (c['outer_d'] or 7.4) / 2.0) for c in self.report['charges'] if c['kind'] == 'circle' and c['center']]
        segs = [((b['a'], b['b']), self.xy(b['a']), self.xy(b['b'])) for b in self.bonds if b['a'] in self.atoms and b['b'] in self.atoms]
        companions = {(b['a'], b['b']) for b in self.bonds if b.get('style') == '1.5'}
        spacing = self.bond_pt * float(self.style['double_spacing'])
        hsegs = [(h, self.xy(h[0]), self.xy(h[1])) for h in self.hbonds if h[0] in self.atoms and h[1] in self.atoms]
        ink = sc['bonds'] + sc['marks']
        centers = [(sum(p[0] for p in s.pts) / len(s.pts), sum(p[1] for p in s.pts) / len(s.pts)) for s in ink]
        points = _boxes([(cx, cy, cx, cy) for cx, cy in centers])
        # the center lines a center may lie near (within the limit of the box around each line), measured exactly below
        near_bonds = _near_pairs(points, _boxes([_seg_box(p, q) for _, p, q in segs]), 0.3 * self.bond_pt)
        near_hbonds = _near_pairs(points, _boxes([_seg_box(p, q) for _, p, q in hsegs]), 0.15 * self.bond_pt)
        for s, (cx, cy), bond_rows, hbond_rows in zip(ink, centers, near_bonds, near_hbonds):
            s.owner = None
            if s.cls == 'mark':
                for mark in self.report['radicals']:
                    if mark.get('center_pt') and math.dist((cx, cy), mark['center_pt']) <= mark['radius_pt'] + 0.6:
                        s.owner = ('radical', mark['ref'])
                        break
            if s.owner:
                continue
            for ref, c, r in circles:
                if math.hypot(cx - c[0], cy - c[1]) <= r + 0.6:
                    s.owner = ('charge', ref)
                    break
            if s.owner:
                continue
            best = None
            for key, p, q in (segs[i] for i in bond_rows):
                d = co.dist_pt_seg(cx, cy, p[0], p[1], q[0], q[1])
                # The inner stroke at a shared corner can be closer to a different axis.
                # Match its full projected width and offset, never just the centroid.
                if key in companions and p != q and abs(d - spacing) < .25:
                    lo, hi, off, width, _ = _axis_rows(p, q, [s])[0]
                    if lo >= -.01 and hi <= math.dist(p, q) + .01 and width <= float(self.style['line_width_pt']) + .2:
                        d = min(d, abs(abs(off) - spacing))
                if d < 0.3 * self.bond_pt and (best is None or d < best[0]):
                    best = (d, ('bond', key))
            for key, p, q in (hsegs[i] for i in hbond_rows):
                d = co.dist_pt_seg(cx, cy, p[0], p[1], q[0], q[1])
                if d < 0.15 * self.bond_pt and (best is None or d < best[0]):
                    best = (d, ('hbond', key))
            if best:
                s.owner = best[1]
                continue
            for ref in self.lone_pairs:
                if ref in self.atoms and math.hypot(cx - self.xy(ref)[0], cy - self.xy(ref)[1]) < 0.9 * self.bond_pt:
                    s.owner = ('lone_pair', ref)
                    break

    def texts(self):
        """[(owner, kind, text, box)]: atom labels by glyph piece (owner = atom ref), numbers (owner = atom ref, kind
        'number'), other texts."""
        out = []
        for ref, a in self.report['atoms'].items():
            if a['box'] and ref in self.atoms:
                pieces = self.report['pieces'].get(ref)
                if pieces:
                    out += [(ref, 'label', p['text'], p['box']) for p in pieces]
                else:
                    out.append((ref, 'label', self.atoms[ref].get('label') or '', a['box']))
        for n in self.report['numbers']:
            if n['box']:
                out.append((n['ref'], 'number', n['text'], n['box']))
        residues = self.residue_atoms()
        residue = {label for _, label in residues}
        for t in self.report['texts']:
            if not t['box']:
                continue
            owner = t.get('ref')
            if owner is None and (t.get('role') in ('residue', 'abbrev') or t['text'] in residue):
                owner = self.residue_atom(t, residues)
            if owner is not None and t.get('role') in ('residue', 'abbrev') and any(o == owner and k == 'label' for o, k, _, _ in out):
                continue                                # a residue name the report gives both as a label and as a text
            out.append((owner, 'text', t['text'], t['box']))
        return out

    def residue_atoms(self):
        """[(ref, label)] of the atoms named by a caption beside a bare root vertex: the residue atoms, and the
        abbreviations the drawing writes so because Octet would garble them read to the left (octet_draw.reversed_badly;
        a report text of role abbrev, given to the nearest abbreviation of that text)."""
        out = [(r, a['label']) for r, a in self.atoms.items() if a.get('kind') == 'residue']
        abbrevs = [(r, a['label']) for r, a in self.atoms.items() if a.get('kind') == 'abbrev' and a.get('label')]
        for t in self.report['texts']:
            cands = [r for r, label in abbrevs if label == t['text']] if t.get('role') == 'abbrev' and t['box'] else []
            if cands:
                out.append((min(cands, key=lambda r: pt_box_gap(self.xy(r), t['box'])), t['text']))
        return out

    def caption_abbrevs(self):
        """Refs of the abbreviations written as a caption beside a bare root vertex (residue_atoms)."""
        return {r for r, _ in self.residue_atoms() if self.atoms[r].get('kind') == 'abbrev'}

    def residue_atom(self, t, residues=None):
        """The atom a residue name (a text of the report) belongs to: the nearest residue atom of that name, or None.
        residues: residue_atoms(), when the caller has it."""
        cands = [r for r, label in (self.residue_atoms() if residues is None else residues) if label == t['text']]
        return min(cands, key=lambda r: pt_box_gap(self.xy(r), t['box'])) if cands else None


_ARIAL = {'C': 722, 'H': 722, 'N': 722, 'O': 778, 'S': 667, 'P': 667, 'F': 611, 'I': 278, 'B': 667, 'K': 667, 'M': 833,
          'g': 556, 'l': 222, 'a': 556, 'r': 333, 'e': 556, 'i': 222, 'n': 556, 'u': 556, 'E': 667, 'A': 667, 'd': 556, 'o': 556}


def read_svg_ink(svg_text):
    """Bond ink, marks and arrows of the backend's SVG, in points: {'bonds': [Shape], 'marks': [Shape], 'arrows':
    [(id, [Shape])]}.  Every drawn path carries data-role (bond | mark | arrow); texts are read from the report."""
    try:
        root = ET.fromstring(svg_text.encode('utf-8'))
    except ET.ParseError as e:
        raise InputError('cannot parse the SVG: %s' % e)
    vb = co.nums(root.get('viewBox'))
    # The report measures the editable drawing, before the SVG viewport is fitted for print.
    w_pt = co.length_pt(root.get('data-native-width', root.get('width')))
    k = (w_pt / vb[2]) if (len(vb) == 4 and vb[2] and w_pt) else 0.75
    out = {'bonds': [], 'marks': []}
    arrows = {}

    def walk(el, scale):
        for ch in el:
            tag = co.local(ch.tag)
            if tag == 'g':
                walk(ch, scale * co.group_scale(ch.get('transform')))
            if tag != 'path':
                continue
            role, shapes = ch.get('data-role'), []
            for pts, closed in co.parse_path(ch.get('d')):
                q = [(x * scale * k, y * scale * k) for x, y in pts]
                if closed and len(q) > 2:
                    shapes.append(co.Shape(role, 'poly', q, True, True, 0.0, ''))
                else:
                    shapes.append(co.Shape(role, 'line', q, False, False, 0.3, ''))
            if role == 'arrow':
                arrows.setdefault(ch.get('data-id'), []).extend(shapes)
            else:
                out['marks' if role == 'mark' else 'bonds'].extend(shapes)
    walk(root, 1.0)
    out['arrows'] = list(arrows.items())
    return out


# ------------------------------------------------------------------------------------------ detectors
TEXT_APART_BONDS = 0.6      # least white space between two names (texts, residue names), in bond lengths; the layout
                            # keeps 0.8 (layout.TEXT_APART)


def _same_line(a, b):
    return min(a[3], b[3]) - max(a[1], b[1]) >= 0.6 * min(a[3] - a[1], b[3] - b[1])


def folded_h_boxes(fig):
    return {(ref, tuple(box)) for ref, kind, text, box in fig.texts()
            if kind == 'label' and text == 'H' and ref and fig.atoms[ref]['el'] != 'H'}


def separate_labels(shared, a, b, folded):
    # A shared neighbour fixes the angle, but O beside HN on one line can read as OH.
    return not shared or (folded and _same_line(a, b))


def det_overlap_text_text(f):
    items = f.texts()
    out = []
    # two names close together read as naming one molecule
    # (a free text and any other name, or residue names of two molecules; residue names of one molecule each sit at
    # the end of their own bond)
    names = [t for t in f.report['texts'] if t['box'] and t.get('role') in ('residue', 'text') and t['text'] != '+']
    residues = f.residue_atoms()
    owners = [f.residue_atom(t, residues) if t.get('role') == 'residue' else None for t in names]   # a residue name's atom
    seen = set()
    for (a, oa), (b, ob) in itertools.combinations(zip(names, owners), 2):
        g = box_gap(a['box'], b['box'])
        if oa and ob and oa.rsplit(':', 1)[0] == ob.rsplit(':', 1)[0]:
            continue
        if a['text'] != b['text'] and 0 <= g < TEXT_APART_BONDS * f.bond_pt and (a['text'], b['text']) not in seen:
            seen.add((a['text'], b['text']))          # once per pair of names, as in its first panel
            out.append(Finding('names %r%s and %r%s stand %.1f pt apart, closer than %.1f pt: which name labels which group '
                       'is unclear' % (a['text'], ' (%s)' % oa if oa else '', b['text'], ' (%s)' % ob if ob else '', g,
                                       TEXT_APART_BONDS * f.bond_pt), kind='names', arrows=(), texts=[a['text'], b['text']],
                               atoms=[r for r in (oa, ob) if r], value=g, threshold=TEXT_APART_BONDS * f.bond_pt))
    boxes = _boxes([box for _, _, _, box in items])
    for i, cands in enumerate(_near_pairs(boxes, boxes, 0.0)):      # boxes that overlap (box_gap < 0) are among these
        for j in (j for j in cands if j > i):
            (oa, ka, ta, ba), (ob, kb, tb, bb) = items[i], items[j]
            if oa is not None and oa == ob and ka == kb == 'label':
                continue
            g = box_gap(ba, bb)
            if g < 0:
                out.append(Finding('%s %r%s and %s %r%s overlap by %.2f pt' % (
                    ka, ta, ' (' + oa + ')' if oa else '', kb, tb, ' (' + ob + ')' if ob else '', -g),
                    atoms=[r for r in (oa, ob) if r], arrows=(),
                    texts=[t for k, t in ((ka, ta), (kb, tb)) if k == 'text'], value=-g, kind='overlap'))
    # the letters of two atoms of one panel that are neither bonded to each other nor bonded to one atom (the two O of a
    # carboxylate, whose gap the bond angle sets): LETTER_CLEAR_PT apart
    bonded = {frozenset((b['a'], b['b'])) for b in f.bonds}
    nbr = collections.defaultdict(set)
    for b in f.bonds:
        nbr[b['a']].add(b['b'])
        nbr[b['b']].add(b['a'])
    labels = [(o, t, b) for o, k, t, b in items if k == 'label' and o]
    hydrogens = folded_h_boxes(f)
    near = {}
    for i, (oa, ta, ba) in enumerate(labels):
        for ob, tb, bb in labels[i + 1:]:
            if oa == ob or frozenset((oa, ob)) in bonded or oa.split('.', 1)[0] != ob.split('.', 1)[0]:
                continue
            if not separate_labels(nbr[oa] & nbr[ob], ba, bb, (oa, ba) in hydrogens or (ob, bb) in hydrogens):
                continue
            g = box_gap(ba, bb)
            if 0 <= g < LETTER_CLEAR_PT:
                key = tuple(sorted((oa, ob)))
                if g < near.get(key, (LETTER_CLEAR_PT, ''))[0]:
                    near[key] = (g, Finding('labels %r (%s) and %r (%s) stand %.2f pt apart, closer than %.1f pt' % (
                        ta, oa, tb, ob, g, LETTER_CLEAR_PT), atoms=(oa, ob), value=g, threshold=LETTER_CLEAR_PT, kind='letters near'))
    out += [m for _, m in sorted(near.values())]
    return out


def _own_ink(owner, s):
    """Ink that may approach its own atom label, including its radical dots."""
    if owner is None or s.owner is None:
        return False
    kind, key = s.owner
    if kind == 'bond':
        return owner in key
    if kind in ('charge', 'lone_pair', 'radical'):
        return key == owner
    if kind == 'hbond':
        return owner in key
    return False


def radical_on_extension(base, tip, radical, bond):
    """A bare bond end pointing straight at a nearby radical can read as a closed ring.
    Measure in the caller's units (bond lengths in layout, points in the drawing)."""
    return math.dist(tip, radical) < bond and adiff(angle_of(base, tip), angle_of(tip, radical)) <= ANGLE_TOL


def det_overlap_text_bond(f):
    sc = f.scene()
    ink = sc['bonds'] + sc['marks']
    texts = [(owner, kind, text, box_shape(box)) for owner, kind, text, box in f.texts()
             if kind != 'number']                       # numbers: number_clear (stricter)
    out = []
    # a clearance of 0 or less needs overlapping bboxes
    for (owner, kind, text, tb), cands in zip(texts, _near_pairs(_boxes([t[3] for t in texts]), _boxes(ink), 0.0)):
        for s in (ink[i] for i in cands):
            if _own_ink(owner, s):
                continue
            c = shape_clear(tb, s)
            if c <= 0.0:
                out.append(Finding('%s %r%s touches %s (%.2f pt)' % (kind, text, ' (' + owner + ')' if owner else '', _ink_name(s), c),
                                   atoms=((owner,) if owner else ()) + _ink_atoms(s), arrows=(), hbonds=_ink_hbonds(s),
                                   texts=[text] if kind == 'text' else [], value=c, kind='touch'))
    # an atom's letters and a bond of its molecule that ends neither at the atom nor at an atom bonded to it:
    # LETTER_CLEAR_PT apart (a charge sign is not a letter; a transition state, drawn in perspective, is exempt as in
    # det_bond_crossing)
    nbr = collections.defaultdict(set)
    for b in f.bonds:
        nbr[b['a']].add(b['b'])
        nbr[b['b']].add(b['a'])
    bonds = [s for s in sc['bonds'] if s.owner and s.owner[0] == 'bond']
    near = {}
    for owner, kind, text, box in f.texts():
        if kind != 'label' or not owner or not any(ch.isalpha() for ch in text) or f.atoms.get(owner, {}).get('ts'):
            continue
        tb, sid = box_shape(box), owner.rsplit(':', 1)[0]
        for s in bonds:
            a, b = s.owner[1]
            if a.rsplit(':', 1)[0] != sid or owner in (a, b) or a in nbr[owner] or b in nbr[owner]:
                continue
            if _far(s.bbox, tb.bbox, LETTER_CLEAR_PT):
                continue
            c = shape_clear(tb, s)
            if 0.0 < c < LETTER_CLEAR_PT and c < near.get((owner, a, b), (LETTER_CLEAR_PT, ''))[0]:
                near[(owner, a, b)] = (c, Finding('label %r (%s) stands %.2f pt from bond %s-%s, closer than %.1f pt' % (
                    text, owner, c, a, b, LETTER_CLEAR_PT), atoms=(owner, a, b), value=c, threshold=LETTER_CLEAR_PT, kind='letters near'))
    out += [m for _, m in sorted(near.values())]
    for ref, atom in f.atoms.items():
        if not atom.get('radical') or atom.get('ts'):
            continue
        for tip, ends in nbr.items():
            if len(ends) != 1 or f.labeled(tip) or f.atoms[tip]['el'] != 'C' or f.atoms[tip]['species'] != atom['species']:
                continue
            base, = ends
            if ref != base and radical_on_extension(f.xy(base), f.xy(tip), f.xy(ref), f.bond_pt):
                out.append(Finding('bond %s-%s points at radical %s and looks like a ring closure' % (base, tip, ref),
                                   atoms=(ref, base, tip), kind='radical near bond end'))
    return out


def _ink_hbonds(shape):
    return (shape.owner[1],) if shape.owner and shape.owner[0] == 'hbond' else ()


def _ink_atoms(shape):
    if not shape.owner:
        return ()
    key = shape.owner[1]
    return key if isinstance(key, tuple) else (key,)


def _ink_name(s):
    if s.owner is None:
        return 'ink near (%.1f, %.1f)' % (s.pts[0][0], s.pts[0][1])
    kind, key = s.owner
    return '%s %s' % (kind, '-'.join(key) if isinstance(key, tuple) else key)


def det_overlap_arrow_text(f):
    sc = f.scene()
    out = []
    texts = [(owner, kind, text, box_shape(box)) for owner, kind, text, box in f.texts()]
    text_boxes = _boxes([t[-1] for t in texts])
    for aid, shapes in sc['arrows']:
        box = _union_bbox(shapes)
        for owner, kind, text, tb in (texts[i] for i in _near(text_boxes, box, 1.0)) if box else texts:
            if _far(box, tb.bbox, 1.0):
                continue
            c = min(shape_clear(s, tb, overlap_only=True) for s in shapes)
            if c <= 0.0:
                out.append(Finding('arrow %s touches %s %r (%.2f pt)' % (aid, kind, text, c), arrows=[aid],
                                   atoms=[owner] if owner else [], texts=[text] if kind == 'text' else [], value=c, kind=kind))
    return out


def _arrow_hbond(f, aid):
    """The two atoms a curved arrow joins when it runs from one atom to another atom or to the gap between it and
    another (a proton taken across a hydrogen bond): a hydrogen bond between those same two atoms meets the arrow at
    both its ends, so their contact cannot be avoided.  None for other arrows."""
    arrow = next((c for c in f.curved if c['id'] == aid), None)
    if arrow is None or arrow['from'].get('kind') != 'atom' or arrow['to'].get('kind') not in ('atom', 'gap'):
        return None
    atoms = frozenset(arrow['from']['refs']) | frozenset(arrow['to']['refs'])
    return atoms if len(atoms) == 2 else None


def _arrow_pivot(f, aid):
    """The atom a local curved arrow turns about (a bond to one of its own atoms, an atom's pair into one of its own bonds,
    or a bond into a bond sharing an atom with it); None for other arrows."""
    arrow = next((c for c in f.curved if c['id'] == aid), None)
    # A forming bond mentions the donor too, but has no drawn line at
    # which the arrow must turn. Its path must clear the donor's bonds.
    if arrow is None or any(arrow[end].get('kind') not in ('atom', 'bond') for end in ('from', 'to')):
        return None
    a, b = set(arrow['from'].get('refs') or []), set(arrow['to'].get('refs') or [])
    shared = a & b
    return next(iter(shared)) if len(shared) == 1 and max(len(a), len(b)) == 2 else None


CROSS_DEG = RULES['CROSS_DEG'] # a curved arrow's body may cross the line of a bond or a hydrogen bond at this angle or more,
CROSS_END = RULES['CROSS_END'] # through the middle of the line (this fraction of it from either atom), with no letter within
CROSS_TEXT_PT = RULES['CROSS_TEXT_PT'] # this of the crossing; plain lines only (a wedge, hash or wavy bond is never crossed)


def _seg_cross(u, v, p, q):
    """(fraction along p-q, angle in degrees, point) where segment u-v properly crosses segment p-q, else None."""
    d1, d2 = (v[0] - u[0], v[1] - u[1]), (q[0] - p[0], q[1] - p[1])
    den = d1[0] * d2[1] - d1[1] * d2[0]
    if abs(den) < 1e-12:
        return None
    w = (p[0] - u[0], p[1] - u[1])
    s_ = (w[0] * d2[1] - w[1] * d2[0]) / den
    t = (w[0] * d1[1] - w[1] * d1[0]) / den
    if not (0.0 <= s_ < 1.0 and 0.0 < t < 1.0):
        return None
    c = abs(d1[0] * d2[0] + d1[1] * d2[1]) / (math.hypot(*d1) * math.hypot(*d2) or 1.0)
    return t, math.degrees(math.acos(min(1.0, c))), (u[0] + s_ * d1[0], u[1] + s_ * d1[1])


ALONG_DEG = RULES['ALONG_DEG']      # a curved arrow that runs nearly parallel to and close to a line that is not its
ALONG_NEAR = RULES['ALONG_NEAR']    # own, over part of its body, reads as part of that line (a contact)
ALONG_LEN = RULES['ALONG_LEN']
ALONG_BODY = RULES['ALONG_BODY']


def _runs_along(f, aid, shapes):
    """[(ink, length in pt)]: bond lines that curved arrow aid runs along (ALONG_*): its course, from the middles of its
    stroke pieces to its end, stays nearly parallel to and close to the line of a bond not between its own atoms, and
    not only along its head (a head that alone lies beside a line still points at its atom)."""
    c = next((x for x in f.report['curved'] if x['id'] == aid), None)
    arrow = next((x for x in f.curved if x['id'] == aid), None)
    if not c or not c.get('end') or not arrow:
        return []
    own = set(arrow['from'].get('refs') or []) | set(arrow['to'].get('refs') or [])
    end = tuple(c['end'])
    body = [s for s in shapes if not (s.closed and any(math.dist(q, end) < 0.1 for q in s.pts))]
    course = [(sum(p[0] for p in s.pts) / len(s.pts), sum(p[1] for p in s.pts) / len(s.pts)) for s in body] + [end]
    near, need = ALONG_NEAR * f.bond_pt, ALONG_LEN * f.bond_pt
    box = _union_bbox(shapes)
    out = []
    for s in f.scene()['bonds']:
        if not s.owner or s.owner[0] != 'bond' or set(s.owner[1]) <= own or (box and _far(box, s.bbox, near)):
            continue
        p, q = s.ends()[1]
        lq = math.dist(p, q)
        if lq < 1e-6:
            continue
        run = on_body = 0.0
        steps = list(zip(course, course[1:]))
        for j, (u, v) in enumerate(steps):
            lu = math.dist(u, v)
            if lu < 1e-6:
                continue
            cos = abs((v[0] - u[0]) * (q[0] - p[0]) + (v[1] - u[1]) * (q[1] - p[1])) / (lu * lq)
            if math.degrees(math.acos(min(1.0, cos))) > ALONG_DEG:
                continue
            k = 4
            for i in range(k):
                m = (u[0] + (i + 0.5) / k * (v[0] - u[0]), u[1] + (i + 0.5) / k * (v[1] - u[1]))
                t = ((m[0] - p[0]) * (q[0] - p[0]) + (m[1] - p[1]) * (q[1] - p[1])) / (lq * lq)
                if 0.0 <= t <= 1.0 and co.dist_pt_seg(m[0], m[1], p[0], p[1], q[0], q[1]) < near:
                    run += lu / k
                    on_body += lu / k if j < len(steps) - 1 else 0.0
        if run >= need and on_body >= ALONG_BODY * f.bond_pt:
            out.append((s, run))
    return out


def _arrow_crossings(f, aid, shapes):
    """{(kind, frozenset of its atoms): (point, angle)} of the lines of bonds and hydrogen bonds the body of curved arrow
    aid crosses cleanly: once, through the middle of the line, at CROSS_DEG or more, no letter near the crossing.
    The body's center line runs through the middles of its stroke pieces; the head is not part of it."""
    cache = f.__dict__.setdefault('_crossings', {})
    if aid in cache:
        return cache[aid]
    c = next((x for x in f.report['curved'] if x['id'] == aid), None)
    out = {}
    end = tuple(c['end']) if c and c.get('end') else None
    body = [s for s in shapes if not (end and s.closed and any(math.dist(q, end) < 0.1 for q in s.pts))]
    mids = [(sum(p[0] for p in s.pts) / len(s.pts), sum(p[1] for p in s.pts) / len(s.pts)) for s in body]
    lines = [('bond', (b['a'], b['b'])) for b in f.bonds if b.get('style') not in ('wedge', 'hash', 'wavy')] \
        + [('hbond', tuple(h)) for h in f.hbonds]
    texts = [box for _, _, _, box in f.texts()]
    for kind, key in lines:
        if key[0] not in f.atoms or key[1] not in f.atoms:
            continue
        p, q = f.xy(key[0]), f.xy(key[1])
        hits = [h for h in (_seg_cross(mids[k], mids[k + 1], p, q) for k in range(len(mids) - 1)) if h]
        if len(hits) != 1:
            continue
        t, ang, x = hits[0]
        if not (CROSS_END <= t <= 1 - CROSS_END and ang >= CROSS_DEG and all(pt_box_gap(x, b) >= CROSS_TEXT_PT for b in texts)):
            continue
        # Labels trim the strokes before the atom centre. A crossing of the atom axis
        # can just graze a stroke tip, especially on one side of a double bond.
        if kind == 'bond':
            axes = (s.ends()[1] for s in f.scene()['bonds'] if s.owner == (kind, key))
            if any(sum(_seg_cross(u, v, a, b) is not None for u, v in zip(mids, mids[1:])) != 1
                   for a, b in axes if a != b):
                continue
        out[(kind, frozenset(key))] = (x, ang)
    cache[aid] = out
    return out


def _body_line(f, aid):
    """The center line of curved arrow aid's body: the middles of its stroke pieces, the head left out (as
    _arrow_crossings takes it)."""
    shapes = next((s for a, s in f.scene()['arrows'] if a == aid), [])
    c = next((x for x in f.report['curved'] if x['id'] == aid), None)
    end = tuple(c['end']) if c and c.get('end') else None
    body = [s for s in shapes if not (end and s.closed and any(math.dist(q, end) < 0.1 for q in s.pts))]
    return [(sum(p[0] for p in s.pts) / len(s.pts), sum(p[1] for p in s.pts) / len(s.pts)) for s in body]


def _crossing_piece(f, aid, shapes, piece, s):
    """True when the contact of arrow piece with ink s belongs to a clean crossing of s's line: s is a bond's or a
    hydrogen bond's ink, the arrow crosses that line cleanly and the piece lies at the crossing.  The head never does."""
    if not s.owner or s.owner[0] not in ('bond', 'hbond'):
        return False
    hit = _arrow_crossings(f, aid, shapes).get((s.owner[0], frozenset(s.owner[1])))
    if not hit:
        return False
    c = next((x for x in f.report['curved'] if x['id'] == aid), None)
    if c and c.get('end') and piece.closed and any(math.dist(q, tuple(c['end'])) < 0.1 for q in piece.pts):
        return False
    mid = (sum(p[0] for p in piece.pts) / len(piece.pts), sum(p[1] for p in piece.pts) / len(piece.pts))
    return math.dist(mid, hit[0]) <= 2.0 / math.sin(math.radians(hit[1])) + 2.0


def det_overlap_arrow_bond(f):
    sc = f.scene()
    ink = sc['bonds'] + sc['marks']
    ink_boxes = _boxes(ink)
    out = []
    for aid, shapes in sc['arrows']:
        box = _union_bbox(shapes)
        joined = _arrow_hbond(f, aid)
        pivot = _arrow_pivot(f, aid)
        contacts = set()

        def contact(shape, gap):
            refs = _ink_atoms(shape)
            contacts.add(shape.owner)
            if pivot and shape.owner and shape.owner[0] == 'bond' and pivot in refs:
                # A local hook cannot clear a second bond on its concave side.
                return Finding('arrow %s crosses %s at its own atom %s (%.2f pt)' % (aid, _ink_name(shape), pivot, gap),
                               kind='own crossing', warning=True, arrows=[aid], atoms=refs, value=gap, exception='own atom')
            return Finding('arrow %s touches %s (%.2f pt)' % (aid, _ink_name(shape), gap), atoms=refs,
                           arrows=[aid], value=gap, hbonds=_ink_hbonds(shape), kind=shape.owner[0] if shape.owner else 'ink')

        # a clearance of 0 or less needs overlapping bboxes: only those pieces and ink are measured (99 for the rest)
        for s in (ink[i] for i in _near(ink_boxes, box, 0.0)) if box else ink:
            if joined and s.owner and s.owner[0] == 'hbond' and frozenset(s.owner[1]) == joined:
                continue                            # the hydrogen bond the arrow runs along, between its own two ends
            c = min([shape_clear(a, s, overlap_only=True) for a in shapes if not _far(a.bbox, s.bbox, SLACK)
                     and not _crossing_piece(f, aid, shapes, a, s)] or [99.0 for _ in shapes[:1]])
            if c <= 0.0:
                out.append(contact(s, c))
        # a hashed bond is read as its whole outline: an arrow that slips between its strokes still runs over the bond
        arrow = next((x for x in f.curved if x['id'] == aid), None)
        ends = [set(arrow[k].get('refs') or []) for k in ('from', 'to')] if arrow else []
        for key, hull in _hash_hulls(f):
            if set(key) in ends or hull.owner in contacts:
                continue                                # the arrow's own bond, or a contact named above already
            c = min([shape_clear(a, hull, overlap_only=True) for a in shapes if not _far(a.bbox, hull.bbox, SLACK)] or [99.0])
            if c <= 0.0:
                out.append(contact(hull, c))
        # an arrow that runs close beside a line, nearly parallel to it, reads as a second line of that bond
        for s, run in _runs_along(f, aid, shapes):
            if s.owner not in contacts:
                contacts.add(s.owner)
                out.append(Finding('arrow %s runs along %s for %.1f pt' % (aid, _ink_name(s), run),
                                   kind='parallel', atoms=_ink_atoms(s), hbonds=_ink_hbonds(s), arrows=[aid], value=run))
    return out


def _hash_hulls(f):
    """[(bond atoms, Shape)]: the hull of the strokes of each hashed bond drawn with two strokes or more."""
    cache = f.__dict__.setdefault('_hash_hulls', None)
    if cache is not None:
        return cache
    hashed = {frozenset((b['a'], b['b'])): (b['a'], b['b']) for b in f.bonds if b.get('style') == 'hash'}
    pieces = {}
    for s in f.scene()['bonds']:
        if s.owner and s.owner[0] == 'bond' and frozenset(s.owner[1]) in hashed:
            pieces.setdefault(frozenset(s.owner[1]), []).append(s)
    out = []
    for k, part in pieces.items():
        if len(part) < 2:
            continue
        pts = sorted({v for s in part for v in s.pts})

        def half(seq):
            h = []
            for p in seq:
                while len(h) >= 2 and (h[-1][0] - h[-2][0]) * (p[1] - h[-2][1]) - (h[-1][1] - h[-2][1]) * (p[0] - h[-2][0]) <= 0:
                    h.pop()
                h.append(p)
            return h
        hull = half(pts)[:-1] + half(pts[::-1])[:-1]
        shape = co.Shape('bond', 'poly', hull, True, True, 0.0, 'hashed bond')
        shape.owner = ('bond', hashed[k])
        out.append((hashed[k], shape))
    f._hash_hulls = out
    return out


SHORT_ARC_BONDS = RULES['SHORT_ARC_BONDS']      # a curved arrow with ends this few bond lengths apart is a short arc
HEADS_APART_BONDS = RULES['HEADS_APART_BONDS']  # the heads of two short arcs stay this many bond lengths apart


def _paired_arcs(a, b):
    """Two curved arrows drawn as a pair: the two fishhooks of one forming bond, or two arrows from one source."""
    if a['from']['kind'] == b['from']['kind'] and set(a['from']['refs']) == set(b['from']['refs']):
        return True
    return a.get('electrons', 2) == 1 and b.get('electrons', 2) == 1 and set(a['to']['refs']) == set(b['to']['refs'])


def _chained(a, b):
    """One curved arrow ends where the other starts: the target of one holds an atom of the other's source."""
    return bool(set(a['to']['refs']) & set(b['from']['refs']) or set(b['to']['refs']) & set(a['from']['refs']))


def _arc_heads(f):
    """Head outline and chord (pt) of every curved arrow, by arrow id."""
    shapes = dict(f.scene()['arrows'])
    out = {}
    for r in f.report['curved']:
        if r['id'] not in shapes or r['start'] is None or r['end'] is None:
            continue
        head = [s for s in shapes[r['id']] if s.closed and len(s.pts) >= 3 and any(math.dist(q, r['end']) < 0.1 for q in s.pts)]
        if head:
            out[r['id']] = (head, math.dist(r['start'], r['end']))
    return out


def det_overlap_arrow_arrow(f):
    arrows = f.scene()['arrows']
    out = []
    boxes = [_union_bbox(shapes) for _, shapes in arrows]
    touching = set()
    for i in range(len(arrows)):
        for j in range(i + 1, len(arrows)):
            if boxes[j] is not None and _far(boxes[i], boxes[j], 1.0):
                continue
            c = min(shape_clear(a, b, overlap_only=True) for a in arrows[i][1] for b in arrows[j][1])
            if c <= 0.0:
                touching.add(frozenset((arrows[i][0], arrows[j][0])))
                out.append(Finding('arrows %s and %s touch (%.2f pt)' % (arrows[i][0], arrows[j][0], c),
                                   arrows=[arrows[i][0], arrows[j][0]], value=c, kind='touch'))
    # two arrows read as one tangle when their heads come close: two short arcs, or two arcs of any length neither of which
    # starts where the other ends (an arrow that starts at the atom another reaches begins beside that head on purpose); a
    # forming bond's fishhooks and arrows that share a source are drawn together on purpose
    heads, arcs = _arc_heads(f), {c['id']: c for c in f.curved}
    limit, short = HEADS_APART_BONDS * f.bond_pt, SHORT_ARC_BONDS * f.bond_pt
    ids = sorted(i for i in heads if i in arcs)
    for i, a in enumerate(ids):
        for b in ids[i + 1:]:
            if frozenset((a, b)) in touching or _paired_arcs(arcs[a], arcs[b]):
                continue
            if not (heads[a][1] < short and heads[b][1] < short) and _chained(arcs[a], arcs[b]):
                continue
            c = min(shape_clear(p, q) for p in heads[a][0] for q in heads[b][0])
            if c < limit:
                out.append(Finding('heads of the arrows %s and %s are %.2f pt apart (%.2f pt needed)' % (a, b, c, limit),
                                   arrows=[a, b], value=c, kind='heads', threshold=limit))
    return out


def _circles(f):
    return [c for c in f.report['charges'] if c['kind'] == 'circle' and c['center'] and c['outer_d']]


def det_overlap_charge(f):
    sc, texts = f.scene(), f.texts()
    ink = sc['bonds'] + sc['marks']
    ink_boxes, text_boxes = _boxes(ink), _boxes([box_shape(box) for _, _, _, box in texts])
    circles = _circles(f)
    out = []
    # only ink, arrows and texts within CHARGE_CLEAR_PT of a circle's bbox can be closer than that
    for c in circles:
        disk = disk_shape(c['center'], c['outer_d'] / 2.0)
        for s in (ink[i] for i in _near(ink_boxes, disk.bbox, LETTER_CLEAR_PT)):
            if s.owner == ('charge', c['ref']):
                continue
            need = LETTER_CLEAR_PT if s.owner and s.owner[0] == 'bond' and c['ref'] not in s.owner[1] else CHARGE_CLEAR_PT
            g = shape_clear(disk, s, overlap_only=True)
            if g < need:
                bond = s.owner and s.owner[0] == 'bond'
                out.append(Finding('circle of %s is %.2f pt from %s' % (c['ref'], g, _ink_name(s)), value=g,
                                   atoms=[c['ref']] + (list(s.owner[1]) if bond else []), hbonds=_ink_hbonds(s), kind='circle-bond' if bond else 'circle'))
        for aid, shapes in sc['arrows']:
            g = _min_clear(disk, shapes, CHARGE_CLEAR_PT)
            if g < CHARGE_CLEAR_PT:
                out.append(Finding('circle of %s is %.2f pt from arrow %s' % (c['ref'], g, aid), atoms=[c['ref']], arrows=[aid],
                                   value=g, kind='circle'))
        for owner, kind, text, box in (texts[i] for i in _near(text_boxes, disk.bbox, LETTER_CLEAR_PT)):
            if owner == c['ref'] and kind == 'label':
                g = shape_clear(disk, box_shape(box), overlap_only=True)
                if g < -CIRCLE_OWN_OVERLAP_PT:
                    out.append('circle of %s overlaps its own label by %.2f pt' % (c['ref'], -g))
                continue
            g = shape_clear(disk, box_shape(box), overlap_only=True)
            if g < (LETTER_CLEAR_PT if kind == 'label' else CHARGE_CLEAR_PT):
                out.append(Finding('circle of %s is %.2f pt from %s %r' % (c['ref'], g, kind, text), atoms=[c['ref']], value=g,
                                   kind='circle'))
        for d in circles:
            if d is not c and d['ref'] > c['ref']:
                g = math.hypot(c['center'][0] - d['center'][0], c['center'][1] - d['center'][1]) - (c['outer_d'] + d['outer_d']) / 2
                if g < CHARGE_CLEAR_PT:
                    out.append('circles of %s and %s are %.2f pt apart' % (c['ref'], d['ref'], g))
    return out


def det_graph(f):
    rl = f.reload
    if not rl['present']:
        return ['reload.json is missing: the saved file was not read back']
    out = []
    for panel in f.resolved['panels']:
        for ring in panel.get('wheland', []):
            owner = next(r for r in ring if f.atoms[r]['charge'] == 1)
            for name, model in _models(f):
                if not model or not set(ring) <= model['atoms'].keys():
                    out.append('%s: incomplete Wheland ring' % name)
                    continue
                points = [(model['atoms'][r]['x'], model['atoms'][r]['y']) for r in ring]
                center = tuple(sum(c) / 6 for c in zip(*points))
                curves = [v for v in model['delocalized'] if v['center'] == owner]
                if (len(curves) != 1 or curves[0]['kind'] != 'curve' or curves[0]['head'] != 'none'
                        or curves[0]['tail'] != 'none' or len(curves[0].get('path', [])) != 5):
                    out.append('%s: missing open five-carbon delocalization curve' % name)
                    continue
                for p, q in zip(points[1:], curves[0]['path']):
                    target = tuple(c + .65 * (v - c) for c, v in zip(center, p))
                    if math.dist(q, target) > .01:
                        out.append('%s: Wheland curve does not follow the five conjugated carbons' % name)
                        break
        for projection in panel.get('projections', []):
            import projections
            out.extend(projections.check(projection, rl))
    want, have = set(f.atoms), set(rl['atoms'])
    if want - have:
        out.append('atoms missing after reload: %s' % sorted(want - have)[:12])
    if have - want:
        out.append('atoms after reload that the figure does not have: %s' % sorted(have - want)[:12])
    captions = f.caption_abbrevs()
    for ref in sorted(want & have):
        a, g = f.atoms[ref], rl['atoms'][ref]
        if g['el'] is not None and g['el'] != a['el']:
            out.append('%s: element %s after reload, %s asked' % (ref, g['el'], a['el']))
        if a.get('kind') == 'abbrev' and ref not in captions and g['label'] != a['label']:
            out.append('%s: label %r after reload, %r asked' % (ref, g['label'], a['label']))
        if a.get('ts') and g['label'] and g['label'] != a.get('label'):
            out.append('%s: TS label %r after reload, %r asked' % (ref, g['label'], a.get('label')))
    out += _residue_names(f, rl, 'after reload')
    for ref, a in sorted(f.atoms.items()):
        if a.get('kind') == 'residue':
            small = [p['text'] for p in f.report['pieces'].get(ref, []) if p['size'] is not None and p['size'] < 0.9 * f.size]
            if small:
                out.append('residue %s (%s) is drawn as an atom label: %s became subscript; a residue name is plain text '
                           'beside its root' % (a['label'], ref, ', '.join(small)))
    wb = {tuple(sorted((b['a'], b['b']))): b for b in f.bonds}
    if set(wb) - set(rl['bonds']):
        out.append('bonds missing after reload: %s' % sorted(set(wb) - set(rl['bonds']))[:8])
    if set(rl['bonds']) - set(wb):
        out.append('bonds after reload that the figure does not have: %s' % sorted(set(rl['bonds']) - set(wb))[:8])
    for key in sorted(set(wb) & set(rl['bonds'])):
        o = rl['bonds'][key]['order']
        if not order_ok(2 if wb[key].get('style') == '1.5' else wb[key]['order'], o):
            out.append('bond %s-%s: order %s after reload, %s asked' % (key[0], key[1], o, wb[key]['order']))
    out += _kekule_doubles(wb, rl['bonds'], 'after reload')
    out += _style_issues(wb, rl['bonds'], 'after reload')
    return out


def _models(f, native='native', cdxml='CDXML'):
    """Layout has only the live model. After export require both independent read-backs."""
    if getattr(f, 'planning', False):
        return (('layout', f.reload),)
    return ((native, f.reload), (cdxml, f.reload.get('cdxml')))


def det_stereochemistry(f):
    out = []
    for when, rl in _models(f, 'after .oct reload', 'CDXML alone'):
        if rl is None or not rl['present']:
            out.append(when + ': no saved structure to check stereochemistry')
            continue
        bonds = [dict(b, a=b['first'], b=next(ref for ref in pair if ref != b['first']))
                 for pair, b in rl['bonds'].items()]
        out += stereo.compare(f.resolved, rl['atoms'], bonds, when)
    return out


def _style_issues(wb, got, when):
    """Wedge, hash and bold bonds as asked (none = plain); a wedge or hash also with its narrow end at the asked atom
    (the resolved bond's "a"; the reloaded bond's first atom)."""
    out = []
    for key in sorted(set(wb) & set(got)):
        b, g = wb[key], got[key]
        want, have = b.get('style') or 'plain', g.get('style') or 'plain'
        want = 'dashed' if want in ('partial', '1.5') else 'plain' if want == 'coord' else want
        if want == 'plain' and have == 'dashed' and float(b['order']) == 1.5:
            continue                                    # an aromatic bond drawn without a Kekule structure (dashed line)
        if have != want:
            out.append('bond %s-%s: %s %s, %s asked' % (key[0], key[1], have, when, want))
        elif want in ('wedge', 'hash') and g.get('first') is not None and g['first'] != b['a']:
            out.append('bond %s-%s: %s with its narrow end at %s %s, at %s asked' % (key[0], key[1], want, g['first'], when, b['a']))
    return out


def order_ok(asked, got):
    """A bond order read back against the one asked.  Order 1.5 (aromatic) is drawn as a Kekule structure (1 or 2;
    Octet draws its own delocalized type as one plain line), so 1, 1.5 and 2 are all accepted for it."""
    if got is None:
        return True
    if float(asked) == 1.5:
        return float(got) in (1.0, 1.5, 2.0)
    return abs(float(got) - float(asked)) <= 1e-6


def _kekule_doubles(wb, got, when):
    """Bonds asked as 1.5 and drawn as 1 or 2: no atom may get two double bonds among them."""
    doubles = collections.Counter()
    for key, b in wb.items():
        g = got.get(key)
        if float(b['order']) == 1.5 and b.get('style') != '1.5' and g and g['order'] is not None and float(g['order']) == 2.0:
            doubles.update(key)
    return ['%s: atom %s has %d double bonds among its aromatic (1.5) bonds %s' % ('order 1.5', r, n, when)
            for r, n in sorted(doubles.items()) if n > 1]


def _residue_names(f, rl, when):
    """Every residue name asked for is in the reloaded file: as a residue caption or as its root atom's text; and every
    abbreviation drawn as a caption (Figure.caption_abbrevs) is there as one."""
    want = collections.Counter(a['label'] for a in f.atoms.values() if a.get('kind') == 'residue')
    have = collections.Counter(c['text'] for c in rl['captions'] if c['role'] == 'residue')
    have.update(g['label'] for r, g in rl['atoms'].items() if g['label'] and f.atoms.get(r, {}).get('kind') == 'residue')
    out = ['residue name %r: %d %s, %d asked' % (k, have.get(k, 0), when, n) for k, n in sorted(want.items()) if have.get(k, 0) < n]
    want = collections.Counter(f.atoms[r]['label'] for r in f.caption_abbrevs())
    have = collections.Counter(c['text'] for c in rl['captions'] if c['role'] == 'abbrev')
    return out + ['abbreviation %r: %d %s, %d drawn' % (k, have.get(k, 0), when, n) for k, n in sorted(want.items()) if have.get(k, 0) < n]


def det_charges(f):
    out = []
    for ref, a in f.atoms.items():
        g = f.reload['atoms'].get(ref)
        if g is not None and g['charge'] != int(a.get('charge') or 0):
            out.append('%s: charge %+d after reload, %+d asked' % (ref, g['charge'], int(a.get('charge') or 0)))
    return out


def det_hydrogens(f):
    out = []
    for ref, a in f.atoms.items():
        g = f.reload['atoms'].get(ref)
        if g is None or g['h'] is None or a.get('kind', 'atom') != 'atom':
            continue
        if g['h'] != int(a.get('h') or 0):
            out.append('%s: %d implicit H after reload, %d asked' % (ref, g['h'], int(a.get('h') or 0)))
    return out


LABEL_MARK = re.compile('^[0-9]*[+\\-\u2013\u2212]+$|^[\u2022\u00b7]+$')     # a charge sign or a radical dot among a label's pieces


def det_labels_drawn(f):
    out = []
    captions = f.caption_abbrevs()
    for ref, a in f.atoms.items():
        if not a.get('label') or a.get('kind', 'atom') == 'residue' or ref in captions:   # a name is a caption beside its root
            continue
        if not f.label_box(ref):
            out.append('%s: label %r is not drawn (the drawing has no label box for it)' % (ref, a['label']))
            continue
        g = f.reload['atoms'].get(ref)
        if g is not None and g.get('shown') is False and a.get('el') == 'C' and a.get('kind', 'atom') == 'atom':
            out.append('%s: carbon %r is not shown in the saved file (Octet hides carbon symbols unless shown)' % (ref, a['label']))
        # the letters as drawn, left to right (charge signs and radical dots aside): the label as written, or a formula
        # backwards (CO2 as O2C); an atom numbered with its element (O3) draws its symbol, the number being a caption
        pieces = sorted((p for p in f.report['pieces'].get(ref, [])
                         if not LABEL_MARK.match(p['text']) or (p['text'] == '-' and '-' in a['label'])),
                        key=lambda p: p['box'][0])
        if not pieces or any(p['box'] is None for p in pieces):
            continue
        drawn = ''.join(p['text'] for p in pieces).replace("'", '\u2032')
        want = {w.replace("'", '\u2032') for w in label_readings(a['label'])}
        numbered = re.match(r"^([A-Z][a-z]?)[0-9]+['\u2032\u2033]*$", a['label'])
        if numbered and a.get('kind', 'atom') == 'atom' and numbered.group(1) == a.get('el') and a['el'] != 'H':
            h = int(a.get('display_h', a.get('h')) or 0)
            hs = ('H' + (str(h) if h > 1 else '')) if h else ''
            want = {hs + a['el'], a['el'] + hs}
        if drawn not in want:
            out.append(Finding('%s: label %r is drawn as %r' % (ref, a['label'], drawn), atoms=[ref], kind='label mismatch'))
    return out


def _arrow_counts(f, rl, when):
    out = []
    curved = [a for a in rl['arrows'] if a['kind'] == 'curved']
    straight = [a for a in rl['arrows'] if a['kind'] != 'curved']
    expected = sum(c['id'] not in f.unrouted for c in f.curved)
    if len(curved) != expected:
        out.append('%d curved arrows %s, %d asked' % (len(curved), when, expected))
    want = [r.get('kind') or 'single' for r in f.resolved['reaction_arrows']]
    if len(straight) != len(want):
        out.append('%d reaction arrows %s, %d asked' % (len(straight), when, len(want)))
    else:
        kind = lambda k: 'single' if k in SINGLE_KINDS else k
        got = sorted(kind(a['kind']) for a in straight)
        if got != sorted(kind(k) for k in want):
            out.append('reaction arrows %s: %s, asked %s' % (when, ', '.join(got), ', '.join(sorted(kind(k) for k in want))))
    return out


def det_arrows_count(f):
    out = _arrow_counts(f, f.reload, 'after reload')
    expected = sum(c['id'] not in f.unrouted for c in f.curved)
    if len(f.report['curved']) != expected:
        out.append('the report lists %d curved arrows, %d asked' % (len(f.report['curved']), expected))
    return out


def _neighbour_bonds(c):
    """(shared atom, other atom of the source bond, other atom of the target bond) when arrow c moves a bond's electrons
    into a neighbouring bond of the same atom, else None."""
    if not c or c['from']['kind'] != 'bond' or c['to']['kind'] != 'bond':
        return None
    shared = set(c['from']['refs']) & set(c['to']['refs'])
    if len(shared) != 1:
        return None
    x = shared.pop()
    return x, next(r for r in c['from']['refs'] if r != x), next(r for r in c['to']['refs'] if r != x)


def _wraps(f, c, start, end):
    """True when arrow c takes a bond's electrons into a neighbouring bond of the same atom round the far end of that
    bond: its tail and head lie on the two sides of the target bond's line."""
    pair = _neighbour_bonds(c)
    if not pair:
        return False
    x, _, b = pair
    (ax, ay), (bx, by) = f.xy(x), f.xy(b)
    side = lambda q: (bx - ax) * (q[1] - ay) - (by - ay) * (q[0] - ax)
    return side(start) * side(end) < 0


def det_arrows_shape(f):
    """A curved arrow is an arc from its start to its end, not a loop around other parts of the drawing."""
    out = []
    asked = {c['id']: c for c in f.curved}
    for c in f.report['curved']:
        if c.get('length') is None or c['start'] is None or c['end'] is None:
            continue
        chord = math.hypot(c['end'][0] - c['start'][0], c['end'][1] - c['start'][1])
        limit = WRAP_RATIO_MAX if _wraps(f, asked.get(c['id']), c['start'], c['end']) else ARC_RATIO_MAX
        if c['length'] > limit * max(chord, 0.5):
            out.append(Finding('%s: %.1f pt of arrow for %.1f pt between its ends (%.1f times; at most %.1f): a loop, not an arc'
                               % (c['id'], c['length'], chord, c['length'] / max(chord, 0.5), limit), arrows=[c['id']],
                               kind='loop'))
        elif chord > 0.5 and c['length'] < ARC_RATIO_MIN * chord:
            out.append('%s: %.1f pt of arrow for %.1f pt between its ends (%.3f times; at least %.2f): nearly straight, not a curve'
                       % (c['id'], c['length'], chord, c['length'] / chord, ARC_RATIO_MIN))
    return out


def det_column_arrows(f):
    out = []
    saved = [('after reload', f.reload), ('CDXML alone', f.reload.get('cdxml'))]
    for i, r in enumerate(f.resolved['reaction_arrows']):
        if not r.get('column_panels'):
            continue
        samples = [('layout', tuple(r[k] for k in ('x1', 'y1', 'x2', 'y2')))]
        for when, rl in saved:
            if rl is None:
                continue
            straight = [a for a in rl['arrows'] if a['kind'] != 'curved']
            coords = straight[i].get('coords') if i < len(straight) else None
            if not coords or any(v is None for v in coords):
                out.append('reaction arrow %d %s: missing column-arrow endpoints' % (i + 1, when))
            else:
                samples.append((when, coords))
        for when, (x1, y1, x2, y2) in samples:
            deviation = math.degrees(math.atan2(abs(x2 - x1), abs(y2 - y1)))
            if y2 == y1 or deviation > COLUMN_ANGLE_TOL:
                out.append('reaction arrow %d (%s) %s: %.2f degrees from vertical (at most %.1f)'
                           % (i + 1, ' -> '.join(r['column_panels']), when, deviation, COLUMN_ANGLE_TOL))
    return out


HEAD_BOND_PT = RULES['HEAD_BOND_PT'] # pt: a head at an atom stays this clear of that atom's own bonds
HEAD_BESIDE_DEG = RULES['HEAD_BESIDE_DEG'] # degrees: a head at an atom points within this of the middle of its symbol
HOOK_DEV_MAX = RULES['HOOK_DEV_MAX'] # degrees: a bond's electrons onto its own atom reach it within this of the bond's direction
BOND_END_OFF = RULES['BOND_END_OFF']  # an arrow's tail or head at a bond lies within this (fraction of the drawn line) of its middle
TAIL_MARGIN_PT = RULES['TAIL_MARGIN_PT']  # pt: a tail at a bond is this much nearer its own bond's ink than any other bond's
MEET_BONDS = RULES['MEET_BONDS'] # the tips of the two fishhooks of one forming bond end within this (bond lengths) of each other
HEAD_AIM_DEG = RULES['HEAD_AIM_DEG'] # an arrow head that stops HEAD_AIM_REACH_PT or more from the symbol it ends at points
HEAD_AIM_REACH_PT = RULES['HEAD_AIM_REACH_PT'] # within this of the symbol's middle (a nearer head may arrive from the side)
HEAD_REACH_PT = 5.0   # an arrow head ends within this of the symbol of the atom it points at
BARE_HEAD_REACH = 0.25   # bond lengths: an arrow head ends within this of a bare vertex it points at


def _own_symbol_box(f, ref):
    """Ink box of the atom's own element symbol in its label (the O of OH), else the label box; None for a bare vertex."""
    el = f.atoms[ref].get('el')
    own = [p['box'] for p in f.report['pieces'].get(ref, []) if p['text'] == el and p.get('box')]
    if own:
        return min(own, key=lambda b: pt_box_gap(f.xy(ref), b))
    return f.label_box(ref) if f.labeled(ref) else None


def _reach(f, pt, ref):
    """Gap in pt from an arrow end to the symbol of an atom (to the vertex of an unlabeled one)."""
    box = _own_symbol_box(f, ref)
    return pt_box_gap(pt, box) if box else math.dist(pt, f.xy(ref))


def _receiver(c):
    """The atom that receives the electron pair of a bond-forming arrow: the atom of its gap that is not in its source."""
    from spec_data import gap_receiver
    return gap_receiver(c)


def _nearest_end(f, p, kind):
    if kind == 'atom':
        best = min((r for r in f.atoms if not f.atoms[r].get('hidden_h')), key=lambda r: math.hypot(p[0] - f.xy(r)[0], p[1] - f.xy(r)[1]))
        return (best,)
    best, bd = None, None
    for b in f.bonds:
        if f.atoms[b['a']].get('hidden_h') or f.atoms[b['b']].get('hidden_h'):
            continue  # not drawn (adapter.ts readEnd reads the drawn bonds only)
        pa, pb = f.xy(b['a']), f.xy(b['b'])
        d = co.dist_pt_seg(p[0], p[1], pa[0], pa[1], pb[0], pb[1])
        if bd is None or d < bd:
            best, bd = tuple(sorted((b['a'], b['b']))), d
    return best


def _tail_margin(f, pt, want):
    """From a tail at bond want: the clearance to the ink of the nearest other drawn bond less the clearance to the ink of
    its own bond, and that other bond; None when its own bond has no ink.  adapter.ts tailMargin measures the same."""
    dot = co.Shape('mark', 'poly', [tuple(pt)], False, False, 0.0, '')
    own_key, own, other, near = tuple(sorted(want)), None, 99.0, None
    for s in f.scene()['bonds']:
        if not (s.owner and s.owner[0] == 'bond') or any(f.atoms.get(r, {}).get('hidden_h') for r in s.owner[1]):
            continue
        key, g = tuple(sorted(s.owner[1])), shape_clear(dot, s)
        if key == own_key:
            own = g if own is None else min(own, g)
        elif g < other:
            other, near = g, key
    return None if own is None else (other - own, near)


def _bond_reading(f, pt):
    """The drawn bond whose middle part (0.2 to 0.8 of its length) is nearest to a point, and that distance."""
    best, bd = None, float('inf')
    for b in f.bonds:
        if f.atoms[b['a']].get('hidden_h') or f.atoms[b['b']].get('hidden_h'):
            continue
        pa, pb = f.xy(b['a']), f.xy(b['b'])
        dx, dy = pb[0] - pa[0], pb[1] - pa[1]
        t = ((pt[0] - pa[0]) * dx + (pt[1] - pa[1]) * dy) / (dx * dx + dy * dy or 1)
        if RULES['BOND_MIDDLE'][0] < t < RULES['BOND_MIDDLE'][1]:
            d = co.dist_pt_seg(pt[0], pt[1], pa[0], pa[1], pb[0], pb[1])
            if d < bd:
                best, bd = (b['a'], b['b']), d
    return best, bd


def _head_dir(f, aid, tip):
    """Unit vector along which the head of curved arrow aid points: from the middle of its other corners to its tip."""
    for k, shapes in f.scene()['arrows']:
        for s in shapes if k == aid else ():
            if s.closed and len(s.pts) >= 3 and any(math.dist(q, tip) < 0.1 for q in s.pts):
                rest = [q for q in s.pts if math.dist(q, tip) >= 0.1]
                dx, dy = tip[0] - sum(q[0] for q in rest) / len(rest), tip[1] - sum(q[1] for q in rest) / len(rest)
                n = math.hypot(dx, dy)
                return (dx / n, dy / n) if n else None
    return None


def _ray_box(p, u, box):
    """Distance along the ray p + s*u (s >= 0) to where it enters box, or None when it misses."""
    lo, hi = 0.0, float('inf')
    for k in (0, 1):
        if abs(u[k]) < 1e-12:
            if not box[k] <= p[k] <= box[k + 2]:
                return None
        else:
            t1, t2 = (box[k] - p[k]) / u[k], (box[k + 2] - p[k]) / u[k]
            lo, hi = max(lo, min(t1, t2)), min(hi, max(t1, t2))
    return lo if lo <= hi else None


def _ray_seg(p, u, a, b):
    """Distance along the ray p + s*u (s >= 0) to segment a-b, or None when it misses."""
    ex, ey = b[0] - a[0], b[1] - a[1]
    den = u[0] * ey - u[1] * ex
    if abs(den) < 1e-12:
        return None
    s = ((a[0] - p[0]) * ey - (a[1] - p[1]) * ex) / den
    w = ((a[0] - p[0]) * u[1] - (a[1] - p[1]) * u[0]) / den
    return s if s >= 0 and 0 <= w <= 1 else None


def _drawn_segment(f, a, b):
    """The drawn part of bond a-b: its center line less the label margin around a labeled end."""
    pa, pb = f.xy(a), f.xy(b)
    margin = float(f.style['label_margin_pt'])

    def start(r, p, q):
        parts, t = f.label_parts(r) if f.labeled(r) else [], 0.0
        while parts and t < 1.0 and min(pt_box_gap((p[0] + (q[0] - p[0]) * t, p[1] + (q[1] - p[1]) * t), x) for x in parts) <= margin:
            t += 0.01
        return t
    s, e = start(a, pa, pb), 1.0 - start(b, pb, pa)
    return (pa[0] + (pb[0] - pa[0]) * s, pa[1] + (pb[1] - pa[1]) * s), (pa[0] + (pb[0] - pa[0]) * e, pa[1] + (pb[1] - pa[1]) * e)


def _reads_as_bond(f, c, pt, ref):
    """A finding when the head of arrow c, aimed at atom ref, is nearer to the middle of a bond than to that atom's symbol,
    unless the head points at the symbol: carried on, it meets the symbol before the drawn bond line (the Zn of Zn-OH
    reached from above, beside its 2+)."""
    bond, d = _bond_reading(f, pt)
    reach = _reach(f, pt, ref)
    if bond and d < reach:
        u, box = _head_dir(f, c['id'], pt), _own_symbol_box(f, ref) if f.labeled(ref) else None
        if u and box:
            sb, sl = _ray_box(pt, u, box), _ray_seg(pt, u, *_drawn_segment(f, bond[0], bond[1]))
            if sb is not None and (sl is None or sb < sl):
                return None
        return '%s: head is %.1f pt from bond %s-%s and %.1f pt from %s: it reads as pointing at the bond' % (c['id'], d, bond[0], bond[1], reach, ref)
    # a head beside the symbol whose line, carried on, misses the symbol and meets one of the atom's own bonds within a
    # bond length reads as pointing at that bond (4-OT: the N-H -> N arrow of Pro1 aimed at the ring N-C bond)
    u, box = _head_dir(f, c['id'], pt), _own_symbol_box(f, ref) if f.labeled(ref) else None
    if u and box and _ray_box(pt, u, box) is None:
        # a head that stops short of the symbol and points away from it reaches no atom
        cx, cy = (box[0] + box[2]) / 2 - pt[0], (box[1] + box[3]) / 2 - pt[1]
        if reach > HEAD_AIM_REACH_PT and math.hypot(cx, cy) > 1e-9 \
                and (u[0] * cx + u[1] * cy) / math.hypot(cx, cy) < math.cos(math.radians(HEAD_AIM_DEG)):
            return '%s: head points %.0f degrees away from the symbol of %s' % (
                c['id'], math.degrees(math.acos(max(-1.0, min(1.0, (u[0] * cx + u[1] * cy) / math.hypot(cx, cy))))), ref)
        for b in f.bonds:
            if ref in (b['a'], b['b']) and not (f.atoms[b['a']].get('hidden_h') or f.atoms[b['b']].get('hidden_h')):
                sl = _ray_seg(pt, u, *_drawn_segment(f, b['a'], b['b']))
                if sl is not None and sl <= f.bond_pt:
                    return '%s: head points at bond %s-%s (%.1f pt ahead), not at the symbol of %s' % (c['id'], b['a'], b['b'], sl, ref)
    return None


def _head_beside(f, c, pt, ref):
    """A finding when the head at atom ref points more than HEAD_BESIDE_DEG away from the middle of its symbol (the
    atom's point, unlabeled): it passes beside the atom instead of pointing into it."""
    u = _head_dir(f, c['id'], pt)
    box = _own_symbol_box(f, ref)
    cx, cy = ((box[0] + box[2]) / 2, (box[1] + box[3]) / 2) if box else f.xy(ref)
    v = (cx - pt[0], cy - pt[1]); n = math.hypot(*v)
    if not u or n < 1e-6:
        return None
    dev = math.degrees(math.acos(max(-1.0, min(1.0, (u[0] * v[0] + u[1] * v[1]) / n))))
    if dev > HEAD_BESIDE_DEG:
        return '%s: head points %.0f degrees beside %s (at most %d): it passes the atom instead of pointing into it' % (c['id'], dev, ref, HEAD_BESIDE_DEG)
    return None


def _head_on_bond(f, c, pt, ref):
    """A finding when the head at atom ref comes within HEAD_BOND_PT of one of that atom's own bonds: it lies on the bond."""
    heads = [s for k, shapes in f.scene()['arrows'] if k == c['id'] for s in shapes
             if s.closed and any(math.dist(q, pt) < 0.1 for q in s.pts)]
    if not heads:
        return None
    for s in f.scene()['bonds']:
        if s.owner and s.owner[0] == 'bond' and ref in s.owner[1]:
            g = shape_clear(heads[0], s)
            if g < HEAD_BOND_PT:
                return '%s: head lies %.2f pt from bond %s (at least %.1f): it covers the bond' % (c['id'], g, '-'.join(s.owner[1]), HEAD_BOND_PT)
    return None


def _local_hook(c):
    """A bond's electrons onto one of its own atoms, or an atom's pair into one of its own bonds: a short hook."""
    f_, t_ = c['from'], c['to']
    return (f_['kind'] == 'bond' and t_['kind'] == 'atom' and t_['refs'][0] in f_['refs']) or \
        (f_['kind'] == 'atom' and t_['kind'] == 'bond' and f_['refs'][0] in t_['refs'])


def det_arrows_ends(f):
    out = []
    by_id = {c['id']: c for c in f.report['curved']}
    for c in f.curved:
        r = by_id.get(c['id'])
        if r is None:
            if c['id'] in f.unrouted:
                out.append(Finding('arrow %s: no route found from %s to %s' % (
                    c['id'], ', '.join(c['from']['refs']), ', '.join(c['to']['refs'])),
                                   kind='unrouted', arrows=[c['id']]))
            else:
                out.append('curved arrow %s is not in the report' % c['id'])
            continue
        for side, want_end, got_ref, pt in (('start', c['from'], r['start_ref'], r['start']), ('end', c['to'], r['end_ref'], r['end'])):
            if want_end['kind'] == 'gap':
                receiver = _receiver(c)
                if receiver:
                    if pt is None or _reach(f, pt, receiver) > (HEAD_REACH_PT if f.labeled(receiver) else BARE_HEAD_REACH * f.bond_pt):
                        out.append('%s: head does not reach %s, the atom that receives the electron pair' % (c['id'], receiver))
                    elif (reading := _reads_as_bond(f, c, pt, receiver)):
                        out.append(reading)
                    elif (beside := _head_beside(f, c, pt, receiver) or _head_on_bond(f, c, pt, receiver)):
                        out.append(beside)
                    continue
                a, b = (f.xy(ref) for ref in want_end['refs'])
                mid = ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
                if pt is None or math.dist(pt, mid) > .4 * math.dist(a, b):
                    out.append('%s: head lies outside its forming-bond gap' % c['id'])
                    continue
                # a head nearer to a third atom than to both atoms of its gap reads as pointing at that atom
                panel = want_end['refs'][0].split('.')[0] + '.'
                own = min(_reach(f, pt, r) for r in want_end['refs'])
                others = [r for r in f.atoms if r.startswith(panel) and r not in want_end['refs']
                          and not f.atoms[r].get('hidden_h')]
                # A fishhook may end short of the middle to avoid a third
                # molecule. Its tip alone then looks clear, but the forming bond is blocked.
                species = {r.rsplit(':', 1)[0] for r in want_end['refs']}
                if c['electrons'] == 1 and len(species) == 2:
                    reach = min(_reach(f, mid, r) for r in want_end['refs'])
                    blocked = [r for r in others if r.rsplit(':', 1)[0] not in species and _reach(f, mid, r) < reach]
                    if blocked:
                        out.append('%s: %s blocks the middle of the forming bond %s' %
                                   (c['id'], min(blocked, key=lambda r: _reach(f, mid, r)), '-'.join(want_end['refs'])))
                rest = [(_reach(f, pt, r), r) for r in others]
                if rest and min(rest)[0] < own:
                    out.append('%s: head is %.1f pt from %s and %.1f pt from its forming-bond gap %s: it reads as pointing at %s'
                               % (c['id'], min(rest)[0], min(rest)[1], own, '-'.join(want_end['refs']), min(rest)[1]))
                continue
            if side == 'start' and c['electrons'] == 1 and want_end['kind'] == 'atom':
                continue  # the unpaired-electron mark is checked by electron_flow
            want = _refs(want_end)
            if got_ref is not None and tuple(sorted(got_ref)) != tuple(sorted(want)):
                out.append('%s %s: the backend put it at %s, asked %s' % (c['id'], side, '-'.join(got_ref), '-'.join(want)))
            if pt is not None:
                at_pair = (side == 'start' and want_end['kind'] == 'atom' and c['electrons'] == 2 and
                           any(p['ref'] == want[0] and p['center'] and math.dist(pt, p['center']) <= f.pair_tail_max
                               for p in f.report['lone_pairs']))
                if at_pair:
                    continue  # the drawn electron source identifies its atom; arrows_lone_pair checks it independently
                near = _nearest_end(f, pt, want_end['kind'])
                # a tail at a bond lies clearly nearer its own bond's line than any other line: not between two lines
                if side == 'start' and want_end['kind'] == 'bond' and tuple(sorted(near)) == tuple(sorted(want)) \
                        and (tm := _tail_margin(f, pt, want)) and tm[0] < TAIL_MARGIN_PT:
                    out.append(Finding('%s start: %.2f pt nearer the line of its bond %s than the line of bond %s (at least %.1f): it sits between the two'
                                       % (c['id'], tm[0], '-'.join(want), '-'.join(tm[1]), TAIL_MARGIN_PT), arrows=[c['id']],
                                       atoms=list(want) + list(tm[1]), value=tm[0], unit='pt', threshold=TAIL_MARGIN_PT,
                                       kind='tail between bonds'))
                if tuple(sorted(near)) != tuple(sorted(want)):
                    out.append('%s %s point is nearest to %s, not to %s' % (c['id'], side, '-'.join(near), '-'.join(want)))
                elif want_end['kind'] == 'bond' and not _local_hook(c):
                    # a tail or head at a bond sits beside the middle of the bond's drawn line
                    (ax, ay), (bx, by) = _drawn_segment(f, want[0], want[1])
                    l2 = (bx - ax) ** 2 + (by - ay) ** 2
                    t = ((pt[0] - ax) * (bx - ax) + (pt[1] - ay) * (by - ay)) / l2 if l2 > 1e-9 else .5
                    if abs(t - .5) > BOND_END_OFF:
                        out.append(Finding('%s %s: %.0f %% along the drawn line of bond %s, not near its middle' % (c['id'], side, 100 * t, '-'.join(want)),
                                           arrows=[c['id']], atoms=want, value=100 * t, unit='%', kind=side + ' off middle'))
                    # a bond's electrons moving into a neighbouring bond of the same atom leave it from the side facing
                    # that bond: the tail on that side, the body not across the bond's drawn line (adapter.ts tailOut)
                    elif side == 'start' and (pair := _neighbour_bonds(c)):
                        x, a, b = pair
                        (px_, py_), (qx, qy) = f.xy(x), f.xy(a)
                        cross = lambda q: (qx - px_) * (q[1] - py_) - (qy - py_) * (q[0] - px_)
                        body = _body_line(f, c['id'])
                        if cross(pt) * cross(f.xy(b)) < 0 or any(_seg_cross(u, v, (ax, ay), (bx, by))
                                                                 for u, v in zip(body, body[1:])):
                            out.append(Finding('%s start: leaves its bond %s from the far side from the bond %s-%s it moves into'
                                               % (c['id'], '-'.join(want), x, b), arrows=[c['id']], atoms=want,
                                               kind='tail outside angle'))
                    # a head at a bond points at it (within HEAD_AIM_DEG of the nearest point of its drawn line) and,
                    # carried on, does not meet another bond's drawn line within a bond length before its own
                    # (adapter.ts atOther)
                    elif side == 'end' and (u := _head_dir(f, c['id'], pt)):
                        own = _ray_seg(pt, u, (ax, ay), (bx, by))
                        tn = min(1.0, max(0.0, t))
                        nx, ny = ax + (bx - ax) * tn - pt[0], ay + (by - ay) * tn - pt[1]
                        dn = math.hypot(nx, ny)
                        dev = math.degrees(math.acos(max(-1.0, min(1.0, (u[0] * nx + u[1] * ny) / dn)))) if dn > 0.25 else 0.0
                        if dev > HEAD_AIM_DEG:
                            out.append(Finding('%s end: head points %.0f degrees away from its bond %s (at most %d)'
                                               % (c['id'], dev, '-'.join(want), HEAD_AIM_DEG), arrows=[c['id']],
                                               atoms=list(want), value=dev, unit='deg', kind='head away from bond'))
                            continue
                        for b in f.bonds:
                            if {b['a'], b['b']} == set(want) or f.atoms[b['a']].get('hidden_h') or f.atoms[b['b']].get('hidden_h'):
                                continue
                            sl = _ray_seg(pt, u, *_drawn_segment(f, b['a'], b['b']))
                            hit = (pt[0] + u[0] * sl, pt[1] + u[1] * sl) if sl is not None else None
                            if sl is not None and sl <= f.bond_pt and (own is None or sl < own) \
                                    and min(math.dist(hit, f.xy(r)) for r in want) >= HEAD_AT_ATOM * f.bond_pt:
                                out.append(Finding('%s end: head points at bond %s-%s (%.1f pt ahead), not at its bond %s'
                                                   % (c['id'], b['a'], b['b'], sl, '-'.join(want)), arrows=[c['id']],
                                                   atoms=list(want), value=sl, unit='pt', kind='head at another bond'))
                                break
                elif side == 'end' and want_end['kind'] == 'atom':
                    if c['from']['kind'] == 'bond' and want[0] in c['from']['refs']:
                        # a bond's electrons onto its own atom reach it from the bond's side, not round past it
                        other = [r for r in c['from']['refs'] if r != want[0]][0]
                        (ix, iy), (jx, jy) = f.xy(want[0]), f.xy(other)
                        dev = abs((math.degrees(math.atan2(pt[1] - iy, pt[0] - ix) - math.atan2(jy - iy, jx - ix)) + 180) % 360 - 180)
                        if dev > HOOK_DEV_MAX:
                            out.append(Finding('%s end: head reaches %s %.0f degrees round from its bond to %s (at most %d): it reads as passing the atom'
                                               % (c['id'], want[0], dev, other, HOOK_DEV_MAX), arrows=[c['id']], atoms=[want[0], other],
                                               value=dev, unit='deg', kind='head past atom'))
                    reach = _reach(f, pt, want[0])
                    if reach > (HEAD_REACH_PT if f.labeled(want[0]) else BARE_HEAD_REACH * f.bond_pt):
                        out.append('%s end: head stops %.1f pt from the symbol of %s' % (c['id'], reach, want[0]))
                    elif (reading := _reads_as_bond(f, c, pt, want[0])):
                        out.append(reading)
                    elif not _local_hook(c) and (beside := _head_beside(f, c, pt, want[0]) or _head_on_bond(f, c, pt, want[0])):
                        out.append(beside)
    return out


def det_arrows_lone_pair(f):
    out = []
    by_id = {c['id']: c for c in f.report['curved']}
    for arrow in f.curved:
        if arrow['electrons'] == 1 or arrow['from']['kind'] != 'atom':
            continue
        ref = arrow['from']['refs'][0]
        pairs = [p for p in f.report['lone_pairs'] if p['ref'] == ref and p['center'] and len(p['dots']) == 2 and all(p['dots'])]
        tail = (by_id.get(arrow['id']) or {}).get('start')
        if not pairs or (tail is None and arrow['id'] not in f.unrouted):
            out.append('%s: atom %s has no measured drawn lone pair or arrow tail' % (arrow['id'], ref))
        elif tail is not None and min(math.dist(tail, p['center']) for p in pairs) > f.pair_tail_max:
            out.append(Finding('%s: tail is not at a drawn lone pair of %s (at most %.1f pt from its midpoint)' % (arrow['id'], ref, f.pair_tail_max),
                               kind='lone pair tail', warning=True, arrows=[arrow['id']], atoms=[ref]))
        for when, saved in (('after reload', f.reload), ('CDXML alone', f.reload.get('cdxml'))):
            if saved is not None and saved['atoms'].get(ref, {}).get('pairs', 0) != f.lone_pairs.count(ref):
                out.append('%s: %s drawn lone-pair count of %s differs from lone_pairs' % (arrow['id'], when, ref))
    return out


def det_arrows_head(f):
    out = []
    want = {c['id']: ('full' if c['electrons'] == 2 else 'half') for c in f.curved}
    curved = [a for a in f.reload['arrows'] if a['kind'] == 'curved']
    by_id = {a['id']: a for a in curved if a.get('id') is not None}
    for k, c in enumerate(f.curved):
        a = by_id.get(c['id']) or (curved[k] if k < len(curved) else None)
        if a is None:
            continue
        head = str(a['head'] or '').lower()
        ok = head == want[c['id']] or (want[c['id']] == 'half' and head in ('half', 'fishhook', 'barb', 'harpoon'))
        if not ok:
            out.append('%s: head %r, %s asked (%d electron%s)' % (c['id'], a['head'], want[c['id']], c['electrons'], 's' if c['electrons'] == 2 else ''))
        if str(a['tail']).lower() not in ('none', '', 'false'):
            out.append('%s: a head at the start (%r)' % (c['id'], a['tail']))
    for a in f.reload['arrows']:
        if a['kind'] == 'stoich':
            continue  # two headless lines, checked by reaction_kinds
        if a['kind'] != 'curved' and str(a['head'] or 'full').lower() not in ('full', 'equilibrium', 'half'):
            out.append('a reaction arrow has head %r' % a['head'])
    return out


def det_arrows_color(f):
    out = []
    for a in f.reload['arrows']:
        if a['color'] is not None:
            out.append('%s arrow %s is %s, not #000000' % (a['kind'], a.get('id') or '', a['color']))
    for aid, c in _svg_arrow_colors(f):
        out.append('SVG: arrow %s is drawn in %s' % (aid, c))
    return out


def _svg_arrow_colors(f):
    if not f.svg_text:
        return []
    root = ET.fromstring(f.svg_text.encode('utf-8'))
    bad = []
    for el in root.iter():
        if (el.get('data-role') or '') == 'arrow':
            for v in _paints(el):
                c = norm_color(v)
                if c is not None and c not in ('#ffffff',):
                    bad.append((el.get('data-id') or el.get('data-arrow') or '?', c))
    return bad


def _ring_bonds(f):
    if not hasattr(f, '_ring_edges'):
        f._ring_edges = _find_ring_bonds(f)
    return f._ring_edges


def _find_ring_bonds(f):
    """Bonds on a ring, as sorted ref pairs: their two atoms stay joined without them."""
    out = set()
    for b in f.bonds:
        a, c = b['a'], b['b']
        seen, stack = {a}, [a]
        while stack:
            x = stack.pop()
            for y in f.nbrs[x]:
                if (x, y) in ((a, c), (c, a)) or y in seen:
                    continue
                seen.add(y)
                stack.append(y)
        if c in seen:
            out.add(tuple(sorted((a, c))))
    return out


def _in_ring(f):
    """Atoms on a ring (their angles are the ring's, not a chain's)."""
    ring = set()
    for key in _ring_bonds(f):
        ring |= set(key)
    return ring


def _linear(f, ref):
    orders = [float(b['order']) for b in f.bonds if ref in (b['a'], b['b'])]
    return any(o == 3 for o in orders) or sum(1 for o in orders if o == 2) >= 2


def _polymer_crossing_refs(f):
    """Exact set of declared SRU attachment dummy atom refs across all polymer boxes."""
    out = set()
    for p in f.resolved.get('panels', []):
        for bx in p.get('boxes', []):
            poly = bx.get('polymer')
            if poly:
                out.add('%s:%d' % (poly['sid'], poly['left']))
                out.add('%s:%d' % (poly['sid'], poly['right']))
    return out


def det_chain_angles(f, report_all=False):
    from iupac_features import METALS
    ring = _in_ring(f)
    poly_ends = _polymer_crossing_refs(f)
    poly_species = {end.rsplit(':', 1)[0] for end in poly_ends}
    out, rows = [], []
    for ref, nb in f.nbrs.items():
        if f.atoms[ref]['el'] in METALS or f.atoms[ref].get('kind') == 'center':
            continue
        if len(nb) not in (2, 3):  # four-bond centres have their own geometry
            continue
        nb = [n for n in nb if not f.atoms[n].get('hidden_h')]
        if len(nb) < 2:
            continue
        # a linear atom of a repeat unit (a nitrile, an alkyne on the backbone) keeps its 180 degrees
        if ref.rsplit(':', 1)[0] in poly_species and ref not in ring and len(nb) == 2 and _linear(f, ref) \
                and f.atoms[ref].get('kind') != 'residue':
            p = f.xy(ref)
            a = adiff(angle_of(p, f.xy(nb[0])), angle_of(p, f.xy(nb[1])))
            dev = abs(a - 180.0)
            rows.append((ref, [a], dev))
            if dev > ANGLE_TOL and f.exceptions.get(ref) is None:
                out.append(Finding('%s: linear center angle %.0f deviates %.1f degrees from 180' % (ref, a, dev),
                                   kind='linear angle', value=dev, threshold=ANGLE_TOL, unit='deg', atoms=[ref]))
            continue
        if ref in ring or _linear(f, ref) or f.atoms[ref].get('kind') == 'residue':
            continue
        p = f.xy(ref)
        horiz_poly = [n for n in nb if n in poly_ends and abs(f.xy(n)[1] - p[1]) < 0.05 * f.bond_pt]
        if horiz_poly:
            others = [n for n in nb if n not in horiz_poly]
            if len(others) < 2:
                continue
            dirs = sorted(angle_of(p, f.xy(n)) for n in others)
            a = adiff(dirs[0], dirs[1])
            devs = [abs(a - 120.0)]
            angles = [a]
            rows.append((ref, angles, max(devs)))
            if max(devs) > ANGLE_TOL and f.exceptions.get(ref) is None:
                out.append(Finding('%s: angles %s deviate %.1f degrees from 120' % (ref, '/'.join('%.0f' % x for x in angles), max(devs)),
                                   kind='chain angle', warning=True, value=max(devs), threshold=ANGLE_TOL, unit='deg', atoms=[ref]))
            continue
        dirs = sorted(angle_of(p, f.xy(n)) for n in nb)
        if len(nb) == 2:
            a = adiff(dirs[0], dirs[1])
            devs = [abs(a - 120.0)]
            angles = [a]
        else:
            angles = [((dirs[(k + 1) % 3] - dirs[k]) % 360.0) for k in range(3)]
            devs = [abs(a - 120.0) for a in angles]
        rows.append((ref, angles, max(devs)))
        if max(devs) > ANGLE_TOL:
            why = f.exceptions.get(ref)
            if why is None:
                out.append(Finding('%s: angles %s deviate %.1f degrees from 120' % (ref, '/'.join('%.0f' % a for a in angles), max(devs)),
                                   kind='chain angle', warning=True, value=max(devs), threshold=ANGLE_TOL, unit='deg', atoms=[ref]))
    return (out, rows) if report_all else out


def _four_bond_atoms(f):
    """Atoms with four bonds, not on a ring, with two chain bonds and two end groups, or with one chain bond and three
    end groups (a tetrahedral intermediate, a tert-butyl group): then one end group continues the chain."""
    from iupac_features import METALS
    ring = _in_ring(f)
    for ref, nb in f.nbrs.items():
        if f.atoms[ref]['el'] in METALS or f.atoms[ref].get('kind') == 'center':
            continue
        if len(nb) != 4 or ref in ring:
            continue
        chain = [n for n in nb if len(f.nbrs[n]) > 1]
        ends = [n for n in nb if len(f.nbrs[n]) == 1]
        if len(chain) in (1, 2) and len(chain) + len(ends) == 4:
            yield ref, chain, ends


def det_four_bond(f):
    out = []
    ring = _in_ring(f)
    stereo_centers = _stereo_centers(f)
    metal_centers = {g['center'] for p in f.resolved['panels'] for g in p.get('metal_geometry', [])}
    for ref, nb in f.nbrs.items():
        if ref in metal_centers or f.atoms[ref].get('kind') == 'center':
            continue
        if len(nb) > 4 and ref not in ring and ref not in stereo_centers and not f.atoms[ref].get('geometry'):
            ds = sorted(angle_of(f.xy(ref), f.xy(n)) for n in nb)
            spans = [(ds[(k + 1) % len(ds)] - ds[k]) % 360 for k in range(len(ds))]
            if max(abs(d - 360 / len(ds)) for d in spans) > ANGLE_TOL or min(adiff(d, 90) for d in ds) > 2:
                out.append(Finding('%s: more than four bonds need equal angles and one vertical bond unless a configuration is specified' % ref,
                                   kind='valence angles', warning=True, atoms=[ref]))
            continue
        if len(nb) != 4 or ref in ring:
            continue
        dirs = sorted(angle_of(f.xy(ref), f.xy(n)) for n in nb)
        actual = sorted((dirs[(k + 1) % 4] - dirs[k]) % 360 for k in range(4))
        terminal = [n for n in nb if len(f.nbrs[n]) == 1]
        doubles = [n for n in nb if any({b['a'], b['b']} == {ref, n} and b['order'] == 2 for b in f.bonds)]
        square = ref not in stereo_centers and (len(terminal) == 4 or len(doubles) >= 2
                  or not terminal and all(len(f.nbrs[n]) >= 3 for n in nb))
        wanted = [90, 90, 90, 90] if square else [60, 60, 120, 120] if len(terminal) in (1, 3) else [60, 90, 90, 120]
        if max(abs(a - b) for a, b in zip(actual, wanted)) > ANGLE_TOL:
            out.append(Finding('%s: four-bond angles %s; required %s' % (ref, '/'.join('%.0f' % a for a in actual), '/'.join(map(str, wanted))),
                               kind='four angles', warning=True, atoms=[ref]))
        if square and len(doubles) == 2 and abs(adiff(angle_of(f.xy(ref), f.xy(doubles[0])), angle_of(f.xy(ref), f.xy(doubles[1]))) - 180) > ANGLE_TOL:
            out.append(Finding('%s: its two double bonds must be opposite' % ref,
                               kind='opposite doubles', warning=True, atoms=[ref]))
        if ref in stereo_centers and all(min(adiff(d, a) for a in (0, 90, 180, 270)) < 2 for d in dirs):
            out.append(Finding('%s: axis-aligned four-bond stereocenter' % ref,
                               kind='axis aligned', atoms=[ref]))
        if not square and len(terminal) in (1, 3) and not any(min(adiff(angle_of(f.xy(ref), f.xy(n)), a) for a in (0, 90, 180, 270)) <= ANGLE_TOL for n in terminal):
            out.append(Finding('%s: the small terminal substituent must have a horizontal/vertical bond when free' % ref,
                               kind='terminal axis', warning=True, atoms=[ref]))
    return out


def default_circle_d(f):
    return 2 * CIRCLE_RATIO * f.size + float(f.style.get('line_width_pt', 0.6))


def _charges_by_ref(f):
    out = {}
    for c in f.report['charges']:
        out.setdefault(c['ref'], []).append(c)
    return out


def det_charge_circled(f):
    out = []
    by = _charges_by_ref(f)
    for ref, a in f.atoms.items():
        if a.get('circled'):
            kinds = [c['kind'] for c in by.get(ref, [])]
            if 'circle' not in kinds:
                out.append('%s: the charge %+d is %s, not a circle' % (ref, a['charge'], kinds[0] if kinds else 'not drawn'))
        g = f.reload['atoms'].get(ref)
        if a.get('circled') and g is not None and g.get('circled') is False:
            out.append('%s: not circled after reload' % ref)
    return out


def det_charge_size(f):
    want = default_circle_d(f)
    return ['%s: circle %.2f pt across, the default is %.2f pt' % (c['ref'], c['outer_d'], want)
            for c in _circles(f) if abs(c['outer_d'] - want) > CIRCLE_TOL_PT]


def det_charge_own_atom(f):
    out = []
    for c in _circles(f):
        ref = c['ref']
        if ref not in f.atoms:
            out.append('circle for unknown atom %s' % ref)
            continue
        ctr, r = c['center'], c['outer_d'] / 2.0
        ring = next((ring for p in f.resolved['panels'] for ring in p.get('wheland', []) if ref in ring), None)
        if ring:
            center = tuple(sum(f.xy(a)[k] for a in ring) / 6 for k in (0, 1))
            if math.dist(ctr, center) > .01 * f.bond_pt:
                out.append('%s: the delocalized charge is not centered in the six-membered ring' % ref)
            continue
        # nearest atom to the circle: labeled atoms by the glyphs of their label, skeletal atoms by their point
        def gap_to(x):
            parts = f.label_parts(x) if f.labeled(x) else []
            if parts:
                return min(pt_box_gap(ctr, b) for b in parts) - r
            return math.hypot(ctr[0] - f.xy(x)[0], ctr[1] - f.xy(x)[1]) - r
        own = gap_to(ref)
        others = sorted((gap_to(x), x) for x in f.atoms if x != ref)
        residues = {r for r, _ in f.residue_atoms()}
        others = sorted(others + [(pt_box_gap(ctr, box) - r, '%s (%s)' % (o, t)) for o, k, t, box in f.texts()
                                  if k == 'text' and o in residues and o != ref])     # a residue name beside it
        if others and others[0][0] < own:
            out.append('%s: the circle is nearer to %s (%.1f pt) than to its own atom (%.1f pt)' % (ref, others[0][1], others[0][0], own))
            continue
        sym = f.symbol_box(ref)
        if sym is not None:
            gs = pt_box_gap(ctr, sym) - r
            if gs > CHARGE_GAP_MAX_PT:
                out.append('%s: the circle is %.1f pt from its symbol letter (more than %.1f: not next to it, e.g. after its H)' % (ref, gs, CHARGE_GAP_MAX_PT))
            box = f.label_box(ref)
            tail = _tail_box(box, sym)
            if tail is not None and pt_box_gap(ctr, tail) < pt_box_gap(ctr, sym):
                out.append('%s: the circle sits by the hydrogens of %r, not by the %s' % (ref, f.atoms[ref]['label'], f.atoms[ref]['el']))
        else:
            if own > 0.6 * f.bond_pt:
                out.append('%s: the circle is %.1f pt from its (skeletal) atom' % (ref, own))
    return out


def _tail_box(box, sym):
    """The part of a label box beside the symbol letter (the hydrogens), or None for a one-letter label."""
    if box is None or sym is None:
        return None
    if box[2] - sym[2] > 2.0:
        return (sym[2], box[1], box[2], box[3])
    if sym[0] - box[0] > 2.0:
        return (box[0], box[1], sym[0], box[3])
    return None


def det_ion_text(f):
    out = []
    by = _charges_by_ref(f)
    for ref, a in f.atoms.items():
        if a.get('charge') and (a.get('ion_text') or abs(int(a['charge'])) >= 2):
            kinds = [c['kind'] for c in by.get(ref, [])]
            if 'circle' in kinds or a.get('circled'):
                out.append('%s: the charge %+d must be superscript text, not a circle' % (ref, a['charge']))
            elif kinds and 'text' not in kinds:
                out.append('%s: the charge %+d is drawn as %s' % (ref, a['charge'], kinds))
            # a sign wholly below the middle of its symbol reads as a subscript (Zn with 2+ at its lower right)
            sym = f.symbol_box(ref) if a.get('label') else None
            for c in by.get(ref, []):
                if c['kind'] == 'text' and sym is not None and c.get('box') and c['box'][1] >= (sym[1] + sym[3]) / 2.0:
                    out.append(Finding('%s: the charge %s sits below the middle of the symbol and reads as a subscript' % (
                        ref, c.get('text') or '%+d' % a['charge']), atoms=[ref], kind='subscript charge'))
    return out


def det_number_size(f):
    want = float(f.style.get('number_size_pt', 8.0))
    out = ['number %r of %s is %.2f pt, %.2f asked' % (n['text'], n['ref'], n['size'], want)
           for n in f.report['numbers'] if n['size'] is not None and abs(n['size'] - want) > SIZE_TOL_PT]
    out += ['number %r of %s is %.2f pt after reload' % (n['text'], n['ref'], n['size'])
            for n in f.reload['numbers'] if n['size'] is not None and abs(n['size'] - want) > SIZE_TOL_PT]
    return out


def det_number_on_h(f):
    out = []
    drawn = {}
    for n in f.report['numbers']:
        drawn.setdefault(n['ref'], []).append(n)
    for ref, ns in drawn.items():
        a = f.atoms.get(ref)
        for n in ns:
            if a is None:
                out.append('number %r on an atom the figure does not have (%s)' % (n['text'], ref))
            elif a['el'] == 'H' and a.get('label'):
                out.append('number %r on the H %s drawn as a letter' % (n['text'], ref))
            elif not a.get('number'):
                out.append('number %r on %s, which asks for none' % (n['text'], ref))
            elif n['text'] != a['number']:
                out.append('number of %s reads %r, %r asked' % (ref, n['text'], a['number']))
        if a is not None and a.get('number') and len(ns) > 1:
            out.append('%d numbers drawn on %s' % (len(ns), ref))
    for ref, a in f.atoms.items():
        if a.get('number') and ref not in drawn:
            out.append('number %r of %s is not drawn' % (a['number'], ref))
    return out


def det_number_place(f, rows=None):
    out = []
    numbers = [n for n in f.report['numbers'] if n['box'] and n['ref'] in f.atoms]
    for n in numbers:
        ref, box = n['ref'], n['box']
        cx = (box[0] + box[2]) / 2.0
        sym = f.symbol_box(ref)
        p = f.xy(ref)
        own = box_gap(box, sym) if sym is not None else pt_box_gap(p, box)
        # (a) on the side of the symbol: not past the symbol letter on the side of the hydrogens (beside it, or above or
        # below it; the side taken from the written H itself when there is one, as an H2 under the symbol reaches right)
        cy = (box[1] + box[3]) / 2.0
        hs = [p['box'] for p in f.report['pieces'].get(ref) or [] if sym is not None and p['text'] == 'H' and p['box'] != sym]
        side_ok = True
        if hs:
            hx, hy = (hs[0][0] + hs[0][2]) / 2.0, (hs[0][1] + hs[0][3]) / 2.0
            if hx > sym[2]:
                side_ok = not cx > sym[2]
            elif hx < sym[0]:
                side_ok = not cx < sym[0]
            elif hy < sym[1]:
                side_ok = not cy < sym[1]
            elif hy > sym[3]:
                side_ok = not cy > sym[3]
        else:
            tail = _tail_box(f.label_box(ref), sym)
            if tail is not None:
                if tail[0] >= sym[2] - 0.01 and cx > sym[2]:
                    side_ok = False
                if tail[2] <= sym[0] + 0.01 and cx < sym[0]:
                    side_ok = False
        # (b) clearly nearest to its own atom (other atoms by the glyphs of their labels, or their points)
        others = [(f.gap_to_atom(box, x), 'atom %s' % x) for x in f.atoms if x != ref]
        others += [(box_gap(box, m['box']), 'number of %s' % m['ref']) for m in numbers if m is not n]
        # another atom's charge circle is not an atom: overlap_charge keeps it clear of the number, but it does not take it
        og, ow = min(others) if others else (99.0, '')
        margin = og - own
        # (c) not between labels: no other atom's letters close by
        letters = min([box_gap(box, b) for x in f.atoms if x != ref and f.labeled(x) for b in f.label_parts(x)] or [99.0])
        # (d) not beside the H written with its own atom: it would read as the H's count (H4, 2H)
        own_h = min([box_gap(box, p['box']) for p in f.report['pieces'].get(ref) or []
                     if sym is not None and p['box'] != sym and re.fullmatch(r'H|\d+', p['text'])] or [99.0])
        if rows is not None:
            rows.append({'number': n['text'], 'ref': ref, 'own_gap_pt': round(own, 2), 'nearest_other': ow,
                         'nearest_other_gap_pt': round(og, 2), 'margin_pt': margin, 'other_letters_pt': round(letters, 2),
                         'own_h_pt': round(own_h, 2), 'symbol_side': side_ok})
        if not side_ok:
            out.append('number %r of %s is past its symbol, on the side of its hydrogens (%r)' % (n['text'], ref, f.atoms[ref]['label']))
        if margin < 0:
            out.append(Finding('number %r of %s is nearer %s (%.1f pt) than its own atom (%.1f pt)' % (n['text'], ref, ow, og, own),
                               value=og, kind='number nearer atom' if ow.startswith('atom ') else 'number nearer'))
        elif margin < NUMBER_OWN_MARGIN_PT:
            out.append(Finding('number %r of %s: %s is %.1f pt away, its own atom %.1f pt (margin under %.1f pt)' % (
                n['text'], ref, ow, og, own, NUMBER_OWN_MARGIN_PT),
                               kind='number margin', warning=True, value=margin, threshold=NUMBER_OWN_MARGIN_PT, atoms=[ref], arrows=()))
        if letters < NUMBER_LETTER_CLEAR_PT:
            out.append(Finding('number %r of %s is %.1f pt from another atom\'s letters (between two labels)' % (n['text'], ref, letters),
                               kind='number letters', warning=True, value=letters, threshold=NUMBER_LETTER_CLEAR_PT, atoms=[ref]))
        if own_h < NUMBER_LETTER_CLEAR_PT:
            out.append('number %r of %s is %.1f pt from the H written with its atom (reads as the H\'s count)' % (n['text'], ref, own_h))
    return out


def det_number_clear(f):
    sc = f.scene()
    out = []
    texts = f.texts()
    ink = sc['bonds'] + sc['marks']
    ink_boxes = _boxes(ink)
    for n in f.report['numbers']:
        if not n['box']:
            continue
        nb = box_shape(n['box'])
        worst = (99.0, '', (), ())
        # Preserve the original tie break on gap and description.
        def consider(gap, what, arrows=(), hbonds=()):
            nonlocal worst
            if (gap, what) < worst[:2]:
                worst = gap, what, arrows, hbonds
        for s in (ink[i] for i in _near(ink_boxes, nb.bbox, NUMBER_CLEAR_PT)):
            consider(shape_clear(nb, s), _ink_name(s), hbonds=_ink_hbonds(s))
        for aid, shapes in sc['arrows']:
            consider(_min_clear(nb, shapes, NUMBER_CLEAR_PT, overlap_only=False), 'arrow %s' % aid, (aid,))
        for c in _circles(f):
            consider(pt_box_gap(c['center'], n['box']) - c['outer_d'] / 2.0, 'circle of %s' % c['ref'])
        for owner, kind, text, box in texts:
            if kind == 'number' and owner == n['ref'] and box == n['box']:
                continue
            consider(box_gap(n['box'], box), '%s %r' % (kind, text))
        if worst[0] < 0:
            out.append(Finding('number %r of %s overlaps %s by %.2f pt' % (n['text'], n['ref'], worst[1], -worst[0]),
                               arrows=worst[2], hbonds=worst[3]))
        elif worst[0] < NUMBER_CLEAR_PT:
            out.append(Finding('number %r of %s is %.2f pt from %s (needs %.1f)' % (n['text'], n['ref'], worst[0], worst[1], NUMBER_CLEAR_PT),
                               kind='number clearance', warning=True, arrows=worst[2], hbonds=worst[3], atoms=[n['ref']], value=worst[0], threshold=NUMBER_CLEAR_PT))
    return out


def _bond_kind(f, b):
    la, lb = f.labeled(b['a']), f.labeled(b['b'])
    return 2 if la and lb else 1 if la or lb else 0


def _report_bonds(f):
    if not hasattr(f, '_measured_bonds'):
        f._measured_bonds = _match_report_bonds(f)
    return f._measured_bonds


def _match_report_bonds(f):
    by = {r['key']: r for r in f.report['bonds']}
    return [(b, by.get(tuple(sorted((b['a'], b['b']))))) for b in f.bonds
            if not any(f.atoms[r].get('hidden_h') or f.atoms[r].get('center') for r in (b['a'], b['b']))]


def _stretch_ok(f, b, r):
    """A bond grown for the local curved arrow named in the report (one that starts or ends at this bond), for the seat
    of the number of one of its atoms, or for room between crowded labels, to at most STRETCH_MAX standard lengths."""
    poly_ends = _polymer_crossing_refs(f)
    if b['a'] in poly_ends or b['b'] in poly_ends:
        return r['length'] is not None and f.bond_pt - LENGTH_TOL_PT <= r['length'] <= 2.6 * f.bond_pt + LENGTH_TOL_PT
    if r.get('stretched_for') in ('number', 'room'):
        return ((r['stretched_for'] == 'room' or any((f.atoms.get(x) or {}).get('number') for x in (b['a'], b['b'])))
                and r['length'] is not None and r['length'] <= STRETCH_MAX * f.bond_pt + LENGTH_TOL_PT)
    arrow = next((c for c in f.curved if c['id'] == r.get('stretched_for')), None)
    ends = [e['refs'] for e in (arrow['from'], arrow['to']) if e['kind'] == 'bond'] if arrow else []
    return (any(set(x) == {b['a'], b['b']} for x in ends) and r['length'] is not None
            and r['length'] <= STRETCH_MAX * f.bond_pt + LENGTH_TOL_PT)


def one_label_reference(f):
    vis = [r['visible'] for b, r in _report_bonds(f) if r and r['visible'] and _bond_kind(f, b) == 1 and float(b['order']) == 1
           and not r['lengthened'] and not r.get('stretched_for')]
    return statistics.median(vis) if vis else None


def _length_warning(f, b, r, text):
    return Finding(text, atoms=(b['a'], b['b']), arrows=(), kind='bond length',
                   warning=True, value=r['length'], threshold=f.bond_pt)


def det_label_bonds(f):
    out = []
    for b, r in _report_bonds(f):
        if _bond_kind(f, b) != 2:
            continue
        name = '%s-%s' % (b['a'], b['b'])
        if r is None or r['length'] is None or r['visible'] is None:
            out.append('%s: missing standard-length/visible-line measurement' % name)
            continue
        # longer than standard only as far as needed to show LINE_SHOW of line (a dot-like line, or a bond a curved arrow uses)
        if abs(r['length'] - f.bond_pt) > LENGTH_TOL_PT and r['visible'] > LINE_SHOW * f.bond_pt + LENGTH_TOL_PT \
                and not _stretch_ok(f, b, r):
            out.append(_length_warning(f, b, r, '%s (two labels): %.2f pt long; standard is %.1f pt' % (name, r['length'], f.bond_pt)))
        if r['visible'] < LINE_DOT * f.bond_pt - LENGTH_TOL_PT and tuple(sorted((b['a'], b['b']))) not in _ring_bonds(f):
            out.append('%s (two labels): its line shows only %.1f pt and reads as a dot' % (name, r['visible']))
    return out


def det_one_label_bonds(f):
    out = []
    for b, r in _report_bonds(f):
        if _bond_kind(f, b) != 1:
            continue
        if r is None or r['length'] is None or r['visible'] is None:
            out.append('%s-%s: missing standard-length/visible-line measurement' % (b['a'], b['b']))
            continue
        if r['visible'] <= float(f.style['line_width_pt']):
            out.append('%s-%s (one label): no readable visible bond line' % (b['a'], b['b']))
        name = '%s-%s' % (b['a'], b['b'])
        if (r['lengthened'] or (r['length'] is not None and abs(r['length'] - f.bond_pt) > LENGTH_TOL_PT)) and not _stretch_ok(f, b, r):
            out.append(_length_warning(f, b, r, '%s (label at one end): %.2f pt long%s; it keeps the standard %.1f pt' % (
                name, r['length'] or float('nan'), ', marked lengthened' if r['lengthened'] else '', f.bond_pt)))
        # a label with H (NH2, OH) meets its bond with the heavy atom: the H written toward the bond read as bonded
        for ref, other in ((b['a'], b['b']), (b['b'], b['a'])):
            a = f.atoms[ref]
            if a.get('kind', 'atom') != 'atom' or a['el'] in ('C', 'H') or not a.get('label'):
                continue
            sym = f.symbol_box(ref)
            hs = [p['box'] for p in f.report['pieces'].get(ref) or [] if p['text'] == 'H']
            if sym is None or not hs:
                continue
            h = min(hs, key=lambda q: box_gap(q, sym))
            ux, uy = (h[0] + h[2] - sym[0] - sym[2]) / 2.0, (h[1] + h[3] - sym[1] - sym[3]) / 2.0
            (x0, y0), (x1, y1) = f.xy(ref), f.xy(other)
            vx, vy = x1 - x0, y1 - y0
            if math.hypot(ux, uy) > 1e-6 and math.hypot(vx, vy) > 1e-6 and (ux * vx + uy * vy) / math.hypot(ux, uy) / math.hypot(vx, vy) > 0.7:
                out.append('%s: the bond meets the H of label %s at %s; the heavy atom stands at the bond' % (name, a['label'], ref))
    return out


def det_bond_lengths(f):
    out = []
    for b, r in _report_bonds(f):
        if r is None:
            out.append('%s-%s: not in the report' % (b['a'], b['b']))
            continue
        if _bond_kind(f, b) != 0 or r['length'] is None:
            continue
        if abs(r['length'] - f.bond_pt) > LENGTH_TOL_PT and not _stretch_ok(f, b, r):
            out.append(_length_warning(f, b, r, '%s-%s: %.2f pt long, the standard is %.1f pt' % (b['a'], b['b'], r['length'], f.bond_pt)))
    return out


def det_colors(f):
    out = []
    for ref, a in f.atoms.items():
        g = f.reload['atoms'].get(ref)
        if g is not None and norm_color(a.get('color')) != g['color']:
            out.append('%s: color %s after reload, %s asked' % (ref, g['color'] or 'black', norm_color(a.get('color')) or 'black'))
    for b in f.bonds:
        g = f.reload['bonds'].get(tuple(sorted((b['a'], b['b']))))
        if g is not None and norm_color(b.get('color')) != g['color']:
            out.append('bond %s-%s: color %s after reload, %s asked' % (b['a'], b['b'], g['color'] or 'black', norm_color(b.get('color')) or 'black'))
    for ref, a in f.atoms.items():                    # a residue's color is on its name
        caps = [c for c in f.reload['captions'] if c['role'] == 'residue' and c['text'] == a.get('label')]
        if a.get('kind') == 'residue' and caps and norm_color(a.get('color')) not in [c['color'] for c in caps]:
            out.append('residue name %r: color %s after reload, %s asked' % (a['label'], '/'.join(sorted({c['color'] or 'black' for c in caps})),
                                                                             norm_color(a.get('color')) or 'black'))
    if f.svg_text:
        want = {norm_color(a.get('color')) for a in f.atoms.values()} | {norm_color(b.get('color')) for b in f.bonds}
        want.discard(None)
        used = _svg_colors(f.svg_text)
        for c in sorted(want - set(used)):
            out.append('SVG: the color %s asked for is not used' % c)
        for c in sorted(set(used) - want - {'#ffffff'}):
            out.append('SVG: %d element(s) use %s, which nothing asks for' % (used[c], c))
    return out


def _paints(el):
    """The fill and the stroke of an SVG element, from its style attribute before its own attributes."""
    st = {k.strip(): v.strip() for k, v in (kv.split(':', 1) for kv in (el.get('style') or '').split(';') if ':' in kv)}
    return st.get('fill', el.get('fill')), st.get('stroke', el.get('stroke'))


def _svg_colors(svg_text):
    root = ET.fromstring(svg_text.encode('utf-8'))
    used = {}
    for el in root.iter():
        tag = co.local(el.tag)
        for v in _paints(el):
            c = norm_color(v)
            if c is None or (tag == 'rect' and c == '#ffffff') or (tag == 'svg'):
                continue
            used[c] = used.get(c, 0) + 1
    return used


def _wheland_cdxml(f, rings):
    """Check the visible CDXML as well as the restored contributor in the reader."""
    try:
        root = ET.fromstring(f.cdxml_text[f.cdxml_text.index('<CDXML'):])
        refs = list(f.atoms)
        nodes = {refs[int(n.get('AtomNumber'))]: n for n in root.iter('n') if n.get('AtomNumber') is not None}
        orders = {frozenset((b.get('B'), b.get('E'))): float(b.get('Order', '1')) for b in root.iter('b')}
        signs = [tuple(map(float, g.get('BoundingBox').split()[:2])) for g in root.iter('graphic')
                 if g.get('SymbolType') == 'CirclePlus']
        for ring in rings:
            ids = [nodes[r].get('id') for r in ring]
            ps = [tuple(map(float, nodes[r].get('p').split())) for r in ring]
            center = tuple(sum(c) / 6 for c in zip(*ps))
            if [orders.get(frozenset(pair)) for pair in zip(ids, ids[1:] + ids[:1])] != [1, 1.5, 1.5, 1.5, 1.5, 1]:
                yield 'CDXML: delocalization must exclude the saturated carbon'
            if not any(math.dist(center, p) < .01 * f.bond_pt for p in signs):
                yield 'CDXML: missing circled charge at the Wheland ring center'
    except (AttributeError, KeyError, IndexError, TypeError, ValueError, ET.ParseError):
        yield 'CDXML: incomplete Wheland group'


def det_cdxml(f):
    """figure.cdxml (what ChemDraw opens), read back by Octet's CDXML reader without Octet's JSON layer."""
    if not f.reload['present']:
        return []                                       # graph reports the missing reload
    c = f.reload['cdxml']
    if c is None:
        return ['no CDXML-only reload ("cdxml_only" in reload.json): the file for ChemDraw was not read back']
    out = []
    rings = [r for panel in f.resolved['panels'] for r in panel.get('wheland', [])]
    if rings:
        out.extend(_wheland_cdxml(f, rings))
    if c['lost']:
        out.append('CDXML alone: the reader lost %d item(s): %s' % (c['lost'], json.dumps(c['lost_raw'], ensure_ascii=False)[:200]))
    want, have = set(f.atoms), set(c['atoms'])
    captions = f.caption_abbrevs()
    if want - have:
        out.append('CDXML alone: atoms missing: %s' % sorted(want - have)[:12])
    if have - want:
        out.append('CDXML alone: atoms the figure does not have: %s' % sorted(have - want)[:12])
    for ref in sorted(want & have):
        a, g = f.atoms[ref], c['atoms'][ref]
        q = int(a.get('charge') or 0)
        # an abbreviation is written as a label ChemDraw does not read as chemistry; the reader may still take an element
        # from its first letters (P1 as phosphorus), so it is checked by its text below
        if g['el'] is not None and g['el'] != a['el'] and a.get('kind') != 'abbrev':
            out.append('CDXML alone: %s is %s, %s asked' % (ref, g['el'], a['el']))
        if g['charge'] != q:
            out.append('CDXML alone: %s has charge %+d, %+d asked' % (ref, g['charge'], q))
        if a.get('kind') == 'abbrev' and ref not in captions and g['label'] != a['label']:
            out.append('CDXML alone: %s reads %r, %r asked' % (ref, g['label'], a['label']))
        if a.get('ts') and a.get('kind', 'atom') == 'atom' and g['h'] != int(a.get('h') or 0):
            out.append('CDXML alone: TS %s has %s H, %s asked' % (ref, g['h'], a.get('h') or 0))
        if a.get('circled') and g.get('circled') is False:
            out.append('CDXML alone: the charge of %s is not circled' % ref)
        if g['color'] != norm_color(a.get('color')):
            out.append('CDXML alone: %s is %s, %s asked' % (ref, g['color'] or 'black', norm_color(a.get('color')) or 'black'))
    wb = {tuple(sorted((b['a'], b['b']))): b for b in f.bonds}
    if set(wb) - set(c['bonds']):
        out.append('CDXML alone: bonds missing: %s' % sorted(set(wb) - set(c['bonds']))[:8])
    if set(c['bonds']) - set(wb):
        out.append('CDXML alone: bonds the figure does not have: %s' % sorted(set(c['bonds']) - set(wb))[:8])
    for key in sorted(set(wb) & set(c['bonds'])):
        g, b = c['bonds'][key], wb[key]
        if not order_ok(2 if b.get('style') == '1.5' else b['order'], g['order']):
            out.append('CDXML alone: bond %s-%s has order %s, %s asked' % (key[0], key[1], g['order'], b['order']))
        if g['color'] != norm_color(b.get('color')):
            out.append('CDXML alone: bond %s-%s is %s, %s asked' % (key[0], key[1], g['color'] or 'black', norm_color(b.get('color')) or 'black'))
    out += ['CDXML alone: ' + x for x in _kekule_doubles(wb, c['bonds'], 'in the CDXML alone')]
    out += ['CDXML alone: ' + x for x in _style_issues(wb, c['bonds'], 'in the CDXML alone')]
    out += _arrow_counts(f, c, 'in the CDXML alone')
    for a in c['arrows']:
        if a['color'] is not None:
            out.append('CDXML alone: %s arrow %s is %s' % (a['kind'], a.get('id') or '', a['color']))
    heads = collections.Counter(str(a['head']).lower() for a in c['arrows'] if a['kind'] == 'curved')
    full = collections.Counter(str(a['head']).lower() for a in f.reload['arrows'] if a['kind'] == 'curved')
    if heads != full:
        out.append('CDXML alone: curved arrow heads %s, the full file has %s' % (dict(heads), dict(full)))
    # texts (titles, conditions, free texts, residue names) and numbers: the same as in the full file
    caps = collections.Counter((x['text'], x['role']) for x in c['captions'])
    full_caps = collections.Counter((x['text'], x['role']) for x in f.reload['captions'])
    for (text, role), n in sorted((full_caps - caps).items(), key=str):
        out.append('CDXML alone: %s %r missing (%d)' % (role or 'text', text, n))
    for (text, role), n in sorted((caps - full_caps).items(), key=str):
        out.append('CDXML alone: %s %r that the full file does not have (%d)' % (role or 'text', text, n))
    out += _residue_names(f, c, 'in the CDXML alone')
    nums = {(n['ref'], n['text']) for n in c['numbers']}
    for ref, a in sorted(f.atoms.items()):
        if a.get('number') and not (a['el'] == 'H' and a.get('label')) and (ref, a['number']) not in nums:
            out.append('CDXML alone: number %r of %s missing' % (a['number'], ref))
    want_size = float(f.style.get('number_size_pt', 8.0))
    for n in c['numbers']:
        if n['size'] is not None and abs(n['size'] - want_size) > SIZE_TOL_PT:
            out.append('CDXML alone: number %r of %s is %.2f pt' % (n['text'], n['ref'], n['size']))
    return out


def _frame_bonds(f):
    """Single bonds whose middle lies on their own ink: those between two skeletal atoms, else (a figure without one,
    such as CH3-I) every plain single bond (a bond at a label still shows its middle)."""
    visible = [b for b in f.bonds if not any(f.atoms[r].get('hidden_h') for r in (b['a'], b['b']))]
    plain = [b for b in visible if _bond_kind(f, b) == 0 and float(b['order']) == 1 and b.get('style') not in ('partial', '1.5')]
    return plain or [b for b in visible if float(b['order']) == 1 and (b.get('style') or 'plain') in ('plain', 'coord')]


def det_frame(f):
    """The report's atom positions must lie on the SVG's bond ink (same frame, same drawing), and the text must have
    been measured in the font the SVG names (the backend's font_check: Arial, or a font with Arial's widths)."""
    sc = f.scene()
    if not f.svg_text:
        return ['figure.svg is missing']
    out = []
    fc = f.report.get('font') or {}
    if fc.get('checked') and _num(fc.get('ratio')) is not None and abs(float(fc['ratio']) - 1.0) > FONT_TOL:
        out.append('the text was measured in a font %.1f %% %s than %s (the browser has no %s or a font with its widths, '
                   'such as Liberation Sans): labels, gaps and visible lines differ from the SVG shown in %s' % (
                       abs(float(fc['ratio']) - 1.0) * 100, 'wider' if float(fc['ratio']) > 1 else 'narrower',
                       fc.get('font'), fc.get('font'), fc.get('font')))
    plain = _frame_bonds(f)
    if not plain or not sc['bonds']:
        return out
    miss = 0
    mids = []
    for b in plain:
        pa, pb = f.xy(b['a']), f.xy(b['b'])
        mids.append(((pa[0] + pb[0]) / 2.0, (pa[1] + pb[1]) / 2.0))
    # only the ink whose bbox is within 3 pt of a bond's middle along x and y can pass dist_pt_box < 3
    for mid, cands in zip(mids, _near_pairs(_boxes([m + m for m in mids]), _boxes(sc['bonds']), 3.0)):
        ink = [s for s in (sc['bonds'][i] for i in cands) if co.dist_pt_box(mid, s.bbox) < 3.0]
        near = min(co.dist_pt_seg(mid[0], mid[1], *s.pts[i], *s.pts[(i + 1) % len(s.pts)])
                   for s in ink for i in range(len(s.pts))) if ink else 99.0
        if near > 1.0:
            miss += 1
    if miss > len(plain) / 2.0:
        out.append('%d of %d plain bonds have no SVG ink at their reported position: report.json and figure.svg do not use '
                   'the same frame (points in the SVG user frame) or are not the same drawing' % (miss, len(plain)))
    return out


def _axis_rows(p, q, shapes):
    """Each shape projected on the line p-q: (lowest and highest along it, mean and spread across it, shape)."""
    length = math.dist(p, q)
    ux, uy = (q[0] - p[0]) / length, (q[1] - p[1]) / length
    rows = []
    for s in shapes:
        along = [(x - p[0]) * ux + (y - p[1]) * uy for x, y in s.pts]
        across = [-(x - p[0]) * uy + (y - p[1]) * ux for x, y in s.pts]
        rows.append((min(along), max(along), sum(across) / len(across), max(across) - min(across), s))
    return rows


def _joined_marks(shapes):
    """The backend can cut one mark into polygons that share an edge; those pieces are read as one mark (their hull)."""
    root = list(range(len(shapes)))

    def top(i):
        while root[i] != i:
            i = root[i]
        return i
    for i, j in itertools.combinations(range(len(shapes)), 2):
        if sum(any(math.dist(v, w) < .01 for w in shapes[j].pts) for v in shapes[i].pts) >= 2:
            root[top(j)] = top(i)
    out = []
    for r in sorted({top(i) for i in range(len(shapes))}):
        part = [s for i, s in enumerate(shapes) if top(i) == r]
        if len(part) == 1:
            out.append(part[0])
            continue
        pts = sorted({v for s in part for v in s.pts})

        def half(seq):
            h = []
            for v in seq:
                while len(h) > 1 and (h[-1][0] - h[-2][0]) * (v[1] - h[-2][1]) - (h[-1][1] - h[-2][1]) * (v[0] - h[-2][0]) <= 0:
                    h.pop()
                h.append(v)
            return h[:-1]
        mark = co.Shape(part[0].cls, 'poly', half(pts) + half(pts[::-1]), True, True, 0.0, '')
        mark.owner = part[0].owner
        out.append(mark)
    return out


def _styled_ink(f, b):
    """Each mark of this bond (the saved SVG polygons, a cut mark joined), projected along/across its axis."""
    p, q = f.xy(b['a']), f.xy(b['b'])
    own = (('bond', (b['a'], b['b'])), ('bond', (b['b'], b['a'])))
    return _axis_rows(p, q, _joined_marks([s for s in f.scene()['bonds'] if s.owner in own]))


def _dash_findings(f, rows, style):
    """Marks of a dashed or dotted line: at least three, apart, none solid; round at the line width when dotted."""
    if len(rows) < 3:
        return ['fewer than three visible marks']
    ordered = sorted(rows, key=lambda r: r[0])
    lengths = [r[1] - r[0] for r in ordered]
    widths = [r[3] for r in ordered]
    gaps = [b[0] - a[1] for a, b in zip(ordered, ordered[1:])]
    line = float(f.style['line_width_pt'])
    if style == 'dotted' and any(abs(a - b) > .15 or a > 1.35 * line or a < .65 * line for a, b in zip(lengths, widths)):
        return ['partial-line marks are not round dots at the line width']
    if any(length >= .7 * f.bond_pt for length in lengths):
        return ['partial line is solid rather than dotted/dashed']
    if min(gaps) <= 0:
        return ['line marks touch']
    return []


def _styled_label_clear(f, rows):
    return any(shape_clear(box_shape(box), row[4]) <= 0
               for _, kind, _, box in f.texts() if kind == 'label' for row in rows)


def det_partial_dashes(f):
    out = []
    for b in f.bonds:
        if b.get('style') != 'partial':
            continue
        rows = _styled_ink(f, b)
        bad = _dash_findings(f, rows, f.resolved.get('drawing', {}).get('partial_bonds', 'dashed'))
        if any(abs(r[2]) > .25 or r[3] > float(f.style['line_width_pt']) + .2 for r in rows):
            bad.append('partial-bond marks are not on the bond axis')
        if _styled_label_clear(f, rows):
            bad.append('a partial bond is too close to a label')
        out += [Finding('%s-%s: %s' % (b['a'], b['b'], msg), atoms=(b['a'], b['b']), kind=msg) for msg in bad]
    return out


def _inner_side(f, b):
    """Side of bond b that faces its ring (the backend's choice: octet_draw.delocalized_ring and ring_side, which turns
    away from a partial bond leaving an end at a narrow angle), else its neighbors."""
    a, z = b['a'], b['b']
    adj = {r: [n for n in f.nbrs[r] if frozenset((r, n)) != frozenset((a, z))] for r in f.nbrs}
    styles = {frozenset((e['a'], e['b'])): e.get('style') for e in f.bonds}
    ring = delocalized_ring(adj, a, z, styles)
    p, q = f.xy(a), f.xy(z)
    if ring:
        def cross(r):
            return (q[0] - p[0]) * (f.xy(r)[1] - p[1]) - (q[1] - p[1]) * (f.xy(r)[0] - p[0])
        def angle(end, r):
            o, t = (p, q) if end == a else (q, p)
            d = math.degrees(math.atan2(f.xy(r)[1] - o[1], f.xy(r)[0] - o[0]) - math.atan2(t[1] - o[1], t[0] - o[0])) % 360
            return min(d, 360 - d)
        value = ring_side(ring, styles, cross, angle)
        return math.copysign(1, value) if abs(value) > .01 else 0
    neighbors = [r for r in f.nbrs[a] + f.nbrs[z] if r not in (a, z)]
    cross = sum((q[0] - p[0]) * (f.xy(r)[1] - p[1]) -
                (q[1] - p[1]) * (f.xy(r)[0] - p[0]) for r in neighbors)
    return math.copysign(1, cross) if abs(cross) > .01 else None


def det_delocalized_bonds(f):
    out = []
    corners = collections.defaultdict(list)
    for b in f.bonds:
        if b.get('style') != '1.5':
            continue
        rows = _styled_ink(f, b)
        solid = [r for r in rows if abs(r[2]) < .3]
        dashed = [r for r in rows if abs(r[2]) >= .3]
        bad = _dash_findings(f, dashed, f.resolved.get('drawing', {}).get('partial_bonds', 'dashed'))
        if len(solid) != 1 or (solid and solid[0][1] - solid[0][0] < .4 * f.bond_pt):
            bad.append('missing continuous solid line on the bond axis')
        if dashed:
            for ref in (b['a'], b['b']):
                for other, marks in corners[ref]:
                    if any(shape_clear(r[4], s[4]) <= 0 for r in dashed for s in marks):
                        bad.append('second line touches the dashed line to %s at %s' % (other, ref))
                corners[ref].append((b['b'] if ref == b['a'] else b['a'], dashed))
            spacing = f.bond_pt * float(f.style['double_spacing'])
            side = _inner_side(f, b)
            if any(abs(abs(r[2]) - spacing) > .25 or r[3] > float(f.style['line_width_pt']) + .2 for r in dashed):
                bad.append('second line is not parallel at the double-bond spacing')
            if side is not None and any(r[2] * side <= 0 for r in dashed):
                bad.append('dotted second line is outside its ring')
            if max(r[2] for r in dashed) - min(r[2] for r in dashed) > .25:
                bad.append('dots are not on one side of the solid line')
        if _styled_label_clear(f, rows):
            bad.append('a 1.5 bond is too close to a label')
        out += [Finding('%s-%s: %s' % (b['a'], b['b'], msg), atoms=(b['a'], b['b']), kind=msg) for msg in bad]
    return out


def det_ts_brackets(f):
    out = []
    groups = collections.defaultdict(list)
    for ref, a in f.atoms.items():
        if a.get('ts'):
            groups[a['species']].append(ref)
    for sid, refs in groups.items():
        for when, rl in _models(f, 'reload'):
            if not rl:
                out.append('%s: no %s TS frame' % (sid, when))
                continue
            if any(r not in rl['atoms'] for r in refs):
                out.append('%s: %s is missing TS atoms' % (sid, when))
                continue
            def encloses(b):
                return b.get('kind') == 'brackets' and all(
                    min(b['x1'], b['x2']) < rl['atoms'][r]['x'] < max(b['x1'], b['x2']) and
                    min(b['y1'], b['y2']) < rl['atoms'][r]['y'] < max(b['y1'], b['y2']) for r in refs)
            frames = [b for b in rl['boxes'] if encloses(b)]
            if len(frames) != 1:
                out.append('%s: %s needs exactly one square bracket pair' % (sid, when))
                continue
            b = frames[0]
            left, top, right, bottom = min(b['x1'], b['x2']), min(b['y1'], b['y2']), max(b['x1'], b['x2']), max(b['y1'], b['y2'])
            marks = [c for c in rl['captions'] if c['text'] == '‡' and c.get('x') is not None
                     and 0 < c['x'] - right < 1 and abs(c['y'] - top) < 1]
            if len(marks) != 1:
                out.append('%s: %s needs one upper-right double dagger' % (sid, when))
            if when != 'reload':
                continue
            p = f.xy(refs[0]); a = rl['atoms'][refs[0]]
            dx, dy = p[0] - a['x'] * f.bond_pt, p[1] - a['y'] * f.bond_pt
            left, right = left * f.bond_pt + dx, right * f.bond_pt + dx
            top, bottom = top * f.bond_pt + dy, bottom * f.bond_pt + dy
            nib = min(.25 * f.bond_pt, (right - left) / 3)
            points = [(left + nib, top), (left, top), (left, bottom), (left + nib, bottom),
                      (right - nib, top), (right, top), (right, bottom), (right - nib, bottom)]
            bracket = [co.Shape('bond', 'line', points[i:i + 2], False, False,
                                float(f.style['line_width_pt']) / 2, 'TS bracket') for i in (0, 1, 2, 4, 5, 6)]
            # Check the exported ink as well as the saved shape.
            if any(min((co.dist_pt_box(((s.pts[0][0] + s.pts[1][0]) / 2, (s.pts[0][1] + s.pts[1][1]) / 2), ink.bbox)
                        for ink in f.scene()['bonds']), default=99) > .5 for s in bracket):
                out.append('%s: bracket ink is missing from SVG' % sid)
            for ref in refs:
                shapes = [box_shape(box) for box in f.label_parts(ref)] or [disk_shape(f.xy(ref), .3)]
                if any(shape_clear(s, edge) < 1.0 for s in shapes for edge in bracket):
                    out.append('%s: brackets touch atom %s' % (sid, ref))
            if any(shape_clear(box_shape(box), edge) <= 0 for _, _, text, box in f.texts()
                   if text != '‡' for edge in bracket):
                out.append('%s: brackets touch text' % sid)
            mark_boxes = [t['box'] for t in f.report['texts'] if t['text'] == '‡' and t['box']
                          and right < _center(t['box'])[0] < right + f.bond_pt and abs(_center(t['box'])[1] - top) < f.bond_pt]
            if len(mark_boxes) != 1:
                out.append('%s: double dagger is not drawn at upper right' % sid)
            else:
                mark = box_shape(mark_boxes[0])
                others = f.scene()['bonds'] + f.scene()['marks']
                others += [s for _, ss in f.scene()['arrows'] for s in ss]
                others += [box_shape(box) for _, _, text, box in f.texts() if text != '‡']
                if any(shape_clear(mark, s) < 1.0 for s in others):
                    out.append('%s: double dagger touches other ink/text' % sid)
    return out


def det_polymer_sru(f):
    from spec_data import plain_text
    out = []
    # Parse exported figure.cdxml once (fail-closed if missing, empty, or malformed).
    cdxml_root = None
    node_by_ref, node_pos, bond_by_pair, bond_ends, bracket_box = {}, {}, {}, {}, {}
    has_poly = any(bx.get('polymer') for p in f.resolved.get('panels', []) for bx in p.get('boxes', []))
    if has_poly and not getattr(f, 'planning', False):
        if not f.cdxml_text or not f.cdxml_text.strip() or '<CDXML' not in f.cdxml_text:
            out.append('figure.cdxml is missing or empty; cannot verify native SRU metadata')
        else:
            try:
                cdxml_root = ET.fromstring(f.cdxml_text[f.cdxml_text.find('<CDXML'):])
            except ET.ParseError as e:
                out.append('figure.cdxml is not well-formed XML: %s' % e)
    if cdxml_root is not None:
        all_refs = [a['ref'] for pnl in f.resolved.get('panels', []) for a in pnl.get('atoms', [])]
        for n in cdxml_root.iter('n'):
            nid = n.get('id')
            an = n.get('AtomNumber')
            if an is not None and an.isdigit() and int(an) < len(all_refs) and nid:
                node_by_ref[all_refs[int(an)]] = nid
            pts = [float(v) for v in (n.get('p') or '').split()[:2]]
            if nid and len(pts) == 2:
                node_pos[nid] = (pts[0], pts[1])
        for b_el in cdxml_root.iter('b'):
            bid, bn, en = b_el.get('id'), b_el.get('B'), b_el.get('E')
            if bid and bn and en:
                bond_by_pair[frozenset((bn, en))] = bid
                bond_ends[bid] = (bn, en)
        for g in cdxml_root.iter('graphic'):
            gid = g.get('id')
            if gid and g.get('GraphicType') == 'Bracket' and g.get('BracketType') == 'Square':
                bb = [float(v) for v in (g.get('BoundingBox') or '').split()]
                if len(bb) == 4:
                    bracket_box[gid] = (min(bb[0], bb[2]), min(bb[1], bb[3]), max(bb[0], bb[2]), max(bb[1], bb[3]))
        # Check once per figure that no duplicate free generated polymer_subscript caption remains on <page>.
        page_el = cdxml_root.find('.//page')
        if page_el is not None:
            pts_fit = [(f.xy(r), node_pos[nid]) for r, nid in node_by_ref.items() if r in f.atoms and nid in node_pos]
            if len(pts_fit) >= 2:
                xs_r, xs_p = [a[0] for a, _ in pts_fit], [b[0] for _, b in pts_fit]
                ys_r, ys_p = [a[1] for a, _ in pts_fit], [b[1] for _, b in pts_fit]
                def _lin(rs, ps):
                    mr, mp = sum(rs) / len(rs), sum(ps) / len(ps)
                    den = sum((r - mr) ** 2 for r in rs)
                    a = sum((r - mr) * (p - mp) for r, p in zip(rs, ps)) / den if den > 1e-9 else 1.0
                    return a, mp - a * mr
                ax, bx_f = _lin(xs_r, xs_p)
                ay, by_f = _lin(ys_r, ys_p)
                for rt in f.report.get('texts') or []:
                    box = rt.get('box_pt') or rt.get('box')
                    if rt.get('role') != 'polymer_subscript' or not box or len(box) != 4:
                        continue
                    tx = ax * (box[0] + box[2]) / 2.0 + bx_f
                    ty = ay * (box[1] + box[3]) / 2.0 + by_f
                    want_txt = (rt.get('text') or '').strip()
                    for t_el in page_el.findall('t'):
                        if ''.join(t_el.itertext()).strip() != want_txt:
                            continue
                        tb = [float(v) for v in (t_el.get('BoundingBox') or '').split()]
                        if len(tb) == 4:
                            cx, cy = (tb[0] + tb[2]) / 2.0, (tb[1] + tb[3]) / 2.0
                        else:
                            tp = [float(v) for v in (t_el.get('p') or '').split()[:2]]
                            if len(tp) < 2:
                                continue
                            cx, cy = tp[0], tp[1]
                        if math.hypot(cx - tx, cy - ty) < 4.0:
                            out.append('figure.cdxml still contains duplicate generated SRU subscript caption %r (id=%s)' % (want_txt, t_el.get('id')))
                            break

    for p in f.resolved.get('panels', []):
        for bx in p.get('boxes', []):
            poly = bx.get('polymer')
            if not poly:
                continue
            sid = poly['sid']
            lref = '%s:%d' % (sid, poly['left'])
            rref = '%s:%d' % (sid, poly['right'])
            interior_refs = [r for r, a in f.atoms.items() if a.get('species') == sid and r not in (lref, rref)]
            la_refs = [n for n in f.nbrs.get(lref, ()) if n in f.atoms]
            ra_refs = [n for n in f.nbrs.get(rref, ()) if n in f.atoms]
            if not interior_refs or len(la_refs) != 1 or len(ra_refs) != 1:
                out.append('%s: invalid SRU endpoint topology' % sid)
                continue
            laref, raref = la_refs[0], ra_refs[0]
            sub_plain = plain_text(poly['subscript'])
            for when, rl in _models(f, 'reload'):
                if not rl:
                    out.append('%s: no %s polymer SRU frame' % (sid, when))
                    continue
                if any(r not in rl['atoms'] for r in [lref, rref, laref, raref] + interior_refs):
                    out.append('%s: %s is missing polymer atoms' % (sid, when))
                    continue
                lx, ly = rl['atoms'][lref]['x'], rl['atoms'][lref]['y']
                lax, lay = rl['atoms'][laref]['x'], rl['atoms'][laref]['y']
                rx, ry = rl['atoms'][rref]['x'], rl['atoms'][rref]['y']
                rax, ray = rl['atoms'][raref]['x'], rl['atoms'][raref]['y']

                def _crosses_vbar(ax, ay, bx_, by_, vx, top, bot):
                    if not ((ax < vx < bx_) or (bx_ < vx < ax)):
                        return False
                    t = (vx - ax) / (bx_ - ax)
                    yv = ay + t * (by_ - ay)
                    return top <= yv <= bot

                def _valid_frame(b):
                    if b.get('kind') != 'brackets':
                        return False
                    bl, br = min(b['x1'], b['x2']), max(b['x1'], b['x2'])
                    bt, bb = min(b['y1'], b['y2']), max(b['y1'], b['y2'])
                    if not (_crosses_vbar(lx, ly, lax, lay, bl, bt, bb) and _crosses_vbar(rax, ray, rx, ry, br, bt, bb)):
                        return False
                    return all(bl < rl['atoms'][r]['x'] < br and bt < rl['atoms'][r]['y'] < bb for r in interior_refs)

                frames = [b for b in rl['boxes'] if _valid_frame(b)]
                if len(frames) != 1:
                    out.append('%s: %s needs one SRU bracket pair enclosing all repeat atoms and crossing both continuation bonds' % (sid, when))
                    continue
                b = frames[0]
                bl, br = min(b['x1'], b['x2']), max(b['x1'], b['x2'])
                bt, bb = min(b['y1'], b['y2']), max(b['y1'], b['y2'])
                marks = [c for c in rl['captions'] if plain_text(c['text']) == sub_plain and c.get('x') is not None
                         and -0.2 < c['x'] - br < 1.5 and abs(c['y'] - bb) < 1.5]
                if len(marks) != 1:
                    out.append('%s: %s needs one lower-right subscript %r' % (sid, when, poly['subscript']))
                if when == 'reload':
                    # Verify actual bracket ink exists in the exported SVG.
                    pt0 = f.xy(laref)
                    a0 = rl['atoms'][laref]
                    dx, dy = pt0[0] - a0['x'] * f.bond_pt, pt0[1] - a0['y'] * f.bond_pt
                    sl, sr = bl * f.bond_pt + dx, br * f.bond_pt + dx
                    st, sb = bt * f.bond_pt + dy, bb * f.bond_pt + dy
                    nib = min(.25 * f.bond_pt, (sr - sl) / 3)
                    pts = [(sl + nib, st), (sl, st), (sl, sb), (sl + nib, sb),
                           (sr - nib, st), (sr, st), (sr, sb), (sr - nib, sb)]
                    bracket = [co.Shape('bond', 'line', pts[i:i + 2], False, False,
                                        float(f.style['line_width_pt']) / 2, 'SRU bracket') for i in (0, 1, 2, 4, 5, 6)]
                    if any(min((co.dist_pt_box(((s.pts[0][0] + s.pts[1][0]) / 2, (s.pts[0][1] + s.pts[1][1]) / 2), ink.bbox)
                                for ink in f.scene()['bonds']), default=99) > .5 for s in bracket):
                        out.append('%s: SRU bracket ink is missing from SVG' % sid)
            # Verify native CDXML SRU semantics directly on the exported figure.cdxml artifact.
            if cdxml_root is not None:
                req_refs = interior_refs + [lref, laref, rref, raref]
                missing_refs = [r for r in req_refs if r not in node_by_ref]
                if missing_refs:
                    out.append('%s: figure.cdxml is missing mapped atom nodes (%s)' % (sid, ', '.join(missing_refs[:3])))
                    continue
                want_members = {node_by_ref[r] for r in interior_refs}
                matches = [bg for bg in cdxml_root.iter('bracketedgroup')
                           if bg.get('BracketUsage') == 'SRU'
                           and set((bg.get('BracketedObjectIDs') or '').split()) == want_members]
                if len(matches) != 1:
                    out.append('%s: figure.cdxml needs one native SRU bracketedgroup matching its exact repeat atoms' % sid)
                else:
                    bg = matches[0]
                    if bg.get('SRULabel') != sub_plain:
                        out.append('%s: figure.cdxml SRULabel is %r, expected %r' % (sid, bg.get('SRULabel'), sub_plain))
                    atts = bg.findall('bracketattachment')
                    gids = [a.get('GraphicID') for a in atts if a.get('GraphicID') in bracket_box]
                    if len(atts) != 2 or len(set(gids)) != 2:
                        out.append('%s: figure.cdxml SRU group needs two distinct square-bracket bracketattachment graphics' % sid)
                    else:
                        per_att = [a.findall('crossingbond') for a in atts]
                        if any(len(c) != 1 for c in per_att):
                            out.append('%s: figure.cdxml SRU group needs exactly one crossingbond per bracketattachment' % sid)
                        else:
                            cbs = [(c[0].get('BondID'), c[0].get('InnerAtomID')) for c in per_att]
                            want_cbs = {
                                (bond_by_pair.get(frozenset((node_by_ref[lref], node_by_ref[laref]))), node_by_ref[laref]),
                                (bond_by_pair.get(frozenset((node_by_ref[rref], node_by_ref[raref]))), node_by_ref[raref]),
                            }
                            if set(cbs) != want_cbs:
                                out.append('%s: figure.cdxml SRU crossingbond entries do not match the two attachment bonds' % sid)
                            else:
                                # Verify each bracket graphic geometrically crosses its own listed crossing bond.
                                for a_el, (bid, _) in zip(atts, cbs):
                                    gid = a_el.get('GraphicID')
                                    gx0, gy0, gx1, gy1 = bracket_box[gid]
                                    bn, en = bond_ends.get(bid, (None, None))
                                    if bn not in node_pos or en not in node_pos:
                                        out.append('%s: figure.cdxml crossing bond %s is missing endpoint coordinates' % (sid, bid))
                                        continue
                                    (x1, y1), (x2, y2) = node_pos[bn], node_pos[en]
                                    gx = (gx0 + gx1) / 2.0
                                    if not (min(x1, x2) - 2.0 <= gx <= max(x1, x2) + 2.0):
                                        out.append('%s: figure.cdxml bracket graphic %s does not cross its listed bond %s' % (sid, gid, bid))
                                        continue
                                    if abs(x2 - x1) > 1e-6:
                                        t_hit = (gx - x1) / (x2 - x1)
                                        y_hit = y1 + t_hit * (y2 - y1)
                                    else:
                                        y_hit = (y1 + y2) / 2.0
                                    if not (gy0 - 2.0 <= y_hit <= gy1 + 2.0):
                                        out.append('%s: figure.cdxml bracket graphic %s vertical span does not cross bond %s' % (sid, gid, bid))
    return out


# IUPAC geometry detectors are kept together to make independent feature merges local.
def _stereo_relaxed(f):
    """{species: read from its SMILES without sanitizing}: a transition state, or a species with a coordination bond."""
    ts = {a.get('species') for a in f.atoms.values() if a.get('ts')}
    coord = [r for b in f.bonds if b.get('coord') or b.get('style') == 'coord' for r in (b['a'], b['b'])]
    return {sid: sid in ts or any(r.startswith(sid + ':') for r in coord) for sid in f.resolved.get('stereo_sources') or {}}


def _stereo_centers(f):
    out, relaxed = set(), _stereo_relaxed(f)
    for sid, smiles in (f.resolved.get('stereo_sources') or {}).items():
        out.update(stereo.potential_centers(sid, smiles, relaxed=relaxed[sid]))
    return out


def det_charge_open(f):
    out, texts = [], f.texts()
    for c in f.report['charges']:
        ref = c['ref']
        if not c['center'] or ref not in f.atoms:
            continue
        dirs = [angle_of(f.xy(ref), f.xy(n)) for n in f.nbrs[ref] if not f.atoms[n].get('hidden_h')]
        degree = angle_of(f.xy(ref), c['center'])
        if dirs and min(adiff(degree, d) for d in dirs) < RULES['CHARGE_OPEN_DEG']:
            out.append('%s: charge is in a bond direction instead of an open sector' % ref)
        if c['kind'] != 'circle':
            signs = [p for p in f.report['pieces'].get(ref, []) if re.match(r'^\d*[+−–-]$', p['text']) and p['box']]
            for sign in signs:
                shape = box_shape(sign['box'])
                obstacles = f.scene()['bonds'] + f.scene()['marks'] + [s for _, ss in f.scene()['arrows'] for s in ss]
                if any(shape_clear(shape, s, overlap_only=True) < CHARGE_CLEAR_PT for s in obstacles):
                    out.append('%s: charge text touches a bond, mark or arrow' % ref)
                for owner, kind, text, box in texts:
                    if owner != ref and box_gap(sign['box'], box) < CHARGE_CLEAR_PT:
                        out.append('%s: charge text touches %s %r' % (ref, kind, text))
    return out


def _seat_disks(f, point, distance, degree, radius):
    """The two dot disks of a lone pair seated at degree (0, 90, 180 or 270) and distance from point."""
    t = math.radians(degree)
    center = (point[0] + distance * math.cos(t), point[1] - distance * math.sin(t))
    dots = [(center[0] + sign * .19 * f.size * math.sin(t), center[1] + sign * .19 * f.size * math.cos(t)) for sign in (-1, 1)]
    return [disk_shape(dot, radius) for dot in dots]


def _seat_free(disks, own_dots, radius, labels, ink):
    """True when the dot disks keep CHARGE_CLEAR_PT from every label shape and from all bond ink and marks but the
    drawn dots own_dots (ink lying wholly within radius + 0.05 of one of them); labels and ink are (shapes, _boxes of
    them).  Only what lies within CHARGE_CLEAR_PT of a disk's bbox can be closer than that, so only that is measured."""
    near_labels, near_ink = (_near_pairs(_boxes(disks), boxes, CHARGE_CLEAR_PT) for _, boxes in (labels, ink))
    for disk, label_rows, ink_rows in zip(disks, near_labels, near_ink):
        obstacles = [labels[0][i] for i in label_rows] + [
            s for s in (ink[0][i] for i in ink_rows)
            if not (s.pts and any(all(math.dist(p, dot) <= radius + .05 for p in s.pts) for dot in own_dots))]
        if not all(shape_clear(disk, obstacle, overlap_only=True) >= CHARGE_CLEAR_PT for obstacle in obstacles):
            return False
    return True


def det_lone_pair_geometry(f):
    out = []
    labels = [(text, box_shape(box)) for _, kind, text, box in f.texts() if kind == 'label']
    label_shapes = [shape for _, shape in labels]
    bonds, ink = f.scene()['bonds'], f.scene()['bonds'] + f.scene()['marks']
    label_boxes, bond_boxes = _boxes(label_shapes), _boxes(bonds)
    seat_obstacles = ((label_shapes, label_boxes), (ink, _boxes(ink)))
    for pair in f.report['lone_pairs']:
        ref, center = pair['ref'], pair['center']
        if ref not in f.atoms or not center:
            out.append('lone pair has no measured atom/position')
            continue
        degree = angle_of(f.xy(ref), center)
        radius = pair.get('radius') or .09 * f.size
        # a seat above, below, left or right blocks a diagonal pair only when none of the four is free
        if min(adiff(degree, d) for d in (0, 90, 180, 270)) > 1 and any(
                _seat_free(_seat_disks(f, f.xy(ref), math.dist(f.xy(ref), center), d, radius), pair['dots'], radius, *seat_obstacles)
                for d in (0, 90, 180, 270)):
            out.append(Finding('%s: lone pair at %.1f degrees, not above/below/left/right' % (ref, degree),
                               kind='lone pair axis', warning=True, atoms=[ref]))
        if len(pair['dots']) != 2:
            out.append('%s: lone pair does not have two visible dots' % ref)
        else:
            hydrogens = [p['box'] for p in f.report.get('pieces', {}).get(ref, ()) if p['text'] == 'H']
            if hydrogens and f.atoms[ref]['el'] != 'H' and (symbol := f.symbol_box(ref)):
                gap = min(pt_box_gap(dot, symbol) for dot in pair['dots'])
                if any(pt_box_gap(dot, h) <= gap for h in hydrogens for dot in pair['dots']):
                    out.append(Finding('%s: lone pair is as close or closer to H than to %s' % (ref, f.atoms[ref]['el']),
                                       kind='lone pair ownership', atoms=[ref]))
        for dot in pair['dots']:
            shape = disk_shape(dot, radius)
            # a clearance under 0 needs overlapping bboxes
            for text, label in (labels[i] for i in _near(label_boxes, shape.bbox, 0.0)):
                if shape_clear(shape, label, overlap_only=True) < 0:
                    out.append('%s: lone pair touches label %r' % (ref, text))
            for i in _near(bond_boxes, shape.bbox, CHARGE_CLEAR_PT):
                s = bonds[i]
                if not s.owner or s.owner[0] not in ('bond', 'hbond'):
                    continue
                gap = shape_clear(shape, s)
                if gap < CHARGE_CLEAR_PT:
                    a, b = s.owner[1]
                    out.append(Finding('%s: lone pair %.2f pt from bond %s-%s (needs %.2f pt)' %
                                       (ref, gap, a, b, CHARGE_CLEAR_PT), kind='lone pair clearance',
                                       atoms=[ref, a, b], value=gap, threshold=CHARGE_CLEAR_PT))
    for ref in set(f.lone_pairs):
        if sum(p['ref'] == ref for p in f.report['lone_pairs']) != f.lone_pairs.count(ref):
            out.append('%s: measured lone-pair count differs from requested count' % ref)
    arrows = {a['id']: a for a in f.report['curved']}
    for arrow in f.curved:
        if arrow['electrons'] != 2 or arrow['from']['kind'] != 'atom':
            continue
        ref = arrow['from']['refs'][0]
        pairs = [p for p in f.report['lone_pairs'] if p['ref'] == ref and p['center']]
        if not pairs:
            continue
        tail = (arrows.get(arrow['id']) or {}).get('start')
        pair = min(pairs, key=lambda p: math.dist(p['center'], tail)) if tail else pairs[0]
        point = f.xy(ref)
        target = tuple(sum(f.xy(r)[k] for r in arrow['to']['refs']) / len(arrow['to']['refs']) for k in (0, 1))
        want, actual = angle_of(point, target), angle_of(point, pair['center'])
        radius, distance = pair.get('radius') or .09 * f.size, math.dist(point, pair['center'])
        for degree in (0, 90, 180, 270):
            if adiff(degree, want) >= adiff(actual, want) - 1:
                continue
            t = math.radians(degree)
            outside = (point[0] + (distance + .13 * f.bond_pt) * math.cos(t), point[1] - (distance + .13 * f.bond_pt) * math.sin(t))
            if min(f.atoms, key=lambda r: math.dist(outside, f.xy(r))) != ref:
                continue
            if _seat_free(_seat_disks(f, point, distance, degree, radius), [dot for own in pairs for dot in own['dots']],
                          radius, *seat_obstacles):
                out.append(Finding('%s: reacting lone pair does not face the target although the %.0f-degree axial seat is free' % (ref, degree),
                                   kind='lone pair direction', warning=True, atoms=[ref]))
                break
    return out


def _branch_size(f, ref, parent):
    seen, stack = {parent, ref}, [ref]
    while stack:
        for n in f.nbrs[stack.pop()]:
            if n not in seen:
                seen.add(n)
                stack.append(n)
    return len(seen) - 1


def det_ring_substituents(f):
    from spec_data import concave_vertex
    ring = {frozenset(e) for e in _ring_bonds(f)}
    out = []
    for ref, nb in f.nbrs.items():
        rn = [n for n in nb if frozenset((ref, n)) in ring]
        exo = [n for n in nb if n not in rn]
        if len(rn) != 2 or len(exo) not in (1, 2):
            continue
        ds = sorted(angle_of(f.xy(ref), f.xy(n)) for n in rn)
        span = (ds[1] - ds[0]) % 360
        concave = len(exo) == 1 and concave_vertex(ref, rn, f.nbrs, f.xy)
        start, gap = (ds[0], span) if (span >= 180) != concave else (ds[1], 360 - span)
        bisector = (start + gap / 2) % 360
        snapped = round(bisector / 30) * 30 % 360
        if adiff(bisector, snapped) <= 5:
            bisector = snapped
        actual = [angle_of(f.xy(ref), f.xy(n)) for n in exo]
        if len(exo) == 1:
            if adiff(actual[0], bisector) > 6:
                out.append(Finding('%s: single ring substituent does not bisect the exterior angle' % ref, atoms=[ref], arrows=()))
            continue
        queue, seen, size = collections.deque([(rn[0], 2)]), {ref, rn[0]}, None
        while queue:
            node, depth = queue.popleft()
            if node == rn[1]:
                size = depth
                break
            for n in f.nbrs[node]:
                if n not in seen and frozenset((node, n)) in ring:
                    seen.add(n)
                    queue.append((n, depth + 1))
        counts = [_branch_size(f, n, ref) for n in exo]
        if size == 6 and min(counts) == 1 and max(counts) > 1:
            large = counts.index(max(counts))
            if adiff(actual[large], bisector) > 6 or abs(adiff(actual[0], actual[1]) - gap / 4) > 6:
                out.append(Finding('%s: six-ring large substituent must bisect outward, small one the adjacent angle' % ref, atoms=[ref], arrows=()))
        else:
            wanted = gap / 3 if all(len(f.nbrs[n]) >= 3 for n in exo) else 60
            if abs(adiff(*actual) - wanted) > 6 and not (size == 4 and abs(adiff(*actual) - 90) <= 6):
                out.append(Finding('%s: two ring substituents %.1f degrees apart, required %.1f' % (ref, adiff(*actual), wanted), atoms=[ref], arrows=()))
    return out


def det_carbon_labels(f):
    out = []
    for ref, atom in f.atoms.items():
        if atom['el'] != 'C' or atom.get('kind', 'atom') != 'atom':
            continue
        nb = f.nbrs[ref]
        needed = not nb or len(nb) == 2 and all(b['order'] == 2 for b in f.bonds if ref in (b['a'], b['b'])) and abs(adiff(angle_of(f.xy(ref), f.xy(nb[0])), angle_of(f.xy(ref), f.xy(nb[1]))) - 180) < 2
        if len(nb) == 1 and len(f.nbrs[nb[0]]) == 1 and f.atoms[nb[0]]['el'] == 'C':
            needed = True
        if needed and (not atom.get('label') or not f.label_box(ref)):
            out.append('%s: isolated/collinear/one-bond carbon must be labeled' % ref)
    return out


def det_stereo_display(f):
    out, centers = [], _stereo_centers(f)
    specified, fused, bridged = set(), set(), set()
    relaxed = _stereo_relaxed(f)
    for sid, smiles in (f.resolved.get('stereo_sources') or {}).items():
        is_ts = relaxed[sid]
        specified.update(stereo.expected(sid, smiles, relaxed=is_ts)[0][0])
        junctions, bridge = stereo.ring_junctions(sid, smiles, relaxed=is_ts)
        fused.update(junctions)
        bridged.update(bridge)
    ring_edges = _ring_bonds(f)
    ring_atoms = {r for key in ring_edges for r in key}           # _in_ring
    for ref in centers:
        edges = [b for b in f.bonds if ref in (b['a'], b['b'])]
        directed = [b for b in edges if b.get('style') in ('wedge', 'hash') and b['a'] == ref]
        junctions = [edge for edge in fused if ref in edge]
        if ref in specified and junctions and ref not in bridged:
            exo = [b for b in edges if tuple(sorted((b['a'], b['b']))) not in ring_edges]
            if not exo and f.atoms[ref].get('h', 0):
                out.append('%s: make H explicit at the ring fusion and wedge that exocyclic bond' % ref)
            if exo and not any(b in directed for b in exo):
                out.append(Finding('%s: put the ring-fusion stereobond on its exocyclic substituent' % ref,
                                   kind='ring fusion', warning=True, atoms=[ref]))
            for edge in junctions:
                far = next(r for r in edge if r != ref)
                degree = angle_of(f.xy(ref), f.xy(far))
                if min(adiff(degree, a) for a in (90, 270)) <= 2:
                    for b in exo:
                        end = b['b'] if b['a'] == ref else b['a']
                        if len(f.nbrs[end]) == 1 and adiff(angle_of(f.xy(ref), f.xy(end)), degree + 180) > 6:
                            out.append(Finding('%s: the small substituent must be vertical opposite the vertical fusion bond' % ref,
                                               kind='vertical substituent', warning=True, atoms=[ref]))
        if any(b.get('style') in ('bold', 'hashed') for b in edges):
            out.append('%s: bold/unwedged hash is not a stereobond' % ref)
        if len(directed) >= 3:
            out.append(Finding('%s: three or more stereobonds at one center' % ref,
                               kind='stereobond count', warning=True, atoms=[ref]))
        if len(directed) == 2:
            if directed[0]['style'] == directed[1]['style'] and len(edges) == 3:
                out.append(Finding('%s: a three-bond center has two same-type wedges' % ref,
                                   kind='wedge type', warning=True, atoms=[ref]))
            if directed[0]['style'] == directed[1]['style'] and len(edges) == 4:
                out.append('%s: adjacent stereobonds must be one solid and one hashed wedge' % ref)
            degree = adiff(*(angle_of(f.xy(ref), f.xy(b['b'])) for b in directed))
            if len(edges) == 4 and abs(degree - 60) > 10 and abs(degree - 90) > 10:
                out.append(Finding('%s: its wedge/hash pair is not adjacent at 60 degrees (90 acceptable)' % ref,
                                   kind='wedge pair', warning=True, atoms=[ref]))
        if len(edges) == 4 and len(directed) == 1 and ref not in ring_atoms:
            plain = [angle_of(f.xy(ref), f.xy(b['b'] if b['a'] == ref else b['a'])) for b in edges if b not in directed]
            plain.sort()
            gaps = [(plain[(k + 1) % 3] - plain[k]) % 360 for k in range(3)]
            if max(gaps) >= 180 - 1:
                out.append('%s: three acyclic plain bonds lie in a semicircle' % ref)
        for b in directed:
            far = b['b']
            if far in centers and any(n not in centers and tuple(sorted((ref, n))) not in ring_edges for n in f.nbrs[ref]):
                out.append(Finding('%s: move the stereobond away from the adjacent stereocenter' % ref,
                                   kind='neighbor stereo', warning=True, atoms=[ref]))
            if far in centers and f.atoms[ref].get('h', 0) and not any(f.atoms[n]['el'] == 'H' for n in f.nbrs[ref]):
                out.append('%s: H must be explicit when a stereobond joins another stereocenter' % ref)
            if f.atoms[ref].get('h', 0) and len(f.nbrs[ref]) == 3:
                if stereo.wide_end(ref, far, lambda x: f.nbrs[x], lambda x: f.atoms[x]['el'], ring_atoms):
                    out.append('%s: implicit H is ambiguous at the wide-end substituent; make H explicit' % ref)
    for b in f.bonds:
        if b.get('style') == 'wavy' and (b['order'] != 1 or b['a'] in specified or b['b'] in specified):
            out.append('%s-%s: put unknown configuration on a single bond away from specified stereocenters' % (b['a'], b['b']))
        if b.get('style') == 'wavy':
            for ref in (b['a'], b['b']):
                edges = [e for e in f.bonds if ref in (e['a'], e['b'])]
                if any(e['order'] == 2 for e in edges):
                    for edge in edges:
                        far = edge['b'] if edge['a'] == ref else edge['a']
                        if edge is b and far in centers:
                            out.append('%s: an unknown double-bond marker must not join a stereogenic substituent' % ref)
                        if edge['order'] == 1 and far not in centers and edge.get('style') != 'wavy':
                            out.append('%s: both substituents at the unknown double-bond end must be wavy' % ref)
    return out


def det_hbond_dots(f):
    out = []
    for pair in f.hbonds:
        p, q = (f.xy(r) for r in pair)
        rows = _axis_rows(p, q, [s for s in f.scene()['bonds'] if s.owner and s.owner[0] == 'hbond' and set(s.owner[1]) == set(pair)])
        bad = _dash_findings(f, rows, 'dotted')
        visible = max((r[1] for r in rows), default=0) - min((r[0] for r in rows), default=0)
        if visible < 2 * CAP * f.size - LENGTH_TOL_PT:
            bad.append(Finding('visible dotted span %.2f pt is less than twice the label height %.2f pt' % (visible, 2 * CAP * f.size),
                               kind='dotted span', warning=True, value=visible, threshold=2 * CAP * f.size))
        # an H written with the label of the end that takes the bond from a drawn H, toward the bond, reads as H...H (the
        # cosine of one_label_bonds); an end that gives its own written H keeps them toward the bond (N-H...O)
        for ref, other in (pair, pair[::-1]):
            a = f.atoms.get(ref) or {}
            if (f.atoms.get(other) or {}).get('el') != 'H':
                continue
            sym = f.symbol_box(ref) if a.get('label') and a.get('el') not in ('C', 'H') else None
            hs = [x['box'] for x in f.report['pieces'].get(ref) or [] if x['text'] == 'H'] if sym is not None else []
            if not hs:
                continue
            h = min(hs, key=lambda b: box_gap(b, sym))
            ux, uy = (h[0] + h[2] - sym[0] - sym[2]) / 2.0, (h[1] + h[3] - sym[1] - sym[3]) / 2.0
            (x0, y0), (x1, y1) = f.xy(ref), f.xy(other)
            vx, vy = x1 - x0, y1 - y0
            if math.hypot(ux, uy) > 1e-6 and math.hypot(vx, vy) > 1e-6 and (ux * vx + uy * vy) / math.hypot(ux, uy) / math.hypot(vx, vy) > 0.7:
                bad.append('it meets the H written with label %s at %s, which reads as H...H' % (a['label'], ref))
        out += [Finding('hbond %s-%s: %s' % (pair[0], pair[1], msg), atoms=pair, hbonds=(pair,), arrows=(), kind='hbond dots',
                        warning=getattr(msg, 'warning', False), value=getattr(msg, 'value', None),
                        threshold=getattr(msg, 'threshold', None)) for msg in bad]
    return out


# IUPAC chemical-feature detectors share one block to keep geometry changes independent.
def inferred_radicals(f):
    return [Finding('%s: %d unpaired electron(s) come from the bracket H count, charge and bonds, not from radicals' % (ref, a['radical']),
                    atoms=[ref], kind='inferred radical')
            for ref, a in f.atoms.items() if a.get('radical') and a.get('radical_inferred')]


def det_radical_marks(f):
    out = inferred_radicals(f)
    for ref, a in f.atoms.items():
        n = int(a.get('radical') or 0)
        marks = [m for m in f.report['radicals'] if m.get('ref') == ref]
        if sum(m.get('multiplier', 1) for m in marks) != n:
            out.append('%s: %d unpaired electrons requested, %d measured marks' % (ref, n, len(marks)))
        for when, saved in _models(f):
            if saved and int(saved['atoms'].get(ref, {}).get('radical') or 0) != n:
                out.append('%s: %s lost the unpaired-electron count' % (ref, when))
        pieces = [p['box'] for p in f.report['pieces'].get(ref, []) if '•' not in p['text'] and not re.fullmatch(r'\d*[+–−-]', p['text'])]
        box = (min(p[0] for p in pieces), min(p[1] for p in pieces), max(p[2] for p in pieces), max(p[3] for p in pieces)) if pieces else f.label_box(ref)
        for mark in marks:
            pt = mark.get('center_pt')
            if pt and box and box[0] + .5 < pt[0] < box[2] - .5 and box[1] + .5 < pt[1] < box[3] - .5:
                out.append(Finding('%s: unpaired-electron dot is before or inside its label' % ref,
                                   kind='radical position', warning=True, atoms=[ref]))
        # a dot reads as on the nearest letter: it must be nearer its own atom's symbol (or point) than any other atom
        # and than the other pieces of its own label (a written H, a count)
        sym = f.symbol_box(ref)
        for mark in marks:
            pt = mark.get('center_pt')
            if not pt:
                continue
            own = pt_box_gap(pt, sym) if sym else math.dist(pt, f.xy(ref))
            near = [(pt_box_gap(pt, p['box']), 'its %s' % p['text']) for p in f.report['pieces'].get(ref, [])
                    if sym and tuple(p['box']) != tuple(sym) and '•' not in p['text'] and not re.fullmatch(r'\d*[+–−-]', p['text'])]
            for x in f.atoms:
                if x != ref:
                    parts = f.label_parts(x) if f.labeled(x) else []
                    near.append((min(pt_box_gap(pt, b) for b in parts) if parts else math.dist(pt, f.xy(x)), x))
            gap, who = min(near) if near else (math.inf, None)
            if gap < own:
                out.append('%s: unpaired-electron dot is nearer %s (%.1f pt) than its own atom (%.1f pt)' % (ref, who, gap, own))
        if len(marks) == 2 and math.dist(marks[0]['center_pt'], marks[1]['center_pt']) < .5 * f.size:
            out.append('%s: adjacent dots look like a lone pair' % ref)
        if n and a.get('charge'):
            pieces = f.report['pieces'].get(ref, [])
            dots = [p for p in pieces if '•' in p['text']]
            signs = [p for p in pieces if p['text'] in ('+', '–', '−', '-') or re.fullmatch(r'\d+[+–−-]', p['text'])]
            if dots and signs and min(p['box'][0] for p in signs) < max(p['box'][2] for p in dots) - .5:
                out.append(Finding('%s: radical-ion charge must follow the dot' % ref,
                                   kind='radical order', warning=True, atoms=[ref]))
    return out


def det_electron_flow(f):
    from iupac_features import electron_flow_errors
    out = electron_flow_errors(f.curved, atoms=f.atoms, bonds=f.bonds, pair_counts=collections.Counter(f.lone_pairs), advisory=True)
    rows = {c['id']: c for c in f.report['curved']}
    used_pairs = collections.Counter()
    for c in f.curved:
        row = rows.get(c['id'], {})
        if c['electrons'] == 2 and c['from']['kind'] == 'atom' and row.get('start'):
            pairs = [(i, m['center']) for i, m in enumerate(f.report['lone_pairs']) if m['ref'] == c['from']['refs'][0] and m['center']]
            if pairs:
                nearest = min(pairs, key=lambda m: math.dist(row['start'], m[1]))
                used_pairs[nearest[0]] += 1
        if c['id'] not in f.unrouted and c['to']['kind'] == 'gap' and not _receiver(c):   # arrows_ends checks that a pair's head reaches its receiving atom
            a, b = (f.xy(r) for r in c['to']['refs'])
            end = row.get('end')
            if end is None:
                out.append('%s: forming-bond arrow has no head' % c['id'])
            else:
                dx, dy = b[0] - a[0], b[1] - a[1]
                t = ((end[0] - a[0]) * dx + (end[1] - a[1]) * dy) / max(dx * dx + dy * dy, 1e-8)
                if not RULES['GAP_BAND'][0] <= t <= RULES['GAP_BAND'][1] \
                        or co.dist_pt_seg(end[0], end[1], a[0], a[1], b[0], b[1]) > RULES['GAP_BAND_OFF'] * f.bond_pt:
                    out.append('%s: arrow head is outside the forming-bond gap' % c['id'])
    # the two fishhooks of one forming bond point at one point
    heads = collections.defaultdict(list)
    for c in f.curved:
        if c['electrons'] == 1 and c['to']['kind'] == 'gap' and rows.get(c['id'], {}).get('end'):
            heads[tuple(sorted(c['to']['refs']))].append((c['id'], rows[c['id']]['end']))
    for gap, hs in heads.items():
        for k, (ia, pa) in enumerate(hs):
            for ib, pb in hs[k + 1:]:
                if math.dist(pa, pb) > MEET_BONDS * f.bond_pt:
                    out.append('%s, %s: the heads of the two fishhooks forming %s end %.1f pt apart, not at one point'
                               % (ia, ib, '-'.join(gap), math.dist(pa, pb)))
    if any(n > 1 for n in used_pairs.values()):
        out.append('more than one full-headed arrow starts at the same drawn lone pair')
    return out


ARROW_CLEAR_BOND = RULES['ARROW_CLEAR_BOND'] # arrows_clear: bond lengths; an arrow this close to ink that is not its own start or end reads as
                               # touching it (0.5 pt at the ACS bond length 14.4 pt)


def _step_bonds(f, pid):
    """Atoms (by map) drawn once in a panel, its bonds {frozenset(maps): order} without coordination bonds,
    the pairs aromatic in its SMILES, and whether it is a transition state."""
    panel = next(p for p in f.resolved['panels'] if p['id'] == pid)
    mp = lambda ref: ref.rsplit(':', 1)[1]
    count = collections.Counter(mp(a['ref']) for a in panel['atoms'])
    atoms = {m for m, n in count.items() if n == 1}
    bonds, coord = {}, set()
    for b in panel['bonds']:
        pair = frozenset((mp(b['a']), mp(b['b'])))
        if pair <= atoms:
            if b.get('coord') or b.get('style') == 'coord':
                coord.add(pair)
            else:
                bonds[pair] = b.get('order', 1)
    ts = any(a.get('ts') for a in panel['atoms']) or any(b.get('style') == 'partial' for b in panel['bonds'])
    state = {mp(a['ref']): (a.get('charge') or 0, a.get('h'), a.get('el'), a.get('kind', 'atom'))
             for a in panel['atoms'] if mp(a['ref']) in atoms}
    panel = dict(panel, repeated=count.keys() - atoms, state=state)
    aromatic = set()
    for sid, smiles in (f.resolved.get('stereo_sources') or {}).items():
        if sid.split('.', 1)[0] == pid:
            aromatic |= stereo.aromatic_pairs(smiles)
    return panel, atoms, bonds, coord, aromatic, ts


def _step_info(f):
    """Share the mapped states of linked panels between validation and input questions."""
    if not hasattr(f, '_step_info'):
        ids = {r[k] for r in f.resolved.get('reaction_arrows') or () for k in ('from', 'to') if r.get(k)}
        f._step_info = {pid: _step_bonds(f, pid) for pid in ids}
    return f._step_info


def _summary_question(left, right):
    """A summary may intentionally omit arrows. Ask about a new bond between retained heavy atoms, and about a step
    that only breaks bonds or changes their order while every heavy atom stays (a homolysis or fragmentation, which
    a source usually draws with arrows)."""
    panel, _, bonds, coord, _, _ = left
    other, _, final, _, _, _ = right
    a, b = panel['state'], other['state']
    if panel.get('curved'):
        return
    common = {m for m in a.keys() & b.keys() if a[m][2:] == b[m][2:] and a[m][2] != 'H' and a[m][3] == 'atom'}
    formed = sorted('-'.join(sorted(pair)) for pair in final.keys() - bonds.keys() - coord if pair <= common)
    if not formed:
        kept = [{m for m, v in s.items() if v[2] != 'H' and v[3] == 'atom'} for s in (a, b)]
        broken = sorted('-'.join(sorted(pair)) for pair in bonds.keys() - final.keys() if pair <= common)
        changed = sorted('-'.join(sorted(pair)) for pair in bonds.keys() & final.keys()
                         if pair <= common and bonds[pair] != final[pair])
        if kept[0] != kept[1] or not (broken or changed):
            return
        what = ' and '.join(x for x in ('breaking ' + ', '.join(broken) if broken else '',
                                        'changing ' + ', '.join(changed) if changed else '') if x)
        return 'Does the source omit the arrows %s? If not, remove "summary" and add the arrows.' % what
    def heavy(state):
        return {m: v[2:] for m, v in state.items() if v[2] != 'H'}
    charges = [sum(v[0] for v in state.values()) for state in (a, b)]
    # An intentionally condensed step alone does not merit a warning.
    if charges[0] == charges[1] and not heavy(a).keys() - heavy(b).keys():
        return
    change = (' Displayed charge changes from %d to %d. Is a proton or electron missing?' % tuple(charges)
              if charges[0] != charges[1] and heavy(a) == heavy(b) else '')
    return ('Does the source omit the arrows forming %s? If not, remove "summary" and add the arrows.%s'
            % (', '.join(formed), change))


def _missing_product(panel, lost):
    """Name a proposed bond whose two endpoints both disappear in the next panel."""
    for arrow in panel.get('curved', ()):
        dest, src = arrow['to'], arrow['from']
        if dest['kind'] == 'gap':
            refs = dest['refs']
        elif src['kind'] == dest['kind'] == 'atom':
            refs = [src['refs'][0], dest['refs'][0]]
        else:
            continue
        pair = {ref.rsplit(':', 1)[1] for ref in refs}
        if len(pair) == 2 and pair <= lost:
            return 'Arrow %s points to %s. Is the product containing both atoms intentionally omitted?' % (
                arrow['id'], '-'.join(panel['state'][m][2] + ':' + m for m in sorted(pair)))


_LOST = re.compile(r'(?:^|[\s,;(])[−-]\s*((?:[A-Z][a-z]?\d*)+)(?!\w)')


def _lost_label_question(step, panel):
    """A reaction-arrow label "−X" says X leaves in this step, so X drawn as a species of the next panel contradicts
    it: the label belongs on the arrow after which X is no longer drawn."""
    text = ' '.join(t for t in (step.get('above'), step.get('below')) if t)
    text = re.sub(r'_\{(\d+)\}', r'\1', text).translate(str.maketrans('₀₁₂₃₄₅₆₇₈₉', '0123456789'))
    formulas = collections.defaultdict(collections.Counter)
    for atom in panel['atoms']:
        count = formulas[atom['species']]
        if atom.get('kind', 'atom') != 'atom':
            count['?'] += 1                                 # an abbreviation or a dummy atom: no formula
        count[atom['el']] += 1
        count['H'] += atom.get('h') or 0
    for m in _LOST.finditer(text):
        lost = collections.Counter()
        for el, n in re.findall(r'([A-Z][a-z]?)(\d*)', m.group(1)):
            lost[el] += int(n or 1)
        drawn = sorted(sid for sid, count in formulas.items() if +count == lost)
        if drawn:
            x = m.group(1)
            return ('the label "−%s" says %s leaves, but panel %s still draws it (%s). Move "−%s" to the arrow after '
                    'which %s is no longer drawn, or do not draw it in panel %s.'
                    % (x, x, panel['id'], ', '.join(drawn), x, x, panel['id']))


def step_questions(f):
    """Ask about changes in the displayed inventory. A species may enter or leave intentionally."""
    steps = [r for r in f.resolved.get('reaction_arrows', []) if r['kind'] not in ('retro', 'stoich')]
    info = _step_info(f)
    detailed = {r[k] for r in steps if not r.get('summary') for k in ('from', 'to')}
    views = collections.defaultdict(dict)
    for sid, smiles in f.resolved.get('stereo_sources', {}).items():
        pid = sid.split('.')[0]
        if pid not in detailed or info[pid][-1]:
            continue
        for (a, b), neighbors, parity in stereo.alkene_views(smiles):
            if parity is None:
                yield ('INPUT WARNING: %s:%s=%s: Is E/Z specified in the source? '
                       'If so, encode it with directional bonds in the SMILES.' % (sid, a, b))
            else:
                views[pid][a, b, neighbors] = parity
    for step in steps:
        start, end = step['from'], step['to']
        prompt = 'INPUT WARNING: panel %s -> %s: ' % (start, end)
        lost = _lost_label_question(step, info[end][0])
        if lost:
            yield prompt + lost
        if info[start][-1] or info[end][-1]:
            continue
        if info[start][0]['repeated'] or info[end][0]['repeated']:
            continue
        if step.get('summary'):
            question = _summary_question(info[start], info[end])
            if question:
                yield prompt + question
            continue
        left, right = (info[p][0]['state'] for p in (start, end))
        if not left or not right or left.keys().isdisjoint(right):
            continue
        def inventory(state):
            return {m: el for m, (_, _, el, kind) in state.items() if kind == 'atom' and el != 'H'}
        a, b = inventory(left), inventory(right)
        changed = sorted(m for m in a.keys() | b.keys() if a.get(m) != b.get(m))
        for key in sorted(views[start].keys() & views[end].keys()):
            if views[start][key] != views[end][key]:
                yield prompt + 'Is the change in geometry at %s=%s intentional?' % key[:2]
        if changed:
            refs = ', '.join((a.get(m) or b[m]) + ':' + m for m in changed[:4])
            question = _missing_product(info[start][0], left.keys() - right.keys())
            yield prompt + 'heavy atoms differ (%s%s). %s' % (
                refs, ', …' if len(changed) > 4 else '', question or 'Are species entering or leaving this step?')
        elif all(x[3] == 'atom' for s in (left, right) for x in s.values()):
            def totals(state):
                return (sum(x[0] for x in state.values()), sum((x[1] or 0) + (x[2] == 'H') for x in state.values()))
            before, after = totals(left), totals(right)
            diffs = ['%s %d to %d' % (name, x, y) for name, x, y in zip(('charge', 'H count'), before, after) if x != y]
            if diffs:
                yield prompt + ', '.join(diffs) + '. Is a proton, electron or reagent missing?'


def det_arrows_steps(f):
    """A bond that forms, breaks or changes order between two panels joined by a reaction arrow needs a curved
    arrow in the first panel: a breaking bond is the source of an arrow that ends at one of its atoms (or at a
    bond or forming-bond gap that includes one), and a forming bond is the two-atom destination of an arrow
    (or joins the atoms of a lone-pair-to-atom arrow).  "summary": true on the reaction arrow skips the step."""
    steps = [r for r in f.resolved.get('reaction_arrows') or [] if r.get('from') and r.get('to')]
    if not steps:
        return []
    mp = lambda ref: ref.rsplit(':', 1)[1]
    info = _step_info(f)
    nxt = collections.defaultdict(list)
    for r in steps:
        nxt[r['from']].append(r)
    out = []
    for r in steps:
        if r.get('summary') or r['kind'] in ('stoich', 'retro') or info[r['from']][5]:
            continue
        ends = [r['to']] if not info[r['to']][5] else [n['to'] for n in nxt[r['to']] if not n.get('summary')]
        panel, atoms, bonds, coord, aromatic, _ = info[r['from']]
        for end in ends:
            other, atoms2, bonds2, coord2, aromatic2, ts2 = info[end]
            if ts2:
                continue
            dup = sorted(panel['repeated'] | other['repeated'], key=lambda x: int(x) if x.isdigit() else 0)
            if dup:
                out.append('panel %s -> %s: atom map%s %s %s used by more than one species, so the bonds that change in this step '
                           'cannot be matched; give every atom of a panel its own map' % (
                               r['from'], end, 's' if len(dup) > 1 else '', ', '.join(dup), 'are' if len(dup) > 1 else 'is'))
                continue
            arrows = list(panel.get('curved', [])) + (list(info[r['to']][0].get('curved', [])) if end != r['to'] else [])
            uncovered = set()
            for pair in sorted(set(bonds) | set(bonds2), key=lambda q: sorted(int(x) if x.isdigit() else 0 for x in q)):
                if not pair <= atoms & atoms2 or pair in coord or pair in coord2:
                    continue
                o1, o2 = bonds.get(pair, 0), bonds2.get(pair, 0)
                if o1 == o2 or (o1 and o2 and (pair in aromatic and pair in aromatic2 or 1.5 in (o1, o2))):
                    continue
                ok = False
                for c in arrows:
                    fm, tm = {mp(x) for x in c['from']['refs']}, {mp(x) for x in c['to']['refs']}
                    if o2 < o1 and c['from']['kind'] == 'bond' and fm == pair and (
                            (c['to']['kind'] == 'atom' and tm <= pair) or (c['to']['kind'] in ('gap', 'bond') and tm & pair)):
                        ok = True
                    if o2 > o1 and ((c['to']['kind'] in ('gap', 'bond') and tm == pair)
                                    or (c['from']['kind'] == 'atom' and c['to']['kind'] == 'atom' and fm | tm == pair)):
                        ok = True
                if not ok:
                    uncovered |= pair
                    a, b = sorted(pair, key=lambda x: int(x) if x.isdigit() else 0)
                    what = 'forms' if not o1 else 'breaks' if not o2 else 'changes from order %g to %g' % (o1, o2)
                    out.append('panel %s -> %s: bond %s-%s %s, but no curved arrow in panel %s %s it' % (
                        r['from'], end, a, b, what, r['from'], 'draws' if o2 > o1 else 'starts at'))
            out += _step_charges(r['from'], end, arrows, panel['state'], info[end][0]['state'], bonds, bonds2, coord | coord2, uncovered)
    return out


def _step_charges(pid, end, arrows, state, state2, bonds, bonds2, coord, uncovered):
    """Formal charges the two-electron arrows of a step give its atoms, against the next panel: a pair leaving a lone
    pair or a bond raises the charge of its atom(s), a pair arriving as a lone pair or a bond lowers it.  An arrow to
    one atom forms a bond where the next panel has one; otherwise it is a new lone pair."""
    from iupac_features import METALS
    if not arrows or any(c.get('electrons', 2) != 2 for c in arrows):
        return []
    mp = lambda ref: ref.rsplit(':', 1)[1]
    grows = lambda x, y: bonds2.get(frozenset((x, y)), 0) > bonds.get(frozenset((x, y)), 0)
    dq, touched = collections.Counter(), set()
    for c in arrows:
        fm, tm = [mp(x) for x in c['from']['refs']], [mp(x) for x in c['to']['refs']]
        touched.update(fm + tm)
        for x in fm:                                   # the pair leaves: lone pair (-2 e) or bond (-1 bond each end)
            dq[x] += 2 if c['from']['kind'] == 'atom' else 1
        if c['to']['kind'] in ('gap', 'bond'):
            for x in tm:
                dq[x] -= 1
        else:
            b = tm[0]
            partner = next((x for x in fm if x != b and grows(x, b)), None)
            if partner is not None:
                dq[b] -= 1
                dq[partner] -= 1
            else:
                dq[b] -= 2
    out = []
    for x in sorted(touched, key=lambda v: int(v) if v.isdigit() else 0):
        if x not in state or x not in state2:
            continue
        (q1, h1, el, kind), (q2, h2, _, kind2) = state[x], state2[x]
        if kind != 'atom' or kind2 != 'atom' or el in METALS or h1 != h2 or x in uncovered or any(x in pair for pair in coord):
            continue
        if q1 + dq[x] != q2:
            out.append('panel %s -> %s: the curved arrows leave atom %s with charge %+d, but panel %s draws %+d; check '
                       'the direction of the arrows at this atom (for a proton transfer, draw the base\'s lone pair to the H '
                       'and the H-X bond to X)' % (pid, end, x, q1 + dq[x], end, q2))
    return out


def det_arrows_clear(f):
    """A curved arrow keeps more than ARROW_CLEAR_BOND bond lengths of white from ink it does not start from or point at (saved SVG, as
    the overlap checks measure).  The plain bonds, lone pair, charge and letters of its own source and target atoms are not
    counted: a tail sits on its lone pair and a head ends 0.15 bond from a bare vertex, where that atom's bonds meet.  A
    hashed wedge is counted even when it is the arrow's own: it is as wide as its marks, and an arrow along them is
    hard to read."""
    limit = ARROW_CLEAR_BOND * f.bond_pt
    sc = f.scene()
    style = {frozenset((b['a'], b['b'])): b.get('style') for b in f.bonds}
    texts = [(owner, '%s %r' % (kind, text), box_shape(box), kind) for owner, kind, text, box in f.texts()]
    ink = sc['bonds'] + sc['marks']
    pieces = [(other, s) for other, others in sc['arrows'] for s in others]
    ink_boxes, text_boxes, piece_boxes = _boxes(ink), _boxes([tb for _, _, tb, _ in texts]), _boxes([s for _, s in pieces])
    out = []
    for aid, shapes in sc['arrows']:
        arrow = next((c for c in f.curved if c['id'] == aid), None)
        if arrow is None:
            continue
        own = set(arrow['from']['refs'] + arrow['to']['refs'])
        near = (99.0, '', '', '', ())  # gap, description, kind, arrow, atoms
        box = _union_bbox(shapes)
        def look(s, what, kind, other='', atoms=()):
            if _far(box, s.bbox, limit):
                return near                             # no shape within the limit: (99.0, what) is not below near
            gap = min((shape_clear(a, s) for a in shapes if co.bbox_gap(a.bbox, s.bbox) <= limit
                       and not _crossing_piece(f, aid, shapes, a, s)), default=99.0)
            return min(near, (gap, what, kind, other, atoms))
        # look() keeps near for every ink, text and arrow _far from the arrow: only those near its bbox are looked at
        for s in (ink[i] for i in (_near(ink_boxes, box, limit) if box else ())):
            kind, key = s.owner or (None, None)
            hashed = kind == 'bond' and style.get(frozenset(key)) == 'hash'
            if hashed or not (own.intersection(key) if kind in ('bond', 'hbond') else key in own):
                near = look(s, ('hashed ' if hashed else '') + _ink_name(s), kind or 'ink', atoms=_ink_atoms(s))
        for owner, what, tb, kind in (texts[i] for i in (_near(text_boxes, box, limit) if box else ())):
            if owner not in own:
                near = look(tb, what, kind)
        for other, s in (pieces[i] for i in (_near(piece_boxes, box, limit) if box else ())):
            if other != aid:
                near = look(s, 'arrow %s' % other, 'arrow', other)
        if near[0] <= limit:
            out.append(Finding('arrow %s: %.2f pt from %s, which reads as touching it' % (aid, near[0], near[1]),
                               atoms=near[4], hbonds=(near[4],) if near[2] == 'hbond' else (),
                               arrows=[aid] + ([near[3]] if near[3] else []), value=near[0], threshold=limit, kind=near[2]))
    return out


def det_isotopes(f):
    out = []
    for ref, a in f.atoms.items():
        isotope = int(a.get('isotope') or 0)
        for when, saved in _models(f):
            if saved and int(saved['atoms'].get(ref, {}).get('isotope') or 0) != isotope:
                out.append('%s: %s isotope differs from mass %d' % (ref, when, isotope))
        if isotope:
            pieces = f.report['pieces'].get(ref, [])
            mass = [p for p in pieces if p['text'] == str(isotope)]
            symbol = [p for p in pieces if p['text'] == a['el']]
            if not mass or not symbol or mass[0]['box'][0] >= symbol[0]['box'][0] or mass[0]['box'][1] >= symbol[0]['box'][1]:
                out.append('%s: isotope mass must be a visible superscript left of its symbol' % ref)
    return out


def det_hydrogen_display(f):
    out = []
    touched = {r for c in f.curved for end in ('from', 'to') for r in c[end]['refs']} | {r for pair in f.hbonds for r in pair}
    for ref, a in f.atoms.items():
        if a['el'] != 'H':
            continue
        hidden = bool(a.get('hidden_h'))
        for when, saved in _models(f):
            if saved and bool(saved['atoms'].get(ref, {}).get('hidden_h')) != hidden:
                out.append('%s: %s hydrogen display differs' % (ref, when))
        if hidden and (ref in touched or f.label_box(ref)):
            out.append('%s: a reacting H was hidden or a folded H still has a label' % ref)
        if not hidden and not f.label_box(ref):
            out.append('%s: the required explicit H is not visible' % ref)
    return out


def det_coordination(f):
    from iupac_features import roman
    out = []
    for panel in f.resolved['panels']:
        for _, saved in _models(f):
            if not saved:
                continue
            for pair in panel.get('pseudobonds', []):
                if tuple(sorted(pair)) not in {tuple(sorted(h)) for h in saved['hbonds']}:
                    out.append('pseudobond %s must be a distinct dotted line' % '-'.join(pair))
            for eta in panel.get('eta', []):
                if eta.get('path') and not any(c['center'] == eta['center'] and c['kind'] in ('curve', 'cut') and c['points'] >= 2 and c['head'] == c['tail'] == 'none' for c in saved['delocalized']):
                    out.append('%s: open haptic ligand lost its headless delocalization curve' % eta['center'])
                if eta.get('delocalized'):
                    edges = [b for pair, b in saved['bonds'].items() if all(ref in eta['atoms'] for ref in pair)]
                    if not edges or any(b['order'] != 1.5 for b in edges):
                        out.append('%s: a delocalized haptic ligand must use a curve, not alternating double bonds' % eta['center'])
    for b in f.bonds:
        if b.get('style') != 'coord' and not b.get('coord'):
            continue
        key = tuple(sorted((b['a'], b['b'])))
        for when, saved in _models(f):
            got = saved['bonds'].get(key) if saved else None
            style = 'plain' if b.get('style') == 'coord' else b.get('style', 'plain')
            if got is None or got['style'] != style or got['order'] != 1 or style not in ('plain', 'wedge', 'hash'):
                out.append('%s: %s coordination bond must keep its plain line or specified stereobond' % ('-'.join(key), when))
        for ref in key:
            a = f.atoms[ref]
            if a.get('preserve_h') and (a.get('display_h', a.get('h')) or 0):
                pieces = f.report['pieces'].get(ref, [])
                if not any(p['text'] == 'H' for p in pieces):
                    out.append('%s: hydrogens of the coordinated atom are not shown' % ref)
    for ref, a in f.atoms.items():
        if a.get('center'):
            for _, saved in _models(f):
                if saved and sorted(saved['atoms'].get(ref, {}).get('center') or []) != sorted(a['center']):
                    out.append('%s: multicenter attachment lost its ligand atoms' % ref)
        if a.get('oxidation') is not None and not any(t['role'] == 'oxidation' and t['text'] == roman(a['oxidation']) for t in f.report['texts']):
            out.append('%s: oxidation state is not drawn as a roman numeral' % ref)
    return out


def det_metal_geometry(f):
    from iupac_features import GEOMETRIES
    out = []
    for panel in f.resolved['panels']:
        for g in panel.get('metal_geometry', []):
            p = f.xy(g['center'])
            directions = [angle_of(p, f.xy(ref)) for ref in g['ligands']]
            expected = [d for d, _ in GEOMETRIES[g['kind']]]
            if g['kind'] in ('square_planar', 'square_pyramidal4', 'see_saw'):
                ordered = sorted(zip(directions, g['ligands']))
                for i, (degree, ref) in enumerate(ordered):
                    other, far = ordered[(i + 1) % len(ordered)]
                    styles = [next((b.get('style', 'plain') for b in f.bonds if set((b['a'], b['b'])) == set((g['center'], end))), 'plain') for end in (ref, far)]
                    if (other - degree) % 360 >= 180 and styles[0] != styles[1]:
                        out.append('%s: forbidden adjacent metal bonds span 180 degrees with different bond types' % g['center'])
            # Each ligand bond keeps the template's stroke, a wedge or hash with its narrow end at the center.
            for ref, (_, want) in zip(g['ligands'], GEOMETRIES[g['kind']]):
                bond = next((b for b in f.bonds if {b['a'], b['b']} == {g['center'], ref}), {})
                style = bond.get('style') if bond.get('style') in ('wedge', 'hash') else 'plain'
                if style != want or (style != 'plain' and bond['a'] != g['center']):
                    out.append(Finding('%s: the bond to %s is drawn %s%s, but %s uses %s there'
                                       % (g['center'], ref, style, '' if bond.get('a', g['center']) == g['center']
                                          else ' from the ligand', g['kind'], want),
                                       kind='metal strokes', atoms=[g['center'], ref], arrows=()))
            # Translation, rotation and scale do not change the template's angular separations. Beyond the
            # 10-degree tolerance the drawing shows another geometry; a linear center allows none.
            gap = max((abs(adiff(directions[i], directions[j]) - adiff(expected[i], expected[j]))
                       for i in range(len(directions)) for j in range(i)), default=0.)
            if gap > 2:
                out.append(Finding('%s: angles do not match %s (%.1f degrees off)' % (g['center'], g['kind'], gap),
                                   kind='metal angles', atoms=[g['center']], arrows=(), value=round(gap, 1), unit='degrees',
                                   threshold=2 if g['kind'] == 'linear' else 10,
                                   warning=g['kind'] != 'linear' and gap <= 10))
    return list(dict.fromkeys(out))


def _side_chain_piece(f, ref):
    """{atom: bonds from the residue atom ref} of what is drawn beyond a residue name, up to 7 bonds: not through a
    metal, a coordination bond, a hydrogen or another residue or cut end."""
    from iupac_features import METALS
    coord = {frozenset((b['a'], b['b'])) for b in f.bonds if b.get('coord') or b.get('style') in ('coord', 'dative')}
    depth, todo = {ref: 0}, [ref]
    while todo:
        r = todo.pop(0)
        if depth[r] >= 7:
            continue
        for n in f.nbrs.get(r, ()):
            a = f.atoms[n]
            if n in depth or frozenset((r, n)) in coord or a['el'] in METALS or a['el'] == 'H' or a.get('kind') in ('residue', 'cut'):
                continue
            depth[n] = depth[r] + 1
            todo.append(n)
    del depth[ref]
    return depth


def _small_rings(f, atoms):
    """The 5- and 6-membered rings among atoms (frozensets of refs)."""
    rings = set()
    for a in atoms:
        for b in f.nbrs.get(a, ()):
            if b not in atoms or b < a:
                continue
            paths = [[b]]                               # shortest ways back from b to a without the bond a-b
            for _ in range(5):
                nxt = []
                for path in paths:
                    for n in f.nbrs.get(path[-1], ()):
                        if n == a and len(path) >= 4:
                            rings.add(frozenset(path + [a]))
                        elif n in atoms and n not in path and n != a:
                            nxt.append(path + [n])
                paths = nxt
    return {r for r in rings if len(r) in (5, 6)}


def _side_chain_ok(f, code, piece):
    """True when the drawn piece beyond a residue name carries that residue's own side-chain group (None: not checked)."""
    el = lambda r: f.atoms[r]['el']
    within = lambda k: {r for r, d in piece.items() if d <= k}
    def acid(k, partner):                        # a C bonded to an O and to `partner` (O: carboxyl, N: amide)
        return any(el(r) == 'C' and any(el(n) == 'O' for n in f.nbrs[r])
                   and sum(1 for n in f.nbrs[r] if el(n) in ('O', partner)) >= 2 for r in within(k))
    rings = _small_rings(f, within(7)) if code in ('His', 'Trp', 'Phe', 'Tyr') else set()
    if code == 'His':          # imidazole: its two N apart (not a pyrazole), joined to the chain at C4 (beside one N only)
        for r in rings:
            if len(r) == 5 and sum(el(x) == 'N' for x in r) == 2 and min(piece[x] for x in r) <= 3 \
                    and not any(el(x) == 'N' and el(n) == 'N' for x in r for n in f.nbrs[x] if n in r):
                first = [x for x in r if piece[x] == min(piece[y] for y in r)]
                if all(el(x) == 'C' and sum(1 for n in f.nbrs[x] if n in r and el(n) == 'N') == 1 for x in first):
                    return True
        return False
    if code == 'Trp':
        return any(len(r) == 5 and sum(el(x) == 'N' for x in r) == 1 and any(len(r & q) == 2 and len(q) == 6 for q in rings)
                   for r in rings)
    if code in ('Phe', 'Tyr'):
        six = [r for r in rings if len(r) == 6 and all(el(x) == 'C' for x in r) and min(piece[x] for x in r) <= 3]
        return any(any(el(n) == 'O' and n not in r for x in r for n in f.nbrs[x]) for r in six) if code == 'Tyr' else bool(six)
    if code in ('Ser', 'Thr', 'Cys', 'Sec'):
        return any(el(r) == {'Cys': 'S', 'Sec': 'Se'}.get(code, 'O') for r in within(2))
    if code == 'Met':
        return any(el(r) == 'S' for r in within(3))
    if code == 'Lys':
        return any(el(r) == 'N' for r in within(5))
    if code == 'Arg':
        return any(el(r) == 'C' and sum(1 for n in f.nbrs[r] if el(n) == 'N') >= 3 for r in within(5))
    if code in ('Asp', 'Glu'):
        return acid(2 if code == 'Asp' else 3, 'O')
    if code in ('Asn', 'Gln'):
        return acid(2 if code == 'Asn' else 3, 'N')
    return None


SIDE_CHAIN_NAMES = {'His': 'CH2 on C4 of an imidazole ring', 'Trp': 'CH2 and an indole', 'Phe': 'CH2 and a phenyl ring',
                    'Tyr': 'CH2 and a 4-hydroxyphenyl ring', 'Ser': 'CH2OH', 'Thr': 'CH(OH)CH3', 'Cys': 'CH2SH',
                    'Sec': 'CH2SeH', 'Met': 'CH2CH2SCH3', 'Lys': '(CH2)4NH2', 'Arg': '(CH2)3 and a guanidine',
                    'Asp': 'CH2COO', 'Glu': 'CH2CH2COO', 'Asn': 'CH2CONH2', 'Gln': 'CH2CH2CONH2'}


def det_residue_codes(f):
    styles = set()
    out, seen = [], set()
    for ref, a in f.atoms.items():
        if a.get('kind') != 'residue':
            continue
        label = a.get('label') or ''
        for match in re.finditer(r'(?<![A-Za-z])([A-Z][a-z]{2}|[A-Z])[- ]?\d+', label):
            styles.add('three-letter' if len(match.group(1)) == 3 else 'one-letter')
        # what is drawn beyond a residue name is that residue's own side chain (a main-chain piece is not checked)
        m = RESIDUE_NAME.search(label)
        if not m or m.group(1) not in SIDE_CHAIN_NAMES:
            continue
        if any(f.atoms[n]['el'] == 'N' or (f.atoms[n]['el'] == 'C' and any(
                f.atoms[o]['el'] == 'O' and n in (b['a'], b['b']) and o in (b['a'], b['b']) and float(b['order']) == 2
                for b in f.bonds for o in f.nbrs.get(n, ()))) for n in f.nbrs.get(ref, ())):
            continue
        if (label, ref.split('.', 1)[-1]) in seen:     # once for the same residue in every panel
            continue
        seen.add((label, ref.split('.', 1)[-1]))
        piece = _side_chain_piece(f, ref)
        if len(piece) >= 2 and _side_chain_ok(f, m.group(1), piece) is False:
            out.append(Finding('residue %s at %s: the atoms drawn beyond it are not %s\'s side chain (%s)' % (
                label, ref, m.group(1), SIDE_CHAIN_NAMES[m.group(1)]), atoms=[ref], kind='side chain'))
    if len(styles) > 1:
        out.insert(0, 'mixed one-letter and three-letter residue codes in one figure')
    return out


RESIDUE_NAME = re.compile(r'(?<![A-Za-z])([A-Z][a-z]{2})[- ]?(\d+)(?![\d])')


def _residue_marks(f):
    """{panel: [(name, code, number, species, backbone)]}: the residue names a panel shows, as residue labels (backbone
    when the dummy root is bonded to an N or a carbonyl C, i.e. the piece is main chain) and as texts put near an atom
    naming a three-letter residue (the species of that atom; backbone when that species is cut).  A text placed by xy
    is a note, not a label."""
    out = collections.defaultdict(list)
    def carbonyl(r):
        return f.atoms[r]['el'] == 'C' and any(
            r in (b['a'], b['b']) and f.atoms[b['b'] if b['a'] == r else b['a']]['el'] == 'O' and float(b['order']) == 2
            for b in f.bonds)
    for ref, a in f.atoms.items():
        if a.get('kind') != 'residue' or not a.get('label'):
            continue
        m = RESIDUE_NAME.search(a['label']) or re.search(r'(?<![A-Za-z])([A-Z])[- ]?(\d+)(?![\d])', a['label'])
        backbone = any(f.atoms[n]['el'] == 'N' or carbonyl(n) for n in f.nbrs.get(ref, ()))
        out[ref.split('.', 1)[0]].append((a['label'], m.group(1) if m else None, int(m.group(2)) if m else None,
                                          ref.rsplit(':', 1)[0], backbone))
    for p in f.resolved['panels']:
        for t in p.get('texts', []):
            if not t.get('near'):
                continue
            species = t['near'].rsplit(':', 1)[0]
            cut = any(r.rsplit(':', 1)[0] == species and a.get('kind') == 'cut' for r, a in f.atoms.items())
            for m in RESIDUE_NAME.finditer(t.get('text') or ''):
                out[p['id']].append((m.group(0), m.group(1), int(m.group(2)), species, cut))
    return out


def det_residue_once(f):
    out = []
    for pid, marks in sorted(_residue_marks(f).items()):
        count = collections.Counter(name for name, *_ in marks)
        for name, n in sorted(count.items()):
            if n > 1:
                where = sorted({s or 'text' for nm, _, _, s, _ in marks if nm == name})
                out.append('panel %s: residue %s is shown %d times (%s); show it once' % (pid, name, n, ', '.join(where)))
        pieces = [(c, k, s, nm) for nm, c, k, s, bb in marks if bb and k is not None]
        for (c1, k1, s1, n1), (c2, k2, s2, n2) in itertools.combinations(sorted(set(pieces), key=lambda x: x[1]), 2):
            if abs(k1 - k2) == 1 and s1 != s2 and (len(c1) == 3) == (len(c2) == 3):
                out.append('panel %s: consecutive residues %s and %s are drawn with their backbone as separate pieces '
                           '(%s, %s); join them into one species' % (pid, n1, n2, s1, s2))
    return out


def det_reaction_kinds(f):
    from iupac_features import REACTION_KINDS
    out = []
    for r in f.resolved['reaction_arrows']:
        if r.get('kind', 'single') not in REACTION_KINDS:
            out.append('unknown reaction-arrow kind %s' % r.get('kind'))
    for when, saved in _models(f):
        if saved:
            out += _arrow_counts(f, saved, when)
            for arrow in saved['arrows']:
                if arrow['kind'] not in ('both', 'stoich'):
                    continue
                segments = arrow.get('segments') or []
                kind = 'reaction' if arrow['kind'] == 'both' else 'line'
                head = 'full' if arrow['kind'] == 'both' else 'none'
                if len(segments) != 2 or any(s['kind'] != kind or s.get('head') != head or s.get('tail') != 'none' for s in segments):
                    out.append('%s: %s needs two %s segments with %s heads' % (when, arrow['kind'], kind, head))
                elif arrow['kind'] == 'both':
                    a, b = segments
                    dot = (a['x2'] - a['x1']) * (b['x2'] - b['x1']) + (a['y2'] - a['y1']) * (b['y2'] - b['y1'])
                    if dot >= 0:
                        out.append('%s: both reaction arrows must point in opposite directions' % when)
    return out


def det_radical_direction(f):
    out = []
    measured = {a['id']: a for a in f.report['curved']}
    for arrow in f.curved:
        if arrow['electrons'] != 1 or arrow['from']['kind'] != 'atom':
            continue
        ref = arrow['from']['refs'][0]
        marks = [m for m in f.report['radicals'] if m.get('ref') == ref and m.get('center_pt')]
        row = measured.get(arrow['id'], {})
        if not marks or not row.get('start'):
            out.append('%s: fishhook tail has no measured unpaired-electron dot' % arrow['id'])
            continue
        dot = min((m['center_pt'] for m in marks), key=lambda p: math.dist(p, row['start']))
        side = angle_of(f.xy(ref), dot)
        if arrow['to']['kind'] == 'bond' and ref in arrow['to']['refs']:
            # a dot whose electron goes into one of its own bonds sits off its bonds (adapter.ts placeRadicals): 120
            # degrees from a lone bond, else in the middle of the widest opening between them
            dirs = sorted(angle_of(f.xy(ref), f.xy(n)) for n in f.nbrs.get(ref, []))
            if len(dirs) == 1:
                wish = [(dirs[0] + 120) % 360, (dirs[0] + 240) % 360]
            else:
                wide, wish = -1.0, []
                for k, t in enumerate(dirs):
                    g = (dirs[k + 1] if k + 1 < len(dirs) else dirs[0] + 360) - t
                    if g > wide + 1e-6:
                        wide, wish = g, [(t + g / 2) % 360]
            if wish and min(adiff(side, w) for w in wish) > 90:
                out.append('%s: reacting unpaired-electron dot sits beside the bond its fishhook goes into' % arrow['id'])
        else:
            target = tuple(sum(f.xy(r)[k] for r in arrow['to']['refs']) / len(arrow['to']['refs']) for k in (0, 1))
            if adiff(side, angle_of(f.xy(ref), target)) > 90:
                out.append('%s: reacting unpaired-electron dot faces away from its target' % arrow['id'])
        if math.dist(dot, row['start']) > LONE_PAIR_TAIL_MAX_PT:
            out.append('%s: fishhook tail is off its drawn unpaired-electron dot' % arrow['id'])
    return out


def det_figure_style(f):
    out, choices = [], f.resolved.get('drawing', {'charge_circles': True, 'partial_bonds': 'dashed'})
    kinds = set()
    for c in f.report['charges']:
        a = f.atoms.get(c['ref'], {})
        if abs(a.get('charge', 0)) == 1 and not a.get('ion_text') and not a.get('radical') and a.get('kind', 'atom') == 'atom':
            kinds.add(c['kind'])
    want = 'circle' if choices.get('charge_circles', True) else 'text'
    if len(kinds) > 1:
        out.append('mixed circled and uncircled structure charges in one figure')
    elif kinds and kinds != {want}:
        out.append('structure charge style differs from figure-wide drawing.charge_circles')
    for b in f.bonds:
        if b.get('style') not in ('partial', '1.5'):
            continue
        rows = _styled_ink(f, b)
        marks = rows if b['style'] == 'partial' else [r for r in rows if abs(r[2]) >= .3]
        if not marks:
            continue  # the bond detector reports the missing ink
        dotted = all(abs(r[1] - r[0] - r[3]) <= .15 for r in marks)
        if dotted != (choices.get('partial_bonds', 'dashed') == 'dotted'):
            out.append('%s-%s: partial-line style differs from figure-wide drawing.partial_bonds' % (b['a'], b['b']))
    return out


def species_ink(f, *, contacts=False):
    """Include dotted lines and anchored text when planning clearance around a contact."""
    groups = collections.defaultdict(list)
    group = {ref: _gap_group(a, f.nbrs) for ref, a in f.atoms.items()}
    # The metal and its haptic ligand are one connected complex. The centroid
    # is a bond endpoint, never a free molecule. Keep all third-party checks.
    for panel in f.resolved['panels']:
        for eta in panel.get('eta', []):
            attached = {group[r] for r in [eta['center'], *eta['atoms']]}
            group = {r: group[eta['metal']] if g in attached else g for r, g in group.items()}
    def add(ref, shape):
        if ref in f.atoms:
            groups[group[ref]].append((ref, shape))
    for ref, a in f.atoms.items():
        if not a.get('hidden_h'):
            parts = f.label_parts(ref)
            for box in parts:
                add(ref, box_shape(box))
            if not parts:
                add(ref, disk_shape(f.xy(ref), float(f.style['line_width_pt']) / 2))
    for c in f.report['charges']:
        if c['kind'] == 'circle' and c['center']:
            add(c['ref'], disk_shape(c['center'], c['outer_d'] / 2))
    for pair in f.report['lone_pairs']:
        for dot in pair['dots']:
            add(pair['ref'], disk_shape(dot, pair['radius']))
    if contacts:
        for ref, kind, _, box in f.texts():
            if kind == 'text':
                add(ref, box_shape(box))
    kinds = ('bond', 'hbond') if contacts else ('bond',)
    for shape in f.scene()['bonds']:
        if shape.owner and shape.owner[0] in kinds:
            add(shape.owner[1][0], shape)
    return group, groups


def det_species_gap(f):
    """Two species of a panel closer than half a bond length of white; the ends of a hydrogen bond are exempt."""
    limit = RULES['SPECIES_GAP_BONDS'] * f.bond_pt
    group, groups = species_ink(f)
    exempt = {frozenset(h) for h in f.hbonds}
    boxes = {sp: _boxes([shape for _, shape in group]) for sp, group in groups.items()}
    out = []
    for panel in f.resolved['panels']:
        species = list(dict.fromkeys(group[a['ref']] for a in panel['atoms'] if not a.get('hidden_h')))
        for i, sa in enumerate(species):
            for sb in species[i + 1:]:
                gap, pair = limit, None
                # gap never exceeds limit: only the pairs within limit along x and y can pass bbox_gap < gap
                near = _near_pairs(boxes.get(sa, _boxes([])), boxes.get(sb, _boxes([])), limit)
                for (ra, a), cands in zip(groups[sa], near):
                    for rb, b in (groups[sb][k] for k in cands):
                        if frozenset((ra, rb)) not in exempt and co.bbox_gap(a.bbox, b.bbox) < gap:
                            g = shape_clear(a, b)
                            if g < gap:
                                gap, pair = g, (ra, rb)
                if pair:
                    out.append(Finding('%s and %s are %.1f pt apart (under half a bond, %.1f pt)' % (pair[0], pair[1], gap, limit),
                                       atoms=pair, value=gap, threshold=limit, kind='species gap'))
    # a residue name written on the line of another molecule's letters reads as one label with them (Cl- Ser132): the
    # two keep half a bond apart along the line
    found = {frozenset((group[a], group[b])) for x in out for a, b in [x.atoms]}
    letters = [(ref, box) for ref, a in f.atoms.items() if not a.get('hidden_h') for box in f.label_parts(ref)]
    residues = f.residue_atoms()
    for t in f.report['texts']:
        owner = (t.get('ref') or f.residue_atom(t, residues)) if t['box'] and t.get('role') in ('residue', 'abbrev') else None
        if owner not in f.atoms:
            continue
        sa, box = group[owner], t['box']
        near = {}
        for ref, other in letters:
            sb = group[ref]
            if sb == sa or sb.split('.', 1)[0] != sa.split('.', 1)[0] or frozenset((owner, ref)) in exempt:
                continue
            if not _same_line(box, other):
                continue                                 # not on the same line (a letter raised or dropped half a line)
            gap = max(other[0] - box[2], box[0] - other[2])
            if gap < limit and gap < near.get(sb, (limit,))[0]:
                near[sb] = (gap, ref)
        for sb, (gap, ref) in near.items():
            if frozenset((sa, sb)) not in found:
                found.add(frozenset((sa, sb)))
                out.append(Finding('%s and %s are %.1f pt apart on one line (under half a bond, %.1f pt)' % (owner, ref, gap, limit),
                                   atoms=(owner, ref), value=gap, threshold=limit, kind='species gap'))
    return out


def det_plus_place(f):
    """A "+" text that does not stand in the gap between two species of one panel, at a height each of them reaches
    (within half a bond length)."""
    reach = 0.5 * f.bond_pt
    boxes = collections.defaultdict(list)
    for ref, a in f.atoms.items():
        if not a.get('hidden_h'):
            x, y = f.xy(ref)
            boxes[a['species']] += f.label_parts(ref) or [(x, y, x, y)]
    for shape in f.scene()['bonds']:
        if shape.owner and shape.owner[0] == 'bond' and shape.owner[1][0] in f.atoms:
            boxes[f.atoms[shape.owner[1][0]]['species']].append(shape.bbox)
    span = {sp: (min(b[0] for b in bs), min(b[1] for b in bs), max(b[2] for b in bs), max(b[3] for b in bs)) for sp, bs in boxes.items()}
    out = []
    for t in f.report['texts']:
        if t['text'] != '+' or not t['box'] or t.get('role') not in (None, 'text'):
            continue
        x0, y0, x1, y1 = t['box']
        cy = (y0 + y1) / 2
        if not any(sa.split('.', 1)[0] == sb.split('.', 1)[0] and a[2] <= x0 and b[0] >= x1 and a[1] - reach <= cy <= a[3] + reach
                   and b[1] - reach <= cy <= b[3] + reach for sa, a in span.items() for sb, b in span.items() if sa != sb):
            out.append('"+" at (%.1f, %.1f) pt does not stand between two species of its panel at a height both reach'
                       % ((x0 + x1) / 2, cy))
    return out


def det_bond_crossing(f):
    """Two bonds of a panel that cross, a hydrogen bond that crosses a bond or another hydrogen bond, or two unbonded
    atoms closer than 0.4 bond length. Perspective strokes have separate readability rules."""
    def free(ref):
        a = f.atoms[ref]
        return not a.get('ts') and not a.get('hidden_h') and a.get('kind') != 'center'
    def panel(ref):
        return ref.split('.', 1)[0]
    bonds = [b for b in f.bonds if b['a'] in f.atoms and b['b'] in f.atoms and free(b['a']) and free(b['b'])]
    lines = [h for h in f.hbonds if all(r in f.atoms for r in h)]
    bond_boxes = _boxes([_seg_box(f.xy(b['a']), f.xy(b['b'])) for b in bonds])
    line_boxes = _boxes([_seg_box(f.xy(h[0]), f.xy(h[1])) for h in lines])
    # two segments are no closer than their boxes: only the pairs whose boxes are under 0.5 pt apart are measured
    out = []
    from projections import conflicts
    groups = collections.defaultdict(list)
    for b in f.bonds:
        a, c = b['a'], b['b']
        if f.atoms.get(a, {}).get('ts') and f.atoms.get(c, {}).get('ts') and not b.get('hidden_h'):
            groups[a.rsplit(':', 1)[0]].append((a, c, b['order'], b.get('style')))
    for edges in groups.values():
        xy = {m: f.xy(m) for e in edges for m in e[:2]}
        for refs, reason in conflicts(edges, xy):
            out.append(Finding('bonds %s-%s and %s-%s %s' % (*refs, reason),
                               kind='perspective overlap', atoms=refs))
    for i, (b, cands) in enumerate(zip(bonds, _near_pairs(bond_boxes, bond_boxes, 0.5))):
        for c in (bonds[k] for k in cands if k > i):
            if panel(b['a']) == panel(c['a']) and not {b['a'], b['b']} & {c['a'], c['b']} and \
                    co.dist_seg_seg(f.xy(b['a']), f.xy(b['b']), f.xy(c['a']), f.xy(c['b'])) < 0.5:
                out.append('bonds %s-%s and %s-%s cross' % (b['a'], b['b'], c['a'], c['b']))
    for h, cands in zip(lines, _near_pairs(line_boxes, bond_boxes, 0.5)):
        for c in (bonds[k] for k in cands):
            if panel(c['a']) == panel(h[0]) and not set(h) & {c['a'], c['b']} and \
                    co.dist_seg_seg(f.xy(h[0]), f.xy(h[1]), f.xy(c['a']), f.xy(c['b'])) < 0.5:
                out.append(Finding('hbond %s-%s crosses bond %s-%s' % (h[0], h[1], c['a'], c['b']), kind='hbond crosses', hbonds=(h,), arrows=(), atoms=(*h, c['a'], c['b'])))
    for i, h in enumerate(lines):
        for g in lines[i + 1:]:
            if panel(g[0]) == panel(h[0]) and not set(h) & set(g) and \
                    co.dist_seg_seg(f.xy(h[0]), f.xy(h[1]), f.xy(g[0]), f.xy(g[1])) < 0.5:
                out.append(Finding('hbond %s-%s crosses hbond %s-%s' % (h[0], h[1], g[0], g[1]), kind='hbond crosses', hbonds=(h, g), arrows=(), atoms=(*h, *g), exception='two hbonds'))
    bonded = {frozenset((b['a'], b['b'])) for b in f.bonds}
    refs = [r for r in f.atoms if free(r)]
    limit = ATOM_CLEAR * f.bond_pt
    points = _boxes([(*f.xy(r), *f.xy(r)) for r in refs])
    for i, (ra, cands) in enumerate(zip(refs, _near_pairs(points, points, limit))):
        for rb in (refs[k] for k in cands if k > i):
            if panel(ra) == panel(rb) and frozenset((ra, rb)) not in bonded and math.dist(f.xy(ra), f.xy(rb)) < limit:
                out.append('%s and %s are %.1f pt apart (under 0.4 bond, %.1f pt)' % (ra, rb, math.dist(f.xy(ra), f.xy(rb)), limit))
    return out


DETECTOR_FUNCS = {name: globals()['det_' + name] for name in DETECTORS}


def _spec_edit(f, refs):
    """One spec edit that gives the named atoms room: shift the species placed later in the panel one bond length away
    from the other one or, when one species is named, turn it where it first appears."""
    sids = list(dict.fromkeys(f.atoms[r]['species'] for r in refs))
    if not sids:
        return 'move the neighboring species one bond length away with offset'
    panel = next(p for p in f.resolved['panels'] if any(a['species'] == sids[0] for a in p['atoms']))
    order = list(dict.fromkeys(a['species'] for a in panel['atoms']))
    sids = sorted((x for x in sids if x in order), key=order.index)
    key = sids[-1][len(panel['id']) + 1:]
    if len(sids) == 1:
        if sum(a['species'] == sids[0] for a in panel['atoms']) == 1:
            return 'move species %s in panel %s with offset' % (key, panel['id'])
        first = next(p['id'] for p in f.resolved['panels'] if any(a['species'] == '%s.%s' % (p['id'], key) for a in p['atoms']))
        return ('set "rotate": 30 on species %s in panel %s (then -30; if both fail, abbreviate a non-reacting group beside '
                'these atoms or split the step into two panels)' % (key, first))
    (x0, y0), (x1, y1) = ([sum(a[k] for a in panel['atoms'] if a['species'] == x) / sum(a['species'] == x for a in panel['atoms'])
                           for k in ('x', 'y')] for x in (sids[0], sids[-1]))
    step = [1 if x1 >= x0 else -1, 0] if abs(x1 - x0) >= abs(y1 - y0) else [0, 1 if y1 >= y0 else -1]
    return 'add %s to "offset" of species %s in panel %s' % (json.dumps(step), key, panel['id'])


def _arrow_in_own_species(f, finding):
    """True when an arrow-bond overlap lies inside one species: the arrow's atoms and the bond all belong to it."""
    if finding.kind != 'bond' or len(finding.atoms) != 2 or not finding.arrows:
        return False
    bond = list(finding.atoms)
    panel = bond[0].split('.', 1)[0] + '.'
    arrow = next((c for c in f.curved if c['id'] == finding.arrows[0]
                  and any(r.startswith(panel) for k in ('from', 'to') for r in c[k]['refs'])), None)
    if arrow is None:
        return False
    refs = [r for k in ('from', 'to') for r in arrow[k]['refs']] + bond
    return all(r in f.atoms for r in refs) and len({f.atoms[r]['species'] for r in refs}) == 1


NO_FIX = 'the input cannot fix this (a drawing or saving defect)'
NO_FIX_LAYOUT = NO_FIX + ': abbreviate a non-reacting group or split the step into two panels'
LAYOUT_ACTIONS = frozenset((   # checks whose FIX Action revises the layout: printed only when the user asked for a revision
    'overlap_text_text', 'overlap_text_bond', 'overlap_arrow_text', 'overlap_arrow_bond', 'overlap_arrow_arrow',
    'overlap_charge', 'arrows_shape', 'chain_angles', 'four_bond', 'bond_crossing', 'bond_lengths', 'label_bonds',
    'one_label_bonds', 'number_place', 'number_clear', 'species_gap', 'charge_open', 'lone_pair_geometry', 'hbond_dots',
    'partial_dashes', 'delocalized_bonds', 'ts_brackets', 'polymer_sru'))
INPUT_ACTIONS = {              # the input part of an Action that also moves the layout
    'arrows_ends': "check this arrow's from/to maps",
    'charge_own_atom': 'keep the charge on this atom; draw a blocking implicit H explicitly as [H:n] with a fresh map'}


def input_action(name, action):
    """The part of a FIX Action that edits the chemistry or the input, without any layout revision ('' when none)."""
    if name in LAYOUT_ACTIONS:
        return ''
    if name in INPUT_ACTIONS:
        return INPUT_ACTIONS[name]
    action = action.replace(NO_FIX_LAYOUT, NO_FIX)
    return '' if action == NO_FIX else action


def repair_hints(f, name, findings):
    """Translate detector findings back to spec locations, with one concrete edit per finding ({move}: _spec_edit)."""
    no_fix = NO_FIX_LAYOUT
    actions = {
        'partial_dashes': 'restore the partial bond style; keep at least three round dots and separate adjacent labels',
        'radical_marks': 'set the atom radicals count and keep each dot after its complete label',
        'electron_flow': 'start fishhooks at drawn unpaired electrons or supply both electrons of a bond; point new bonds at a two-atom gap',
        'isotopes': 'keep the isotope mass in bracket SMILES and redraw its superscript',
        'hydrogen_display': 'keep reacting and stereochemical H explicit; fold only nonreacting H into its neighbor',
        'coordination': 'use coord plain bonds, explicit ligand H, and the correct eta attachment atoms',
        'metal_geometry': 'use geometry with ligand order matching the specified coordination template',
        'residue_codes': 'use one residue code style in the whole figure (three-letter by default)',
        'residue_once': 'show each residue once per panel: draw a residue whose backbone takes part, with its side chain if that takes part too, and consecutive residues drawn with their backbone, as one species; end the backbone with dummy atoms listed in "cut" (wavy truncation marks) and name each residue with a text near its alpha carbon; a residue whose side chain alone takes part keeps its "residue" label',
        'reaction_kinds': 'choose single, equilibrium, resonance, both, stoich or retro and redraw',
        'delocalized_bonds': 'restore the 1.5 bond style; keep the dashed line parallel and inside the ring',
        'ts_brackets': 'use ts: true and leave room around the automatic brackets and upper-right double dagger',
        'polymer_sru': 'use polymer: {"left": ..., "right": ...} and leave room around the SRU brackets and lower-right subscript',
        'arrows_ends': 'check this arrow\'s from/to maps; then {move} so that the requested atom/bond is nearest to the endpoint',
        'arrows_lone_pair': 'put the reacting atom in lone_pairs and redraw this arrow from that pair; for an atom without a lone pair, start the arrow at a bond',
        'charge_own_atom': 'keep the charge on this atom; draw a blocking implicit H explicitly as [H:n] with a fresh map, or {move}',
        'chain_angles': 'remove xy overrides on this chain segment to restore 120-degree angles, or move its connected branch as a unit',
        'bond_crossing': 'remove xy overrides on these atoms so the automatic layout places the branch, or give the crowded branch its own side with xy on its root atom; bonds and hydrogen bonds must not cross (for a hydrogen bond, run scripts/fix_hbonds.py first)',
        'four_bond': 'remove xy overrides on this atom and its neighbors so the two chain bonds are 120 degrees apart and the other two 60 degrees apart',
        'overlap_text_text': 'move a named free text with xy/near; for atom labels {move}; keep the required atom labels and numbers',
        'overlap_text_bond': 'move a named free text with xy/near; for an atom label {move}',
        'number_place': 'keep the requested number in numbers; {move} to leave room beside its own atom',
        'number_clear': 'keep the number in numbers; {move} to give its glyphs clearance from the named ink',
        'bond_lengths': 'remove the xy override at the named bond ends, or move the whole branch so that this bond keeps one standard bond length',
        'label_bonds': 'remove the xy override that stretches or shortens this bond and redraw; the scripts lengthen a two-label bond themselves where its line would be a dot, a curved arrow uses it or a charge sits squeezed between the labels',
        'one_label_bonds': 'restore one standard bond length between these atoms; remove conflicting xy overrides and redraw',
        'graph': 'check the named species\' SMILES and bond_style; if they are right, ' + no_fix,
        'cdxml': 'check this species\' abbrev/residue element and bond_style; if they are right, ' + no_fix,
        'stereochemistry': ('remove any bond_style override that contradicts the SMILES; in a chair or boat, put the named ring '
                            'atom\'s substituent on the other face as the source draws it, or list the ring atoms in the other '
                            'direction for the mirror image; if the STEREO lines agree with the source, ' + no_fix),
        'frame': 'run --check-env with the same --browser-cmd; install Arial or Liberation Sans if its font-width check fails, then redraw',
        'arrows_shape': '{move} to allow a short arc between the arrow\'s from/to maps',
        'column_arrows': no_fix,
        'arrows_count': no_fix,
        'arrows_head': 'set this arrow\'s electrons to the intended 1 or 2 and redraw',
        'arrows_steps': ('add the missing curved arrow in the named panel: from the breaking bond ("species:a-b") to the atom that keeps '
                         'its electrons, and to a forming bond as a two-atom "to"; if the source itself draws this step without '
                         'curved arrows, set "summary": true on that reaction arrow'),
        'arrows_color': no_fix,
        'number_on_h': 'keep the required number on its heavy atom in numbers; express a moving H as a mapped atom without a number',
        'number_size': no_fix,
        'charges': 'correct the named atom\'s bracket charge in SMILES and redraw',
        'hydrogens': 'correct the bracket H count or explicitly map a moving H in SMILES, then redraw',
        'labels_drawn': 'add the required carbon map to this species\' show list, keep its label, and redraw',
        'colors': 'check this atom or bond in colors and redraw',
        'charge_circled': 'write the single charge on its actual atom in SMILES and redraw with the default circle',
        'charge_size': no_fix,
        'ion_text': 'write the monatomic ion or multiple charge in its SMILES and redraw as superscript charge text',
        'overlap_charge': '{move} so the default charge circle clears the named ink',
        'species_gap': '{move} so the two molecules stand half a bond apart',
        'overlap_arrow_text': 'move a named free text with xy/near, or {move}',
        'overlap_arrow_bond': '{move} so the arrow\'s route clears the named bond',
        'overlap_arrow_arrow': '{move} to leave distinct routes',
        'charge_open': '{move} so the charge has an open side',
        'lone_pair_geometry': '{move} so a seat above, below, left or right of the atom is free',
        'carbon_labels': 'add this carbon\'s map to the species\' show list',
        'stereo_display': 'follow the finding: write the named H as [H:n] with a fresh map, or remove the bond_style override at this center so that the scripts choose the wedges',
        'figure_style': 'set drawing.charge_circles and drawing.partial_bonds once for the whole figure and remove label or bond_style entries that draw another style',
    }
    hints = []
    for finding in findings:
        refs = list(dict.fromkeys(finding.atoms))
        places, named = [], []
        for ref in refs:
            sid, mp = ref.rsplit(':', 1)
            panel = next((p['id'] for p in f.resolved['panels'] if any(a['ref'] == ref for a in p['atoms'])), '?')
            key = sid[len(panel) + 1:] if sid.startswith(panel + '.') else sid
            places.append('panel %s, species %s, atom %s (%s)' % (panel, key, mp, f.atoms[ref]['el']))
        for panel in f.resolved['panels']:
            for arrow in panel['curved']:
                if arrow['id'] in finding.arrows:
                    places.append('panel %s, arrow %s' % (panel['id'], arrow['id']))
                    named += arrow['from']['refs'] + arrow['to']['refs']
            for i, text in enumerate(panel.get('texts', [])):
                if text['text'].replace('\n', '') in finding.texts:     # a drawn text reads its lines run together
                    places.append('panel %s, texts[%d]' % (panel['id'], i))
            title = panel.get('title')
            if title and title['text'] in finding.texts:
                places.append('panel %s, title' % panel['id'])
        if not places:
            places = ['panels %s (figure-wide %s)' % (', '.join(p['id'] for p in f.resolved['panels']), name)]
        if name == 'arrows_ends' and finding.kind == 'unrouted':
            places = [place for place in places if ', arrow ' in place]
        action = ('remove this arrow\'s manual bend and any plus along its path; bring its ends closer with near between species, '
                  'or move the receiving branch with xy within one species' if name == 'arrows_ends' and finding.kind == 'unrouted' else
                  'pair each H with the acceptor on its own side (swap the two acceptors when they are equivalent, such as the '
                  'two O of a carboxylate), or turn the donor group with xy so that the lines do not cross'
                  if finding.exception == 'two hbonds' else
                  'run `python scripts/fix_hbonds.py INPUT --out NEW_DIR` once; if the line still overlaps, follow the hydrogen-bond '
                  'note under "Hand placement" in scripts/README.md' if finding.kind in ('hbond crosses', 'hbond dots', 'hbond') else
                  'first add the missing H to the bracket atom in the SMILES; only when the source draws an unpaired electron on '
                  'this atom, list it in the species\' radicals' if finding.kind == 'inferred radical' else
                  'the arrow and the bond are in one species, so turning that species keeps the overlap: change this arrow\'s '
                  '"bend" (the opposite sign, or a larger value up to 1.6); if it still touches, move the bond\'s branch with xy, '
                  'abbreviate a non-reacting group beside these atoms, or split the step into two panels'
                  if name == 'overlap_arrow_bond' and _arrow_in_own_species(f, finding) else
                  'give the named text a "near" direction away from the other name, or move the molecule of a residue '
                  'name with offset' if finding.kind == 'names' else
                  'draw the side chain the residue name stands for in the SMILES between the name and the reacting '
                  'atom' if finding.kind == 'side chain' else
                  'draw the atom this abbreviation attaches through in the SMILES and abbreviate only the rest (an S '
                  'atom with the abbreviation CoA for SCoA)' if finding.kind == 'label mismatch' else
                  NO_FIX if finding.kind == 'subscript charge' else
                  actions.get(name, no_fix))
        action = action.replace('{move}', _spec_edit(f, refs or named))
        hints.append('%s: %s; %s. Action: %s.' % (name, '; '.join(dict.fromkeys(places)), finding, action))
    return hints


INPUT_CHECKS = ('arrows_steps', 'residue_codes', 'residue_once', 'radical_marks', 'electron_flow')


_SPECIES_REF = re.compile(r'\b([A-Za-z][A-Za-z0-9]*)\.[A-Za-z_]\w*:(?:\d+|(?=\s))')     # an atom, or a species ("TS.sub: ...")


def _name_patterns(f):
    """(atom refs, arrow ids) as two patterns that find them in a finding's text, made once per figure."""
    if getattr(f, '_name_res', None) is None:
        def alternatives(names):
            return '|'.join(re.escape(n) for n in sorted(names, key=len, reverse=True)) or '(?!)'
        f._name_res = (re.compile(r'(?<![\w.])(?:%s)(?!\d)' % alternatives(f.atoms)),
                       re.compile(r'(?<![\w.:-])(?:%s)(?![\w-]|\.\w)' % alternatives(c['id'] for c in f.curved)))
    return f._name_res


def _named(f, check, x):
    """x (a finding's text) as a Finding of check, with the atoms, arrows and panels it names."""
    x = x if isinstance(x, Finding) else Finding(x)
    x.check = check
    x.warning |= check in ADVISORY
    if not x.texts and not (x.explicit_atoms and x.explicit_arrows) and "'" in x:
        x.texts = tuple(t['text'].replace('\n', '') for p in f.resolved['panels']
                        for t in p.get('texts', []) + ([p['title']] if p.get('title') else [])
                        if repr(t['text'].replace('\n', '')) in x)
    if not x.atoms and not x.explicit_atoms:
        x.atoms = tuple(_name_patterns(f)[0].findall(x))
    if not x.arrows and not x.explicit_arrows:
        x.arrows = tuple(_name_patterns(f)[1].findall(x))
    starts = {c['id']: c['from']['refs'][0] for c in f.curved if c['from'].get('refs')}
    panels = set() if x.explicit_atoms and x.explicit_arrows else set(_SPECIES_REF.findall(x))
    x.panels = tuple(sorted({r.split('.', 1)[0] for r in x.atoms} | panels
                            | {starts[a].split('.', 1)[0] for a in x.arrows if a in starts}))
    return x


def scored_figure(drawn, name='candidate'):
    """Apply the geometry checks to polygon coordinates before any files are rendered."""
    report = drawn['report']
    fig = Figure(drawn['resolved'], report, drawn['reload'], None, name=name)
    fig.planning = True
    fig.saved = drawn['reload']
    scene = {'bonds': [], 'marks': [], 'arrows': []}
    scale = report['px_per_pt']
    for role, key, polygons in drawn['geometry']:
        shapes = []
        for polygon in polygons:
            # Use the same precision and units as the vector writer.
            points = [(round(x, 2) / scale, round(y, 2) / scale) for x, y in polygon]
            closed = len(points) > 2
            shapes.append(co.Shape(role, 'poly' if closed else 'line', points, closed, closed, 0. if closed else .3, ''))
        if role == 'arrow':
            scene['arrows'].append((key, shapes))
        else:
            scene['marks' if role == 'mark' else 'bonds'].extend(shapes)
    fig._scene = scene
    fig._assign_ink()
    return fig


def run_checks(f, input_only=False, scoring=False):
    """{'checks': {name: {'ok', 'findings'}}, 'ok', 'failed': [names], 'tables': {...}}.  Each finding and warning is a
    Finding.  scoring: a layout without file checks. Every actual export receives all applicable checks."""
    # Reports may be edited between successive passes over a figure.
    for key in ('_measured_bonds', '_ring_edges'):
        vars(f).pop(key, None)
    res = {}
    applicable = applicable_detectors(f)
    if input_only:
        applicable = [n for n in applicable if n in INPUT_CHECKS]
    if scoring:
        applicable = [n for n in applicable if n != 'cdxml' and (n != 'frame' or f.svg_text)]
    angles_rows, num_rows = [], []
    for name in DETECTORS:
        if name not in applicable:
            res[name] = {'ok': True, 'findings': [], 'warnings': [], 'applicable': False}
            continue
        try:
            if name == 'chain_angles':
                found, angles_rows = det_chain_angles(f, report_all=True)
            elif name == 'number_place':
                found = det_number_place(f, num_rows)
            elif input_only and name == 'radical_marks':
                found = inferred_radicals(f)
            elif input_only and name == 'electron_flow':
                from iupac_features import electron_flow_errors
                found = electron_flow_errors(f.curved, atoms=f.atoms, bonds=f.bonds,
                                             pair_counts=collections.Counter(f.lone_pairs), advisory=True)
            else:
                found = DETECTOR_FUNCS[name](f)
        except (KeyError, TypeError, ValueError, ZeroDivisionError) as e:
            found = ['the check could not run: %s: %s' % (type(e).__name__, e)]
        found = [_named(f, name, x) for x in found]
        warnings = [x for x in found if x.warning]
        found = [x for x in found if not x.warning]
        res[name] = {'ok': not found, 'findings': found, 'warnings': warnings, 'applicable': True}
        if found:
            res[name]['repairs'] = repair_hints(f, name, found)
    ring = _ring_bonds(f)
    tables = {
        'angles_over_tolerance': [{'ref': r, 'angles': [round(a, 1) for a in ang], 'max_deviation': round(d, 1),
                                   'allowed': f.exceptions.get(r)} for r, ang, d in angles_rows if d > ANGLE_TOL],
        'max_chain_angle_deviation': round(max([d for _, _, d in angles_rows] or [0.0]), 2),
        'four_bond_atoms': [{'ref': r, 'directions': {n: round(angle_of(f.xy(r), f.xy(n)), 1) for n in c + e}}
                            for r, c, e in _four_bond_atoms(f)],
        'one_label_visible_line_pt': one_label_reference(f),
        'label_bond_reference_pt': f.bond_pt,
        'lengthened_bonds': [{'bond': '%s-%s' % (b['a'], b['b']), 'length_pt': r['length'], 'visible_line_pt': r['visible'],
                              'length_bond_lengths': round(r['length'] / f.bond_pt, 3) if r['length'] else None,
                              'ring': tuple(sorted((b['a'], b['b']))) in ring}
                             for b, r in _report_bonds(f) if r and _bond_kind(f, b) == 2],
        'numbers': num_rows,
        'circles': [{'ref': c['ref'], 'outer_d_pt': c['outer_d']} for c in _circles(f)],
        'default_circle_d_pt': round(default_circle_d(f), 3),
    }
    failed = [n for n in DETECTORS if not res[n]['ok']]
    return {'figure': f.name, 'features': sorted(f.features), 'applicable': applicable,
            'not_applicable': [n for n in DETECTORS if n not in applicable],
            'checks': res, 'ok': not failed, 'failed': failed, 'tables': tables,
            'signals': [] if input_only else layout_signals(f, res, angles_rows)}


PROTECTED_CHECKS = ('graph', 'stereochemistry', 'charges', 'hydrogens', 'labels_drawn', 'arrows_count', 'arrows_head',
                    'arrows_color', 'colors', 'frame', 'bond_crossing')
                        # checks a layout candidate may not add a finding to (a hydrogen bond's crossing line excepted:
                        # one that moves elsewhere may still be fewer)


def _signal_counts(result, arrows=None):
    """(route signals, arrows_clear signals) of the result, of the arrows ids only when given."""
    sig = [s for s in result.get('signals') or [] if arrows is None or s[1] in arrows]
    return sum(1 for s in sig if s[0] == 'route'), sum(1 for s in sig if s[0] == 'arrows_clear')


def affected_panels(*results):
    """Include panels repaired by intermediate candidates when rebuilding from the original input."""
    return sorted({pid for r in results for name in r['failed']
                   for finding in r['checks'][name]['findings'] for pid in finding.panels})


def figure_key(result, pid=None, arrows=None):
    """Failed checks, findings, route and clearance signals, globally or within one panel.
    There is no CDXML read-back during candidate scoring.
    """
    counts = {n: len(c['findings']) if pid is None else sum(pid in x.panels for x in c['findings'])
              for n, c in result['checks'].items() if n != 'cdxml'}
    return (sum(n in counts and (pid is None or bool(counts[n])) for n in result['failed']),
            sum(counts.values())) + _signal_counts(result, arrows)


def protected_kept(before, after, pid=None):
    """True when after adds no finding to PROTECTED_CHECKS that before did not have (of the findings that name panel pid
    or no panel, when pid is given)."""
    def kept(r, n):
        return {x.identity if isinstance(x, Finding) else x for x in r['checks'][n]['findings']
                if getattr(x, 'kind', None) != 'hbond crosses'
                and (pid is None or not getattr(x, 'panels', ()) or pid in x.panels)}
    return all(kept(after, n) <= kept(before, n) for n in PROTECTED_CHECKS if n in after['checks'])


SIGNAL_ANGLE = 30.0     # degrees off 120 beyond which a chain angle counts as a layout defect (the checks only warn from ANGLE_TOL;
                        # 30 itself is the script's own 30-degree turn, a layout the retries may choose)


def layout_signals(f, res, angles_rows=()):
    """Layout defects the checks pass with a warning at most, which the layout search still removes when it can:
    an arrow within ARROW_CLEAR_BOND of other ink (arrows_clear), an arrow whose best route breaks a rule the checks
    judge (the backend's "no route keeps every rule", or "no route found"), and a chain angle more than SIGNAL_ANGLE off
    120 degrees at an atom with no metal neighbour, outside a repeat unit and not excused in the input.  A local arrow
    kept on its proper side across its own atom's bond (an overlap_arrow_bond warning "at its own atom") is not one,
    unless the arrow fails an overlap check as well.
    Returns [(kind, arrow id or atom ref, size)]: the gap in pt for arrows_clear, 1 for a route, the degrees off."""
    from iupac_features import METALS
    out = []
    for w in res.get('arrows_clear', {}).get('warnings', []):
        # Negative clearance already fails the overlap check. Only count
        # non-overlapping near misses as additional spacing signals.
        if w.value >= 0:
            out.append(('arrows_clear', w.arrows[0], round(w.value, 2)))
    own = {a for w in res.get('overlap_arrow_bond', {}).get('warnings', [])
           if w.exception == 'own atom' for a in w.arrows}
    failed = {a for n in ('overlap_arrow_text', 'overlap_arrow_bond', 'overlap_arrow_arrow')
              for x in res.get(n, {}).get('findings', []) for a in getattr(x, 'arrows', None) or ()}
    for p in getattr(f, 'problems', []):
        m = re.fullmatch(r'arrow (\S+): (?:no route keeps every rule \(.*\)|no route found)', p)
        if m and (m[1] in failed or m[1] not in own):
            out.append(('route', m[1], 1.0))
    poly = {end.rsplit(':', 1)[0] for end in _polymer_crossing_refs(f)}
    for ref, _, dev in angles_rows:
        if dev > SIGNAL_ANGLE and f.exceptions.get(ref) is None and ref.rsplit(':', 1)[0] not in poly \
                and not any(f.atoms[n]['el'] in METALS for n in f.nbrs.get(ref, ())):
            out.append(('chain_angle', ref, round(dev, 1)))
    return out


# ------------------------------------------------------------------------------------------ command line
def load_state(outdir):
    path = Path(outdir) / '.state.json'
    try:
        state = json.loads(path.read_text(encoding='utf-8'))
    except OSError as e:
        raise InputError('cannot read %s: %s' % (path, e))
    except ValueError as e:
        raise InputError('bad JSON: %s' % e)
    return state


def load_figure(outdir):
    d = Path(outdir)
    try:
        svg = (d / 'figure.svg').read_text(encoding='utf-8')
    except OSError:
        svg = None
    try:
        cdxml = (d / 'figure.cdxml').read_text(encoding='utf-8')
    except OSError:
        cdxml = None
    try:
        state = load_state(d)
        res, rep, rl = state['resolved'], state['report'], state.get('reload', {})
    except KeyError as e:
        raise InputError('%s/.state.json is missing %s' % (d, e))
    fig = Figure(res, rep, rl, svg, name=str(d), cdxml_text=cdxml)
    fig.state = state
    fig.saved = rl
    return fig


def summary_lines(result, layout_actions=False):
    """The printed lines of a result.  Each FIX line carries only the input part of its Action (input_action) unless
    layout_actions (a layout revision the user asked for: --versions)."""
    lines = []
    c = result['checks']
    names = result.get('applicable', list(c))
    excluded = result.get('not_applicable', [])
    lines.append('checks: %d/%d pass (%d not applicable%s)' % (
        sum(c[n]['ok'] for n in names), len(names), len(excluded),
        ': ' + ', '.join(excluded) if excluded else ''))
    for name in names:
        for message in c[name].get('warnings', []):
            lines.append('WARNING: %s: %s' % (name, message))
    t = result['tables']
    one = '%.2f pt' % t['one_label_visible_line_pt'] if t['one_label_visible_line_pt'] else 'n/a'
    lines.append('  largest chain-angle deviation %.1f deg; four-bond atoms %d; one-label visible line %s; circles %s pt (default %.2f)' % (
        t['max_chain_angle_deviation'], len(t['four_bond_atoms']), one,
        ', '.join(sorted({'%.2f' % x['outer_d_pt'] for x in t['circles']})) or 'none', t['default_circle_d_pt']))
    for lb in t['lengthened_bonds']:
        lines.append('  label-label bond %s: %s pt long (%s bond lengths), visible line %s pt%s' % (
            lb['bond'], lb['length_pt'], lb['length_bond_lengths'], lb['visible_line_pt'],
            ' (ring bond)' if lb.get('ring') else ''))
    for n in DETECTORS:
        repairs = [hint.partition('. Action: ') for hint in c[n].get('repairs', [])]
        shown = set()                                 # each distinct action once, at the first finding it applies to
        visible = [r for i, r in enumerate(repairs) if i < 8 or 'no route found' in r[0]]
        for hint, _, action in visible:
            action = action.rstrip('.') if layout_actions else input_action(n, action.rstrip('.'))
            lines.append('  FIX ' + hint + '.' + (' Action: %s.' % action if action and (action not in shown or 'no route found' in hint) else ''))
            shown.add(action)
        if len(repairs) > len(visible):
            lines.append('  FIX %s: (%d more)' % (n, len(repairs) - len(visible)))
    return lines


def main(argv=None):
    ap = argparse.ArgumentParser(description='Check a drawn figure against the drawing rules (see the module docstring).')
    ap.add_argument('outdir', help='directory written by draw_figure.py')
    ap.add_argument('--json', help='write all results here')
    ap.add_argument('--quiet', action='store_true', help='summary line only')
    args = ap.parse_args(argv)
    try:
        fig = load_figure(args.outdir)
        result = run_checks(fig)
    except InputError as e:
        print('check_rules.py: %s' % e, file=sys.stderr)
        return 2
    lines = summary_lines(result)
    print('\n'.join(lines[:1] if args.quiet else lines))
    if args.json:
        Path(args.json).write_text(json.dumps({'result': result}, ensure_ascii=False, indent=1), encoding='utf-8')
    return 0 if result['ok'] else 1


if __name__ == '__main__':
    sys.exit(main())
