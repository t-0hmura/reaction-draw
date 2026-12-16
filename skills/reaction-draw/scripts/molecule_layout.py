#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Molecular coordinates and geometry shared by panel placement and local moves."""
import collections
import functools
import itertools
import math
import re

import numpy as np
from stereochemistry import ambiguous_end
from svg_geometry import signed_box_gap as _box_gap, crosses as crossed, text_width, label_width, transform
from rules import RULES

CONTACT_BASE = 1.3          # distance between the two atoms of a contact (bond lengths), +0.2 per labeled atom
FISHHOOK_ROOM = 1.0         # more between two species a fishhook joins: its tail sits on a dot, and its half head meets the other fishhook's tip there
HBOND_WEIGHT = 1.5          # weight of a hydrogen-bond contact (contacts)
ARROW_GAP = 0.75            # space between a reaction arrow and the drawings on either side
ARROW_MIN = 3.0             # shortest reaction arrow
PANEL_GAP = 2.0             # space between two panels that no arrow joins
ROW_GAP = 1.2               # space between rows
TITLE_GAP = 0.8             # from the lowest drawing of a row to the middle of its titles (about 7.5 pt of white above them)
TITLE_SEP = 0.7             # least space between the titles of two neighboring panels of a row (about 10 pt)
SPECIES_GAP = RULES['SPECIES_GAP_BONDS']           # white space kept between two species of a panel (bond lengths; check_rules.det_species_gap)
PAIR_PAD = 0.27             # how far the dots of a reacting pair reach outside the label box (bond lengths; 3 pt and a margin for the label estimate)
CUT_WAVE = 0.3              # the wavy mark at a cut atom reaches this far each side of it, across its bond (bond lengths;
                            # Octet Draw's render.ts draws a wave 0.6 bond lengths long)
NEAR_DIST = 1.3             # default distance of a "near" placement of a species (atom to its middle)
HEAD_LANE = (0.3, 1.0)      # bonds: the stretch out from an atom that a curved arrow's head comes in along ...
HEAD_ROOM = 0.3             # ... and the white (bonds) it wants on each side there, within check_rules.HEAD_BESIDE_DEG
                            # of the atom's open side, from the molecule's other bonds, letters and charge circles
TEXT_NEAR_GAP = 0.8         # distance of a "near" text: from the atom to the near edge of the text
TEXT_NEAR_CLOSE = 0.5       # a closer distance a "near" name also tries, after TEXT_NEAR_GAP (a residue name beside its
                            # crowded alpha carbon)
TEXT_MISREAD = 0.5          # a "near" name this much nearer (bond lengths) another atom's letters than its own atom is
                            # avoided, as it reads as that atom's name
TEXT_FOLD = 3.0             # a "near" text wider than this (bond lengths) may be folded into two lines at the space
                            # nearest its middle (fold_text), when that places it better than one line
TEXT_FOLD_SLACK = 1          # two lines win over one only when they stand more than this many steps (15 degrees or a
                            # distance) nearer the asked place, or freer
TEXT_LINE = 1.2             # baseline to baseline of a text's lines, per em (Octet's caption LINE)
TEXT_APART = 0.8            # white space kept between two names of different molecules (texts, residue names), so
                            # that each reads as its own molecule's (check_rules.TEXT_APART_BONDS is the failing limit)
FORM_FOLD = 2.5             # a bond formed inside one molecule whose atoms stand farther apart (bond lengths) is folded
FORM_NEAR = 2.0             # to bring them this near (fold_forming)
REGULAR_SPARE = 0.1         # bonds: white kept beyond SPECIES_GAP, and ...
LINE_CLEAR = 0.5            # ... between a letter and a dotted line, when a chain is redrawn at 120 degrees after settle
                            # (Layout.fit_intra_hbonds)
RESETTLE_MOVE = 1.0         # bonds: the most another molecule may move when the panel then settles again (Layout._run)
CAP = 0.716                 # cap height of Arial per em
POLY_LABEL_CLEAR = 0.42     # bond lengths an SRU bracket keeps from the unit's labels (check_rules: 5 pt from a bond)
POLY_SPREAD = 50.0          # degrees a continuation bond keeps from the other bonds of its atom
POLY_FOLD_CLEAR = 0.9       # bond lengths between two atoms of a side group folded in over its repeat unit
DESCENT = 0.21              # depth of Arial's descenders (g, j, p, q, y) per em
SUBSCRIPT_DROP = 0.1        # how far a label's subscript digits hang below its box of capitals (bonds)
SIGN_ROOM = 0.33            # an uncircled + or - sign beside a label and its gap (bonds; 4.0-4.3 pt and 0.5-0.9 pt drawn)
LINE_SHOW, LINE_DOT = 0.6, 0.25   # two-label bonds (bonds): the page lengthens one until LINE_SHOW of line shows when an
                            # arrow uses it or its line would read as a dot (adapter.ts lengthenLabelBonds)
LABEL_CUT = 1.0 / 3         # how much of a two-label bond each label hides with its gap (bonds; 4.8 pt of line shows on
                            # most 14.4 pt two-label bonds at 10 pt)

class LayoutError(ValueError):
    """The spec cannot be laid out; the message says why."""


# ------------------------------------------------------------------------------------------ geometry
@functools.lru_cache(maxsize=1)
def _octet():
    """The drawing backend (octet/octet_draw.py), for what it decides about a label."""
    import sys
    from pathlib import Path
    here = str(Path(__file__).resolve().parent / 'octet')
    if here not in sys.path:
        sys.path.insert(1, here)
    import octet_draw
    return octet_draw


def vec(deg):
    r = math.radians(deg)
    return (math.cos(r), -math.sin(r))


def ang(dx, dy):
    return math.degrees(math.atan2(-dy, dx)) % 360.0


HAND_LENGTH_FAR = 0.6      # bonds: hand coordinates this far from one bond apart are repaired (place) ...
HAND_COLLAPSE_DEG = 60     # ... or 0.25 bond off with a bond angle at either atom under this (a squeezed-in atom); a
                           # long bond kept on purpose with standard angles (a 1.5-bond acyl carbon) stays as given
METAL_LINE = 0.5           # bonds: line a hand-placed one-atom end far from its metal keeps between the two labels
LABEL_GAP = 0.08           # ... with this much white beside each label box
HAND_REPAIR_ELEMENTS = {'H', 'B', 'C', 'N', 'O', 'F', 'Si', 'P', 'S', 'Cl', 'Se', 'Br', 'I'}
HAND_SAME_POINT = 1e-3     # bonds: two bonded atoms whose hand coordinates are this near stand on one point (an input error)
EZ_LINE = 1e-3             # bonds squared: a neighbor this near the line of its double bond stands on neither side (ez_wrong)
SNAP_CLEAR = 0.9           # bonds: an end group turned by snap_substituents keeps this far (or as far as it stood) from every other atom
ORIENT_GAIN = 0.5          # bonds: hand coordinates of a molecule drawn turned against the same molecule in an earlier
                           # panel give way to that earlier drawing (Layout.align_hand) when it fits this much nearer (RMS),
ORIENT_DEG = 45.0          # ... and the turn is a mirror image or larger than this
ORIENT_TURN = 60.0         # place_by_contact: score of a molecule turned half round, or mirrored, against its drawing
                           # in an earlier panel (a written label beside a vertical root bond costs 40, a bond short of
                           # white 300)
ORIENT_SLACK = 1e-6        # a panel whose settle estimate (settle._whole without the orientation term, with the residue
                           # names' white) grows by more than this when it keeps the way round of the other panels is
                           # laid out as given (Layout.run)
ORIENT_TRIES = 8           # layouts the search lays out beyond the layout as given (two ways per panel, panels in order)
ORIENT_WHOLE_GAIN = 0.1    # turn_whole: the least drop of the panel's turn count (1 per mirrored molecule, turn/180 else)
HAND_STEP = 30.0           # turn_whole: a panel turns by multiples of this (the hexagonal lattice stays one)
# Shape defects (shape_defects): hand coordinates with any, where the molecule's own depiction has fewer, give way to it
SHAPE_CHAIN_DEG = 30.0     # a chain angle more than this off 120 (check_rules.SIGNAL_ANGLE)
SHAPE_RING_DEG = 15.0      # a ring angle more than this off the regular polygon's (a ring sharing two bonds or more with
                           # another ring, as in a bridged system, is left out)
SHAPE_STRAIGHT_DEG = 165.0 # a ring atom whose two ring bonds stand this straight or more
SHAPE_OVERLAP_DEG = 30.0   # two bonds of one atom closer than this


def adiff(a, b):
    d = abs(a - b) % 360.0
    return min(d, 360.0 - d)


def add(p, q, s=1.0):
    return (p[0] + s * q[0], p[1] + s * q[1])


def dist(p, q):
    return math.hypot(p[0] - q[0], p[1] - q[1])


def gaps(dirs):
    """Angular gaps between sorted directions: [(start, size)] going counterclockwise."""
    ds = sorted(d % 360.0 for d in dirs)
    out = []
    for k, d in enumerate(ds):
        nxt = ds[(k + 1) % len(ds)]
        out.append((d, (nxt - d) % 360.0 or 360.0))
    return out


def small_rings(mol, largest=8):
    """[[atom indices in order round the ring]]: the shortest cycle through each ring bond, up to largest atoms."""
    out, seen = [], set()
    for e in sorted(mol.ring_bonds, key=sorted):
        a, b = sorted(e)
        prev, todo = {a: None}, [a]
        while todo and b not in prev:
            nxt = []
            for x in todo:
                for y in mol.adj[x]:
                    if y not in prev and frozenset((x, y)) != e:
                        prev[y] = x
                        nxt.append(y)
            todo = nxt
        if b not in prev:
            continue
        ring, x = [], b
        while x is not None:
            ring.append(x)
            x = prev[x]
        if len(ring) <= largest and frozenset(ring) not in seen:
            seen.add(frozenset(ring))
            out.append(ring)
    return out


def shape_defects(mol, xy, ts=False, excused=(), polymer=False):
    """[(kind, map, degrees)]: what reads as a misdrawn shape in the places xy ({map: (x, y)}): a chain angle more than
    SHAPE_CHAIN_DEG off 120 (at an atom off rings with two or three drawn bonds, not linear, no metal next to it, not in a
    repeat unit, not excused in the input), a ring angle more than SHAPE_RING_DEG off the regular polygon's, a ring atom
    whose ring bonds stand SHAPE_STRAIGHT_DEG or straighter, and two bonds of one atom closer than SHAPE_OVERLAP_DEG.  A
    transition state is held to the straight ring atom only (its partial bonds are often drawn in perspective, a forming
    bond close beside a ring bond)."""
    from iupac_features import METALS
    drawn = [i for i in range(mol.n) if mol.map[i] in xy and not mol.atoms[i].get('hidden_h')]
    on = set(drawn)
    nbrs = {i: [j for j in mol.adj[i] if j in on] for i in drawn}
    p = {i: xy[mol.map[i]] for i in drawn}

    def towards(i, j):
        return ang(p[j][0] - p[i][0], p[j][1] - p[i][1])
    out = []
    for i in drawn:
        ds = [towards(i, j) for j in nbrs[i]]
        if not ts and any(adiff(ds[a], ds[b]) < SHAPE_OVERLAP_DEG for a in range(len(ds)) for b in range(a + 1, len(ds))):
            out.append(('overlap', mol.map[i], min(adiff(ds[a], ds[b]) for a in range(len(ds)) for b in range(a + 1, len(ds)))))
        if ts or polymer or mol.in_ring[i] or len(ds) not in (2, 3) or mol.is_linear(i) or mol.atoms[i]['dummy'] \
                or mol.atoms[i]['symbol'] in METALS or mol.map[i] in excused \
                or any(mol.atoms[j]['symbol'] in METALS for j in mol.adj[i]):
            continue
        dev = max(abs(g - 120.0) for _, g in gaps(ds)) if len(ds) == 3 else abs(adiff(ds[0], ds[1]) - 120.0)
        if dev > SHAPE_CHAIN_DEG:
            out.append(('chain', mol.map[i], dev))
    rings = [r for r in small_rings(mol) if all(i in on for i in r)]
    edges = [{frozenset((r[k], r[k - 1])) for k in range(len(r))} for r in rings]
    for k, r in enumerate(rings):
        fused = any(len(edges[k] & edges[o]) >= 2 for o in range(len(rings)) if o != k)
        want = 180.0 - 360.0 / len(r)
        for v in range(len(r)):
            i = r[v]
            a = adiff(towards(i, r[v - 1]), towards(i, r[(v + 1) % len(r)]))
            if a >= SHAPE_STRAIGHT_DEG:
                out.append(('straight', mol.map[i], a))
            elif not ts and not fused and abs(a - want) > SHAPE_RING_DEG:
                out.append(('ring', mol.map[i], a))
    once = {}                    # an atom of two rings counts once for each kind
    for d in out:
        once.setdefault(d[:2], d)
    return list(once.values())


def near_candidates(direction, d):
    """Directions and distances tried for a "near" placement: the asked direction first, then turning away from it in
    30 degree steps (all twelve directions when none is asked); the asked distance first, then a little farther."""
    if direction is None:
        dirs = [270.0, 90.0, 0.0, 180.0, 300.0, 240.0, 60.0, 120.0, 330.0, 30.0, 210.0, 150.0]
    else:
        d0 = float(direction)
        dirs = [d0] + [(d0 + s * k) % 360.0 for k in (30, 60, 90, 120, 150) for s in (1, -1)] + [(d0 + 180.0) % 360.0]
    return dirs, [d, d + 0.4, d + 0.8, d + 1.2]


def fold_text(text, size_pt, bond_pt):
    """A text wider than TEXT_FOLD in two lines, broken at the space nearest its middle (never inside a {...} markup)."""
    from spec_data import plain_text as plain
    total = text_width(plain(text), size_pt, bond_pt)
    spaces = [i for i, ch in enumerate(text) if ch == ' ' and text[:i].count('{') == text[:i].count('}')]
    if '\n' in text or total <= TEXT_FOLD or not spaces:
        return text
    i = min(spaces, key=lambda i: abs(text_width(plain(text[:i]), size_pt, bond_pt) - total / 2.0))
    return text[:i] + '\n' + text[i + 1:]


def rigid_fit(old, new):
    """The turn (or mirror image) and shift that carries the points old onto new, as a function of one point."""
    ms = list(old)
    cx, cy = sum(old[m][0] for m in ms) / len(ms), sum(old[m][1] for m in ms) / len(ms)
    nx, ny = sum(new[m][0] for m in ms) / len(ms), sum(new[m][1] for m in ms) / len(ms)
    best = None
    for f in (1, -1):                       # f = -1 mirrors y first; points in a straight row take the plain turn
        a = sum((old[m][0]-cx)*(new[m][0]-nx) + f*(old[m][1]-cy)*(new[m][1]-ny) for m in ms)
        b = sum((old[m][0]-cx)*(new[m][1]-ny) - f*(old[m][1]-cy)*(new[m][0]-nx) for m in ms)
        t = math.atan2(b, a)
        c, sn = math.cos(t), math.sin(t)
        go = lambda p, c=c, sn=sn, f=f: (nx + c*(p[0]-cx) - sn*f*(p[1]-cy), ny + sn*(p[0]-cx) + c*f*(p[1]-cy))
        err = sum(dist(go(old[m]), new[m]) for m in ms)
        if best is None or err < best[0] - 1e-6:
            best = (err, go)
    return best[1]


def _seg_dist(p, a, b):
    """Distance from point p to segment a-b."""
    dx, dy = b[0] - a[0], b[1] - a[1]
    t = max(0.0, min(1.0, ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / (dx * dx + dy * dy or 1.0)))
    return dist(p, (a[0] + t * dx, a[1] + t * dy))




@functools.lru_cache(maxsize=4096)
def _label_metrics(text, size_pt, bond_pt):
    """(plain text, width, width of its first letter, whether a subscript digit follows a letter) of a label text, for
    label_box: they depend on the text alone, and the layout asks for the boxes of the same labels at many places."""
    import spec_data as specutil
    plain = specutil.plain_text(text)
    return (plain, label_width(plain, size_pt, bond_pt), text_width(plain[:1], size_pt, bond_pt),
            re.search(r'[A-Za-z)]\d', plain) is not None)


# ------------------------------------------------------------------------------------------ one molecule
class Mol(object):
    """Graph of one species with atom indices in SMILES order."""

    def __init__(self, sp):
        self.sp = sp
        g = sp['graph']
        self.atoms = g['atoms']
        self.n = len(self.atoms)
        self.map = [a['map'] for a in self.atoms]
        self.idx = sp['map_to_index']
        self.adj = [[] for _ in range(self.n)]
        self.order = {}
        for b in g['bonds']:
            self.adj[b['a']].append(b['b'])
            self.adj[b['b']].append(b['a'])
            self.order[frozenset((b['a'], b['b']))] = b['order']
        self.two_double = [len(js) == 2 and all(self.order[frozenset((i, j))] == 2 for j in js)
                           for i, js in enumerate(self.adj)]
        self.is_h = [a['symbol'] == 'H' and not a['dummy'] for a in self.atoms]
        self.ring_bonds = self._ring_bonds()
        self.in_ring = [any(frozenset((i, j)) in self.ring_bonds for j in self.adj[i]) for i in range(self.n)]
        self.stereogenic = {i for i, a in enumerate(self.atoms) if a.get('chiral')}
        try:
            import stereochemistry
            potential = stereochemistry.potential_centers(sp['id'], sp['smiles_written'], relaxed=bool(sp.get('ts')))
            self.stereogenic.update(i for i, mp in enumerate(self.map) if '%s:%d' % (sp['id'], mp) in potential)
        except (LayoutError, ImportError, ValueError):
            pass

    def path(self, start, end):
        """Shortest atom path in bond order. Return an empty path across components."""
        previous, todo = {start: None}, collections.deque([start])
        while todo:
            i = todo.popleft()
            if i == end:
                path = []
                while i is not None:
                    path.append(i)
                    i = previous[i]
                return path[::-1]
            for j in self.adj[i]:
                if j not in previous:
                    previous[j] = i
                    todo.append(j)
        return []

    def _ring_bonds(self):
        ring = set()
        for e in self.order:
            a, b = tuple(e)
            seen, stack = {a}, [a]
            while stack:
                x = stack.pop()
                for y in self.adj[x]:
                    if frozenset((x, y)) == e or y in seen:
                        continue
                    seen.add(y)
                    stack.append(y)
            if b in seen:
                ring.add(e)
        return ring

    def nb_maps(self, m):
        return {self.map[j] for j in self.adj[self.idx[m]]}

    def is_linear(self, i):
        """A carbon or nitrogen sp center with two neighbors (two double bonds: O=C=O, C=C=O, allenes, azides; or a triple
        bond): its two bonds are 180 degrees apart.  (S=O=S-type centers such as SO2 are bent: not listed.)"""
        if self.atoms[i]['symbol'] not in ('C', 'N') or self.atoms[i]['dummy']:
            return False
        orders = [self.order[frozenset((i, j))] for j in self.adj[i]]
        return len(orders) == 2 and (any(o == 3 for o in orders) or sum(1 for o in orders if o == 2) == 2)

    def labeled(self, i):
        a = self.atoms[i]
        return (a['dummy'] or a['symbol'] != 'C' or a['map'] in self.sp['show'] or a['map'] in self.sp['label'] or self.n == 1
                or not self.adj[i] or self.is_linear(i) or len(self.adj[i]) == 1 and len(self.adj[self.adj[i][0]]) == 1
                and a['symbol'] == 'C' and self.atoms[self.adj[i][0]]['symbol'] == 'C')

    def subtree(self, i, parent):
        out, stack = [], [(i, parent)]
        while stack:
            x, p = stack.pop()
            out.append(x)
            stack.extend((y, x) for y in self.adj[x] if y != p and y not in out)
        return out

    def longest_path(self, nodes=None):
        nodes = [i for i in range(self.n) if not self.is_h[i]] if nodes is None else nodes
        if not nodes:
            nodes = list(range(self.n))
        allowed = set(nodes)

        def bfs(s):
            prev, far, q = {s: None}, s, collections.deque([s])
            while q:
                x = q.popleft()
                for y in sorted(self.adj[x]):
                    if y in allowed and y not in prev:
                        prev[y] = x
                        q.append(y)
            depth = {}
            for v in prev:
                d, w = 0, v
                while prev[w] is not None:
                    d, w = d + 1, prev[w]
                depth[v] = d
            far = max(depth, key=lambda v: (depth[v], -v))
            return far, prev, depth
        best = None
        for s in sorted(allowed):
            if len([y for y in self.adj[s] if y in allowed]) > 1:
                continue                                    # paths start at ends of the heavy-atom tree
            far, prev, depth = bfs(s)
            cand = (depth[far], -s, -far)
            if best is None or cand > best[0]:
                path, w = [], far
                while w is not None:
                    path.append(w)
                    w = prev[w]
                best = (cand, path[::-1])
        if best is None:
            return [min(allowed)]
        path = best[1]
        return path if path[0] <= path[-1] else path[::-1]

    def polymer_path(self):
        """Cached shortest heavy-atom path between polymer attachment dummy atoms (left -> right)."""
        poly = self.sp.get('polymer')
        if not poly:
            return self.longest_path()
        if hasattr(self, '_polymer_path_cache'):
            return list(self._polymer_path_cache)
        start, end = self.idx[poly['left']], self.idx[poly['right']]
        prev = {start: None}
        q = collections.deque([start])
        while q:
            x = q.popleft()
            if x == end:
                break
            for y in sorted(self.adj[x]):
                if not self.is_h[y] and y not in prev:
                    prev[y] = x
                    q.append(y)
        if end not in prev:
            raise LayoutError('%s: polymer attachment atoms %d and %d are not connected' % (self.sp['id'], poly['left'], poly['right']))
        path, w = [], end
        while w is not None:
            path.append(w)
            w = prev[w]
        if len(path) < 3:
            raise LayoutError('%s: polymer repeat unit between %d and %d has no interior atoms' % (self.sp['id'], poly['left'], poly['right']))
        self._polymer_path_cache = tuple(path[::-1])
        return list(self._polymer_path_cache)


def slot_dirs(fixed, k, side=1):
    """Directions for k more bonds on an atom whose other bonds point along `fixed` (degrees): the standard trigonal,
    four-bond and linear geometry.  May return more candidates than k (the caller chooses).  Two new bonds and none fixed
    (a water): bent, 120 degrees apart.  One fixed bond and three
    new ones: the four-bond layout, the first direction continuing the chain 120 degrees from the fixed bond (turning
    to `side`, +1 or -1) and the other two 60 degrees apart, each 90 degrees from its chain neighbor."""
    n = len(fixed) + k
    if k <= 0:
        return []
    if not fixed and k == 2:
        return [210.0, 330.0]                                # bent: two bonds on a lone atom (water) are 120 degrees apart
    if not fixed:
        return [(90.0 + 360.0 * j / max(k, 1) + (30.0 if k == 1 else 0)) % 360.0 for j in range(k)] if k > 1 else [0.0, 180.0, 90.0, 270.0]
    if len(fixed) == 1:
        f = fixed[0]
        if n == 2:
            return [(f + 120) % 360, (f - 120) % 360]
        if n == 3:
            return [(f + 120) % 360, (f - 120) % 360]
        if n == 4:
            return [(f + side * 120) % 360, (f + side * 210) % 360, (f + side * 270) % 360]
        return [(f + 360.0 * j / n) % 360 for j in range(1, n)]
    gs = sorted(gaps(fixed), key=lambda g: -g[1])
    big_start, big = gs[0]
    if len(fixed) == 2 and n == 4 and big >= 200:
        o = (big_start + big / 2.0) % 360.0                 # outer bisector of the chain angle: the four-bond layout
        return [(o - 30) % 360, (o + 30) % 360]
    if len(fixed) == 2 and n == 4:
        a, b = fixed
        return [(a + 90) % 360, (a - 90) % 360]
    if k == 1:
        return [(big_start + big / 2.0) % 360.0]
    return [(big_start + big * (j + 1) / (k + 1)) % 360.0 for j in range(k)]


def zigzag(mol, phase=1, cis=(), path=None):
    """Positions {atom index: (x, y)} of an acyclic species: main chain as a zigzag to the right from (0, 0).
    cis: chain bonds (frozensets of indices) whose chain neighbors must be cis (Z double bonds in the chain)."""
    path = mol.polymer_path() if path is None and mol.sp.get('polymer') else (mol.longest_path() if path is None else path)
    pos = {path[0]: (0.0, 0.0)}
    dirs = []
    d = 30.0 * phase
    if len(path) > 2 and all(mol.is_linear(path[k]) for k in range(1, len(path) - 1)):
        d = 0.0                                                # a straight chain (O=C=O, a nitrile) lies flat
    t = None
    for k in range(len(path) - 1):
        if k > 0 and not mol.is_linear(path[k]):               # an sp center goes straight on: no turn
            # the turn at chain atom k: opposite to the previous turn (zigzag), the same one across a cis bond (k-1, k)
            if t is None:
                t = -60.0 * phase
            elif frozenset((path[k - 1], path[k])) not in cis:
                t = -t
            d = (d + t) % 360.0
        dirs.append(d)
        pos[path[k + 1]] = add(pos[path[k]], vec(d))
    in_path = set(path)
    for k, i in enumerate(path):
        back = (dirs[k - 1] + 180.0) % 360.0 if k > 0 else None
        fwd = dirs[k] if k < len(dirs) else None
        fixed = [x for x in (back, fwd) if x is not None]
        kids = [j for j in mol.adj[i] if j not in in_path and j not in pos]
        _place_kids(mol, i, kids, fixed, pos, prefer_turn=None)
    return pos, path


def _place_kids(mol, i, kids, fixed, pos, prefer_turn=None):
    """Place the children `kids` of atom i (bonds of i already used point along `fixed`) and grow their subtrees."""
    if not kids:
        return
    heavy = sorted([j for j in kids if not mol.is_h[j]], key=lambda j: (-len(mol.subtree(j, i)), j))
    light = sorted(j for j in kids if mol.is_h[j])
    order = heavy + light

    def room(dg):
        p = add(pos[i], vec(dg))
        return min([dist(p, q) for j, q in pos.items() if j != i] or [9.0])
    cands = slot_dirs(fixed, len(order))
    if len(fixed) == 1 and len(order) == 1 and mol.is_linear(i):
        cands = [(fixed[0] + 180.0) % 360.0]                   # sp center: the other bond points straight on
    elif len(fixed) == 1 and len(order) == 3:
        # the four-bond layout turns either way: the side with more room (the first side when equal)
        other = slot_dirs(fixed, 3, -1)
        if round(min(room(dg) for dg in other), 3) > round(min(room(dg) for dg in cands), 3):
            cands = other
    if len(cands) > len(order):
        # choose the candidates farthest from what is already placed (then the first ones)
        cands = sorted(cands, key=lambda dg: -round(room(dg), 3))[:len(order)]
    for j, dg in zip(order, cands):
        pos[j] = add(pos[i], vec(dg))
        _grow(mol, j, i, dg, pos)


def _grow(mol, i, parent, d_in, pos):
    """Grow the subtree of i (placed, reached from parent along d_in) as a zigzag pointing away from the rest."""
    kids = [j for j in mol.adj[i] if j != parent and j not in pos]
    if not kids:
        return
    back = (d_in + 180.0) % 360.0
    heavy = sorted([j for j in kids if not mol.is_h[j]], key=lambda j: (-len(mol.subtree(j, i)), j))
    light = sorted(j for j in kids if mol.is_h[j])
    if heavy:
        # continuation of the chain: turn +-60 degrees to the side with more room
        opts = [(d_in + 60.0) % 360.0, (d_in - 60.0) % 360.0]
        if mol.is_linear(i):
            opts = [d_in % 360.0]                              # an sp center goes straight on

        def room(dg):
            p = add(pos[i], vec(dg))
            return min([dist(p, q) for j, q in pos.items() if j not in (i,)] or [9.0])
        cont = max(opts, key=lambda dg: (round(room(dg), 3), -opts.index(dg)))
        first = heavy[0]
        pos[first] = add(pos[i], vec(cont))
        rest = heavy[1:] + light
        _place_kids(mol, i, rest, [back, cont], pos)
        _grow(mol, first, i, cont, pos)
    else:
        _place_kids(mol, i, light, [back], pos)


def _rdkit():
    try:
        from rdkit import Chem
        from rdkit.Chem import rdDepictor
    except ImportError:
        raise LayoutError('the automatic layout needs RDKit (pip install rdkit); or give "xy" for every atom')
    return Chem, rdDepictor


def _rd_mol(mol, with_stereo_smiles=None):
    """RDKit molecule in the species' atom order (dummy atoms as *, explicit H atoms kept)."""
    Chem, _ = _rdkit()
    if with_stereo_smiles:
        ps = Chem.SmilesParserParams()
        ps.removeHs = False
        ps.sanitize = not mol.sp.get('ts')
        m = Chem.MolFromSmiles(with_stereo_smiles, ps)
        if m is not None and m.GetNumAtoms() == mol.n:
            if mol.sp.get('ts'):
                m.UpdatePropertyCache(strict=False)
                Chem.FastFindRings(m)
            # Kekule serialization can reorder atoms; coordinates and wedges must keep their atom-map correspondence.
            index = {a.GetAtomMapNum(): a.GetIdx() for a in m.GetAtoms()}
            if set(index) != set(mol.map):
                raise LayoutError('%s: atom maps changed while resolving the stereo SMILES' % mol.sp['id'])
            order = [index[mp] for mp in mol.map]
            return Chem.RenumberAtoms(m, order) if order != list(range(mol.n)) else m
    rw = Chem.RWMol()
    for a in mol.atoms:
        at = Chem.Atom(0 if a['dummy'] else a['symbol'])
        at.SetFormalCharge(int(a['charge']))
        at.SetIsotope(int(a.get('isotope') or 0))
        at.SetNumRadicalElectrons(int(a.get('radical') or 0))
        at.SetNoImplicit(True)
        at.SetNumExplicitHs(int(a['h'] or 0))
        rw.AddAtom(at)
    bt = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE, 1.5: Chem.BondType.AROMATIC}
    for e, o in mol.order.items():
        a, b = sorted(e)
        rw.AddBond(a, b, bt.get(o, Chem.BondType.SINGLE))
    m = rw.GetMol()
    m.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(m)
    return m


def ez_specified(mol):
    """[(a, na, b, nb, trans)] for each double bond whose E/Z the input SMILES specifies (atom indices of mol): na, a
    neighbor of a, and nb, one of b, stand on opposite sides of a=b when trans.  Read from the stereo atoms RDKit gives
    the SMILES, so it holds whatever the layout drew so far and however CIP ranks the neighbors."""
    if getattr(mol, 'ez', None) is None:
        mol.ez = []
        if '/' in mol.sp['smiles_written'] or '\\' in mol.sp['smiles_written']:
            Chem, _ = _rdkit()
            m = _rd_mol(mol, mol.sp['smiles_written'])
            if mol.sp.get('ts'):
                Chem.AssignStereochemistry(m, cleanIt=True, force=True)
            S = Chem.BondStereo
            trans = {S.STEREOE: True, S.STEREOTRANS: True, S.STEREOZ: False, S.STEREOCIS: False}
            for b in m.GetBonds():
                ref = list(b.GetStereoAtoms())
                if b.GetBondTypeAsDouble() == 2.0 and b.GetStereo() in trans and len(ref) == 2:
                    mol.ez.append((b.GetBeginAtomIdx(), ref[0], b.GetEndAtomIdx(), ref[1], trans[b.GetStereo()]))
    return mol.ez


def ez_wrong(mol, xy, maps=False):
    """The double bonds (frozensets of atom indices) of ez_specified that xy ({index: (x, y)}, or {map: (x, y)} with
    maps) does not draw as specified: a reference neighbor on the wrong side, or on the bond's line (a zero-length bond
    too)."""
    out = set()
    specified = ez_specified(mol)
    if maps and specified:
        xy = {mol.idx[m]: p for m, p in xy.items() if m in mol.idx}
    for a, na, b, nb, trans in specified:
        p = [xy.get(k) for k in (a, na, b, nb)]
        if any(q is None for q in p):
            continue
        (ax, ay), (nax, nay), (bx, by), (nbx, nby) = p
        s1 = (bx - ax) * (nay - ay) - (by - ay) * (nax - ax)
        s2 = (bx - ax) * (nby - ay) - (by - ay) * (nbx - ax)
        if (abs(s1) < EZ_LINE or abs(s2) < EZ_LINE or (s1 * s2 < 0) != trans
                or ambiguous_end(a, b, mol.adj[a], xy) or ambiguous_end(b, a, mol.adj[b], xy)):
            out.add(frozenset((a, b)))
    return out


def _text_sign(a):
    """Whether an atom writes its charge as superscript text whatever the input asks: a charge of two or more (Zn2+), or
    a charged radical."""
    q = int(a.get('charge') or 0)
    return bool(q) and not a.get('dummy') and (abs(q) >= 2 or bool(a.get('radical')))


def sign_seat(a, dirs):
    """How Octet seats the charge sign of atom a whose bonds point along dirs (degrees), as signSpot places it: 0 when
    a raised seat after or before the label is 30 degrees or more off every bond; 1 when both are taken and the sign
    goes out along the middle of the widest gap between the bonds (the one nearest the upper right among equal ones),
    which points above the horizontal; 2 when that middle points more than 15 degrees below it, where the sign reads
    as a subscript (Zn with 2+ at its lower right).  Octet also counts the far ink of the label in that last choice,
    so a 1 may still drop."""
    if not dirs:
        return 0
    size = 10.0 / 14.4                     # the label size against the bond, ACS
    cap = 0.716 * size
    q = int(a.get('charge') or 0)
    vx = sum(math.cos(math.radians(d)) for d in dirs)
    vy = sum(math.sin(math.radians(d)) for d in dirs)
    rtl = vx > 1e-6 and not abs(vy) > abs(vx) * math.tan(math.radians(70))
    sym, sign = a['symbol'], ('%d' % abs(q) if abs(q) > 1 else '') + ('+' if q > 0 else '-')
    first, whole, w = text_width(sym[0], 10.0), text_width(sym, 10.0), 0.75 * text_width(sign, 10.0)
    lo, hi = (first / 2.0 - whole, first / 2.0) if rtl else (-first / 2.0, -first / 2.0 + whole)
    up = -cap / 2.0 + 0.33 * size + 0.75 * cap / 2.0
    if any(all(adiff(seat, d) >= 30.0 for d in dirs) for seat in (ang(hi + w / 2.0, -up), ang(lo - w / 2.0, -up))):
        return 0
    ds = sorted(d % 360.0 for d in dirs)
    best = None
    for k, d in enumerate(ds):
        span = (ds[k + 1] if k + 1 < len(ds) else ds[0] + 360.0) - d
        mid = (d + span / 2.0) % 360.0
        key = (-round(span, 6), adiff(mid, 45.0))
        if best is None or key < best[0]:
            best = (key, mid)
    return 2 if math.sin(math.radians(best[1])) < -0.25 else 1


def _sign_seats(mol, pos):
    """The sum of sign_seat over the atoms of mol (pos: {index: (x, y)}, y down) that write their charge as text."""
    return sum(sign_seat(a, [ang(pos[j][0] - pos[i][0], pos[j][1] - pos[i][1]) for j in mol.adj[i] if j in pos])
               for i, a in enumerate(mol.atoms) if i in pos and mol.adj[i] and _text_sign(a))


def _fold_defects(mol, xy):
    """Chain angles and overlapping bonds affected by folding a branch."""
    defects = shape_defects(mol, xy, ts=mol.sp.get('ts'), polymer=mol.sp.get('polymer'))
    return {(kind, m) for kind, m, _ in defects if kind in ('chain', 'overlap')}


def depict(sp, force_rdkit=False, chain=False):
    """Shape of one species in its own frame: {map: (x, y)} (bond length 1.0, y down) and the main chain (maps).  chain:
    an open chain drawn as a zigzag even with a hydrogen bond inside it (Layout.fit_intra_hbonds)."""
    if sp.get('open_contacts'):
        # Omit only the temporary ring closure used to seed coordinates.
        # Layout.fit_intra_hbonds still fits all requested contacts.
        sp = dict(sp, intra_hbonds=[])
    mol = Mol(sp)
    if mol.n == 1:
        return {mol.map[0]: (0.0, 0.0)}, [mol.map[0]]
    intra = [(mol.idx[a], mol.idx[b]) for a, b in sp.get('intra_hbonds') or [] if a in mol.idx and b in mol.idx]
    ring_atoms = {i for e in mol.ring_bonds for i in e}
    poly_pendant_rings = bool(sp.get('polymer') and mol.ring_bonds and not intra
                              and not any(i in ring_atoms for i in mol.polymer_path()))
    # A zigzag spans one component. Keep all fragments when the input holds
    # a salt together, also when retrying without a stand-in hydrogen bond.
    if '.' not in sp['smiles'] and (not mol.ring_bonds or poly_pendant_rings) and (not intra or chain):
        want = ez_specified(mol)
        signed = any(_text_sign(a) and mol.adj[i] for i, a in enumerate(mol.atoms))
        best = None
        for phase in (1, -1):
            cis = set()
            for _ in range(4):
                pos, path = zigzag(mol, phase, cis)
                if not want:
                    break
                wrong = ez_wrong(mol, pos)
                if not wrong:
                    break
                for e in wrong:
                    a, b = tuple(e)
                    if a in path and b in path:
                        cis ^= {e}
            score = sum(pos[j][1] for i in path for j in mol.adj[i] if j not in path and not mol.is_h[j])
            if signed:              # the way round that leaves a charge sign its raised seat, as iupac_positions sets it
                score += 1000.0 * _sign_seats(mol, iupac_positions(mol, pos))
            if best is None or score < best[0] - 1e-6:
                best = (score, pos, path)
        _, pos, path = best
        if poly_pendant_rings:
            # Replace any ring-containing pendant subtree with RDKit CoordGen's ring geometry aligned to its attachment bond.
            Chem, rdDepictor = _rdkit()
            m = _rd_mol(mol, sp['smiles_written'])
            rdDepictor.SetPreferCoordGen(True)
            rdDepictor.Compute2DCoords(m)
            conf = m.GetConformer()
            raw = {i: (conf.GetAtomPosition(i).x, -conf.GetAtomPosition(i).y) for i in range(mol.n)}
            lens = sorted(dist(raw[a], raw[b]) for a, b in (tuple(e) for e in mol.order))
            s = lens[len(lens) // 2] or 1.0
            raw = {i: (x / s, y / s) for i, (x, y) in raw.items()}
            in_path = set(path)
            for p_idx in path:
                for root_idx in mol.adj[p_idx]:
                    if root_idx in in_path or mol.is_h[root_idx]:
                        continue
                    sub = mol.subtree(root_idx, p_idx)
                    if not (set(sub) & ring_atoms):
                        continue
                    v_want = (pos[root_idx][0] - pos[p_idx][0], pos[root_idx][1] - pos[p_idx][1])
                    v_raw = (raw[root_idx][0] - raw[p_idx][0], raw[root_idx][1] - raw[p_idx][1])
                    if math.hypot(*v_want) > 1e-6 and math.hypot(*v_raw) > 1e-6:
                        delta = ang(*v_want) - ang(*v_raw)
                        sub_rot = transform({k: (raw[k][0] - raw[p_idx][0], raw[k][1] - raw[p_idx][1]) for k in sub}, delta)
                        for k, q in sub_rot.items():
                            pos[k] = (pos[p_idx][0] + q[0], pos[p_idx][1] + q[1])
        pos = iupac_positions(mol, pos)
        return {mol.map[i]: p for i, p in pos.items()}, [mol.map[i] for i in path]
    # rings: RDKit CoordGen, turned so that the longest chain runs to the right, heavy branches up
    Chem, rdDepictor = _rdkit()
    m = _rd_mol(mol, sp['smiles_written'])
    if intra:
        # a hydrogen bond inside the species is two bonds through a stand-in atom while the 2D shape is made: the H faces
        # its acceptor across the ring they close, about the dotted-bond span apart
        rw = Chem.RWMol(m)
        for a, b in intra:
            x = rw.AddAtom(Chem.Atom(0))
            rw.AddBond(a, x, Chem.BondType.SINGLE)
            rw.AddBond(x, b, Chem.BondType.SINGLE)
        m = rw.GetMol()
        m.UpdatePropertyCache(strict=False)
        Chem.FastFindRings(m)
    rdDepictor.SetPreferCoordGen(True)
    if force_rdkit:
        rdDepictor.Compute2DCoords(m, forceRDKit=True)
    else:
        rdDepictor.Compute2DCoords(m)
    conf = m.GetConformer()
    raw = {i: (conf.GetAtomPosition(i).x, -conf.GetAtomPosition(i).y) for i in range(mol.n)}
    lens = sorted(dist(raw[a], raw[b]) for a, b in (tuple(e) for e in mol.order))
    s = (lens[len(lens) // 2] if lens else 1.0) or 1.0
    raw = {i: (x / s, y / s) for i, (x, y) in raw.items()}
    raw = transform(raw, lattice_turn(mol, raw, key=lambda i: i))     # on the 30-degree lattice before the turns below
    path = mol.polymer_path() if sp.get('polymer') else mol.longest_path()
    best = None
    for rot in range(0, 360, 30):
        for mirror in (False, True):
            p = transform(raw, rot, mirror)
            w = (p[path[-1]][0] - p[path[0]][0], p[path[-1]][1] - p[path[0]][1])
            tilt = adiff(ang(*w), 0.0) if math.hypot(*w) > 1e-6 else 0.0
            up = sum(p[j][1] for i in path for j in mol.adj[i] if j not in path and not mol.is_h[j])
            if sp.get('polymer'):
                # Polymer SRUs run left-to-right on the 30-degree lattice (keeping rings level).
                cand = (0 if w[0] > 0 else 1, round(tilt / 15.0), up, rot, mirror)
            else:
                cand = (_sign_seats(mol, p), round(tilt / 30.0), up, rot, mirror)
            if best is None or cand < best[0]:
                best = (cand, p)
    pos = best[1]
    if sp.get('polymer') and len(path) >= 4:
        in_path = set(path)
        l_idx, r_idx = path[0], path[-1]
        ring_indices = [k for k, i in enumerate(path) if i in ring_atoms]
        if ring_indices:
            # 1) Optimize acyclic inter-ring bridges (e.g. PEEK, Kapton) to keep multi-ring chains compact & horizontal.
            first_ring, last_ring = ring_indices[0], ring_indices[-1]
            for k in range(first_ring + 1, last_ring):
                prev_i, cur_i, nxt_i = path[k - 1], path[k], path[k + 1]
                if cur_i in ring_atoms or nxt_i in ring_atoms:
                    continue
                extra_heavy = [j for j in mol.adj[cur_i] if j not in in_path and not mol.is_h[j]]
                if extra_heavy:
                    continue
                tail = set(mol.subtree(nxt_i, cur_i))
                if cur_i in tail or l_idx in tail:
                    continue
                d_in = ang(pos[cur_i][0] - pos[prev_i][0], pos[cur_i][1] - pos[prev_i][1])
                old_d = ang(pos[nxt_i][0] - pos[cur_i][0], pos[nxt_i][1] - pos[cur_i][1])
                alt_d = (2.0 * d_in - old_d) % 360.0
                if adiff(alt_d, old_d) > 5.0:
                    cand_pos = dict(pos)
                    rot_tail = transform({t_i: (pos[t_i][0] - pos[cur_i][0], pos[t_i][1] - pos[cur_i][1]) for t_i in tail}, alt_d - old_d)
                    for t_i, q in rot_tail.items():
                        cand_pos[t_i] = (pos[cur_i][0] + q[0], pos[cur_i][1] + q[1])
                    # Check clash-free and improves horizontal alignment + vertical compactness.
                    rest = [u for u in range(mol.n) if u not in tail and not mol.is_h[u]]
                    t_heavy = [u for u in tail if not mol.is_h[u]]
                    clash = any(dist(cand_pos[u], cand_pos[v]) < 0.65 for u in t_heavy for v in rest if v not in mol.adj[u])
                    def _env_score(pp):
                        ys = [pp[u][1] for u in range(mol.n) if not mol.is_h[u]]
                        return abs(pp[r_idx][1] - pp[l_idx][1]) * 2.0 + (max(ys) - min(ys)) + (10.0 if pp[r_idx][0] <= pp[l_idx][0] else 0.0)
                    if not clash and _env_score(cand_pos) < _env_score(pos) - 0.15:
                        pos = cand_pos
            # 2) Walk any acyclic right-hand backbone tail after the last ring strictly rightward on the 120-deg lattice.
            y_mid = sum(pos[path[k]][1] for k in ring_indices) / len(ring_indices)
            if last_ring + 2 < len(path):
                for k in range(last_ring + 2, len(path) - 1):
                    prev_i, cur_i, nxt_i = path[k - 1], path[k], path[k + 1]
                    if cur_i in ring_atoms or nxt_i in ring_atoms:
                        continue
                    extra_heavy = [j for j in mol.adj[cur_i] if j not in in_path and not mol.is_h[j]]
                    if extra_heavy:
                        continue
                    d_in = ang(pos[cur_i][0] - pos[prev_i][0], pos[cur_i][1] - pos[prev_i][1])
                    if mol.is_linear(cur_i):
                        best_d = d_in
                    else:
                        cands = [(d_in + 60.0) % 360.0, (d_in - 60.0) % 360.0]
                        def _score_dir(deg):
                            v = vec(deg)
                            ny = pos[cur_i][1] + v[1]
                            return (0 if v[0] > 0.1 else 1, round(abs(ny - y_mid), 3), -v[0])
                        best_d = min(cands, key=_score_dir)
                    old_d = ang(pos[nxt_i][0] - pos[cur_i][0], pos[nxt_i][1] - pos[cur_i][1])
                    if adiff(best_d, old_d) > 5.0:
                        tail = set(mol.subtree(nxt_i, cur_i))
                        if cur_i not in tail:
                            delta = best_d - old_d
                            rot_tail = transform({t_i: (pos[t_i][0] - pos[cur_i][0], pos[t_i][1] - pos[cur_i][1]) for t_i in tail}, delta)
                            for t_i, q in rot_tail.items():
                                pos[t_i] = (pos[cur_i][0] + q[0], pos[cur_i][1] + q[1])
            # 3) Rotate any long acyclic pendant chain on a ring (e.g. P3HT hexyl) via legal 120-deg turn at p_root
            #    keeping the incoming ring-to-p_root bond pinned so no acute angle is introduced.
            for r_i in ring_atoms:
                for p_root in mol.adj[r_i]:
                    if p_root in in_path or p_root in ring_atoms or mol.is_h[p_root]:
                        continue
                    sub = set(mol.subtree(p_root, r_i))
                    if r_i in sub or (sub & in_path) or len(sub) < 3:
                        continue
                    down_nbrs = [j for j in mol.adj[p_root] if j != r_i and not mol.is_h[j]]
                    if len(down_nbrs) != 1:
                        continue
                    p_next = down_nbrs[0]
                    xs = [pos[u][0] for u in sub]
                    overhang = max(0.0, pos[l_idx][0] - min(xs)) + max(0.0, max(xs) - pos[r_idx][0])
                    if overhang > 0.4:
                        d_in = ang(pos[p_root][0] - pos[r_i][0], pos[p_root][1] - pos[r_i][1])
                        old_d = ang(pos[p_next][0] - pos[p_root][0], pos[p_next][1] - pos[p_root][1])
                        down = sub - {p_root}
                        rest = [u for u in range(mol.n) if u not in down and not mol.is_h[u]]
                        best_cand = None
                        for cand_d in ((d_in + 60.0) % 360.0, (d_in - 60.0) % 360.0):
                            if adiff(cand_d, old_d) < 5.0:
                                continue
                            cand_pos = dict(pos)
                            rot_down = transform({u: (pos[u][0] - pos[p_root][0], pos[u][1] - pos[p_root][1]) for u in down}, cand_d - old_d)
                            for u, q in rot_down.items():
                                cand_pos[u] = (pos[p_root][0] + q[0], pos[p_root][1] + q[1])
                            clash = any(dist(cand_pos[u], cand_pos[v]) < 0.65 for u in down if not mol.is_h[u] for v in rest if v not in mol.adj[u])
                            if clash:
                                continue
                            cxs = [cand_pos[u][0] for u in sub]
                            c_over = max(0.0, cand_pos[l_idx][0] - min(cxs)) + max(0.0, max(cxs) - cand_pos[r_idx][0])
                            if c_over < overhang - 0.2 and (best_cand is None or c_over < best_cand[0]):
                                best_cand = (c_over, cand_pos)
                        if best_cand is not None:
                            pos = best_cand[1]
    pos = iupac_positions(mol, pos)
    if intra and ez_wrong(mol, pos):
        # the stand-in ring of a hydrogen bond holds a double bond the input gives the other way round: drawn as without
        # the hydrogen bond (Layout.fit_intra_hbonds then folds it toward the bond, keeping its E/Z)
        alt = depict(dict(sp, intra_hbonds=[]), force_rdkit)
        if len(ez_wrong(mol, alt[0], True)) < len(ez_wrong(mol, pos)):
            return alt
    x0, y0 = pos[0]
    return {mol.map[i]: (x - x0, y - y0) for i, (x, y) in pos.items()}, [mol.map[i] for i in path]


def iupac_positions(mol, positions, kept=(), crowded=None, blocked=None):
    """IUPAC GR-4: move acyclic branches rigidly; do not distort a ring to place a substituent.  kept: four-bond atoms
    carried over from the previous panel, left as they stand when their bonds already form the 60/60/120/120 layout with
    a terminal bond horizontal or vertical (what the four_bond check asks).  crowded: {index: (x, y)} -> how far the
    molecule's letters fall short of the letters check; a labeled chain atom on a ring atom turns away from its branched
    neighbour when that lowers it.  blocked: {index: (x, y)} -> how far the lanes of the curved
    arrows' heads into the molecule fall short of HEAD_ROOM; at the same letters, the two branches may then also stand
    120 degrees apart."""
    import stereochemistry
    pos = dict(positions)
    poly = mol.sp.get('polymer')
    poly_path = set(mol.polymer_path()) if poly else set()
    poly_ends = {mol.idx[poly['left']], mol.idx[poly['right']]} if poly else set()

    def direction(i, j):
        return ang(pos[j][0] - pos[i][0], pos[j][1] - pos[i][1])

    def move(i, j, degree):
        branch = mol.subtree(j, i)
        if i in branch or (poly_path and (set(branch) & poly_path)):
            return
        origin = pos[i]
        delta = degree - direction(i, j)
        rotated = transform({k: (pos[k][0] - origin[0], pos[k][1] - origin[1]) for k in branch}, delta)
        for k, q in rotated.items():
            pos[k] = add(origin, q)

    intra = [(mol.idx[a], mol.idx[b]) for a, b in mol.sp.get('intra_hbonds') or [] if a in mol.idx and b in mol.idx]
    for i in range(mol.n):
        nb = mol.adj[i]
        if mol.atoms[i]['map'] in mol.sp.get('geometry', {}):
            continue
        if len(nb) > 4 and not mol.in_ring[i] and not mol.atoms[i].get('chiral') and not mol.sp.get('geometry'):
            ordered = sorted(nb, key=lambda j: direction(i, j))
            best = None
            for reverse in (False, True):
                sequence = ordered[::-1] if reverse else ordered
                for shift in range(len(nb)):
                    at = {j: (90 + 360 * ((k + shift) % len(nb)) / len(nb)) % 360 for k, j in enumerate(sequence)}
                    cost = sum(adiff(direction(i, j), at[j]) ** 2 * len(mol.subtree(j, i)) for j in nb)
                    if best is None or cost < best[0]:
                        best = (cost, at)
            for j, degree in best[1].items():
                move(i, j, degree)
            continue
        if len(nb) != 4 or mol.in_ring[i]:
            continue
        if poly and i in poly_path and len([j for j in nb if j in poly_path]) == 2:
            # Keep the two polymer backbone bonds fixed; place the two pendant groups in the outer 60-degree V.
            chain = [j for j in nb if j in poly_path]
            pendants = [j for j in nb if j not in poly_path]
            d0, d1 = direction(i, chain[0]), direction(i, chain[1])
            outer = sorted(gaps(sorted([d0, d1])), key=lambda g: -g[1])[0]
            if outer[1] < 200.0:
                slots = [(d0 + 90.0) % 360.0, (d0 - 90.0) % 360.0]
            else:
                mid = (outer[0] + outer[1] / 2.0) % 360.0
                slots = [(mid - 30.0) % 360.0, (mid + 30.0) % 360.0]
            # Put the larger pendant on the slot with more horizontal room, or keep closer to current angle.
            c1 = sum(adiff(direction(i, p), s) ** 2 * len(mol.subtree(p, i)) for p, s in zip(pendants, slots))
            c2 = sum(adiff(direction(i, p), s) ** 2 * len(mol.subtree(p, i)) for p, s in zip(pendants, slots[::-1]))
            for p, s in zip(pendants, slots if c1 <= c2 else slots[::-1]):
                move(i, p, s)
            continue
        if poly and i not in poly_path:
            # Off-backbone 4-bond pendant (e.g. CF3 in PHFP): keep the bond back to the polymer backbone fixed.
            pinned = [j for j in nb if set(mol.subtree(j, i)) & poly_path]
            if len(pinned) == 1:
                p_nbr = pinned[0]
                d_pin = direction(i, p_nbr)
                others = [j for j in nb if j != p_nbr]
                slots = [(d_pin + 90.0) % 360.0, (d_pin + 180.0) % 360.0, (d_pin + 270.0) % 360.0]
                best_o = min(itertools.permutations(others),
                             key=lambda perm: sum(adiff(direction(i, o), s) ** 2 for o, s in zip(perm, slots)))
                for o, s in zip(best_o, slots):
                    move(i, o, s)
                continue
        stereo = i in mol.stereogenic
        terminal = [j for j in nb if len(mol.adj[j]) == 1 and j not in poly_ends]
        wide = [(mol.idx[a], mol.idx[b]) for m, a, b in mol.sp.get('wide_turns', ()) if m == mol.map[i]]
        if i in kept and not wide:
            ds = sorted(direction(i, j) for j in nb)
            spans = sorted((ds[(k + 1) % 4] - ds[k]) % 360 for k in range(4))
            if (max(abs(a - b) for a, b in zip(spans, (60, 60, 120, 120))) <= 2
                    and any(min(adiff(direction(i, j), a) for a in (0, 90, 180, 270)) <= 2 for j in terminal)):
                continue
        # a hydrogen bond inside the molecule whose ring runs through this atom (its H beyond one bond, its acceptor
        # beyond another): those two bonds stand next to each other, so that the other two point out of the ring and
        # its dotted line can pass clear of them
        ends = [[j for j in nb if k in mol.subtree(j, i)] for pair in intra if i not in pair for k in pair]
        closing = [(ends[k][0], ends[k + 1][0]) for k in range(0, len(ends), 2) if ends[k] and ends[k + 1] and ends[k] != ends[k + 1]]
        closing.extend((mol.idx[a], mol.idx[b]) for m, a, b in mol.sp.get('neighbor_bonds', ()) if m == mol.map[i])
        doubles = [j for j in nb if mol.order[frozenset((i, j))] == 2]
        square = not stereo and (len(terminal) == 4 or not terminal and all(len(mol.adj[j]) >= 3 for j in nb) or len(doubles) >= 2)
        small = len(terminal) in (1, 3) and not square and not (poly and len(nb) - len(terminal) == 2)
        pattern = [0, 90, 180, 270] if square else [0, 60, 180, 300] if small else [0, 60, 150, 270]
        best = None
        for rotation in range(0, 360, 30):
            if small and rotation % 90 and not wide:
                continue
            angles = [(rotation + a) % 360 for a in pattern]
            for perm in itertools.permutations(nb):
                at = dict(zip(perm, angles))
                if square and len(doubles) == 2 and adiff(at[doubles[0]], at[doubles[1]]) < 179:
                    continue
                # A short arrow can wrap around a hashed wedge in a 60 degree
                # sector. Try the 120 degree sector, retaining an axial H.
                if wide and any(adiff(at[a], at[b]) != 120 for a, b in wide):
                    continue
                if small and wide and not any(at[j] % 90 == 0 for j in terminal):
                    continue
                if small and not wide and perm[0] not in terminal:
                    continue
                # Two chain neighbors form 120 degrees; the two simple ends form 60 degrees.
                chain = [j for j in nb if j not in terminal]
                if not square and not small and len(chain) == 2 and (adiff(at[chain[0]], at[chain[1]]) != 120
                        or len(terminal) == 2 and adiff(at[terminal[0]], at[terminal[1]]) != 60):
                    continue
                cost = sum(adiff(direction(i, j), at[j]) ** 2 * len(mol.subtree(j, i)) for j in nb)
                around = sorted(nb, key=lambda j: at[j])
                cost += 1e9 * sum((around.index(a) - around.index(b)) % 4 == 2 for a, b in closing)
                if small and len(terminal) == 1:
                    # Preserve the side of a unique small group (often the
                    # reacting explicit H), choosing its nearest axial seat.
                    nearest_axis = round(direction(i, terminal[0]) / 90) * 90
                    cost += 200 * adiff(at[terminal[0]], nearest_axis) ** 2
                candidate, owner = {i: pos[i]}, {i: i}
                for j in nb:
                    branch = mol.subtree(j, i)
                    points = transform({k: (pos[k][0] - pos[i][0], pos[k][1] - pos[i][1]) for k in branch}, at[j] - direction(i, j))
                    for k, p in points.items():
                        candidate[k], owner[k] = add(pos[i], p), j
                for a, b in itertools.combinations(candidate, 2):
                    if owner[a] == owner[b] or b in mol.adj[a]:
                        continue
                    gap = .65 if mol.labeled(a) and mol.labeled(b) else .4
                    cost += 1e7 * max(0, gap - dist(candidate[a], candidate[b])) ** 2
                if best is None or cost < best[0]:
                    best = (cost, at)
        if best:
            for j, degree in best[1].items():
                move(i, j, degree)

    for i in range(mol.n):
        ring = [j for j in mol.adj[i] if frozenset((i, j)) in mol.ring_bonds]
        exo = [j for j in mol.adj[i] if j not in ring]
        if len(ring) == 3 and len(exo) == 1 and len(mol.adj[exo[0]]) == 1:
            fused, bridged = stereochemistry.ring_junctions(mol.sp['id'], mol.sp['smiles_written'], relaxed=bool(mol.sp.get('ts')))
            ref = '%s:%d' % (mol.sp['id'], mol.map[i])
            for edge in fused:
                if ref not in edge or ref in bridged:
                    continue
                far = next(r for r in edge if r != ref)
                j = mol.idx[int(far.rsplit(':', 1)[1])]
                degree = direction(i, j)
                if min(adiff(degree, a) for a in (90, 270)) <= 2:
                    move(i, exo[0], degree + 180)
        if len(ring) != 2 or len(exo) not in (1, 2):
            continue
        import spec_data as specutil
        concave = len(exo) == 1 and specutil.concave_vertex(i, ring, mol.adj, pos.__getitem__)
        start, size = (min if concave else max)(gaps([direction(i, j) for j in ring]), key=lambda g: g[1])
        bisector = (start + size / 2) % 360
        snap = round(bisector / 30) * 30 % 360
        if adiff(snap, bisector) <= 5:
            bisector = snap
        if len(exo) == 1:
            move(i, exo[0], bisector)
            continue
        sizes = {j: len(mol.subtree(j, i)) for j in exo}
        # Ring size from the shortest ring path between the two ring neighbors.
        queue, seen, ring_size = collections.deque([(ring[0], 2)]), {i, ring[0]}, None
        while queue:
            j, length = queue.popleft()
            if j == ring[1]:
                ring_size = length
                break
            for k in mol.adj[j]:
                if k not in seen and frozenset((j, k)) in mol.ring_bonds:
                    seen.add(k)
                    queue.append((k, length + 1))
        if ring_size == 6 and min(sizes.values()) == 1 and max(sizes.values()) > 1:
            large = max(exo, key=lambda j: sizes[j])
            small = next(j for j in exo if j != large)
            move(i, large, bisector)
            choices = [(bisector - size / 4) % 360, (bisector + size / 4) % 360]
            def room(degree):
                p = add(pos[i], vec(degree))
                return min([dist(p, q) for k, q in pos.items() if k not in (i, small)] or [9])
            degree = max(choices, key=lambda d: (round(room(d), 3), math.cos(math.radians(d)), math.sin(math.radians(d))))
            axis = round(degree / 90) * 90 % 360
            move(i, small, axis if adiff(axis, degree) <= 5 else degree)
        else:
            spread = size / 3 if all(len(mol.adj[j]) >= 3 for j in exo) else 60
            options = [(bisector - spread / 2, bisector + spread / 2), (bisector + spread / 2, bisector - spread / 2)]
            angles = list(min(options, key=lambda ds: sum(adiff(direction(i, j), d) for j, d in zip(exo, ds))))
            if spread == 60:
                # a labeled end atom (NH3+) beside a branched group (CO2-): its label would meet the group's labels,
                # so it turns 30 degrees away (legibility first, GR-4.2.3)
                turned, wide = list(angles), None
                for k, j in enumerate(exo):
                    if mol.labeled(j) and len(mol.adj[j]) in (1, 2) and len(mol.adj[exo[1 - k]]) >= 3:
                        away = 1 if (turned[k] - turned[1 - k]) % 360 < 180 else -1
                        turned[k] = (turned[k] + 30 * away) % 360
                        wide = list(turned)
                        wide[1 - k] = (wide[1 - k] - 30 * away) % 360
                        if len(mol.adj[j]) == 1:
                            angles[k] = turned[k]
                if turned != angles and crowded is not None:
                    # a labeled chain atom (an imine NH) turns only when the 60-degree fan leaves letters too close
                    def scored(option):
                        for j, degree in zip(exo, option):
                            move(i, j, degree)
                        return crowded(pos), blocked(pos) if blocked is not None else 0.0
                    fan, turn = scored(angles), scored(turned)
                    chosen = (turn, turned) if turn[0] < fan[0] - 1e-9 else (fan, angles)
                    if wide is not None and blocked is not None and chosen[0][1] > 1e-9:
                        # the branched neighbour turns 30 degrees away too (120 degrees apart, as a hand drawing often
                        # stands) when that clears a curved arrow's head lane the chosen layout leaves crowded, with no
                        # more letter shortfall
                        spread_out = scored(wide)
                        if spread_out[0] <= chosen[0][0] + 1e-9 and spread_out[1] < chosen[0][1] - 1e-9:
                            chosen = (spread_out, wide)
                    angles = chosen[1]
            for j, degree in zip(exo, angles):
                move(i, j, degree)
    # A forced exterior bisector can expose an old folded branch. Reflect whole
    # acyclic branches about their root bond to clear it without changing angles.
    def clutter(points):
        score = 0.0
        for a, b in itertools.combinations(range(mol.n), 2):
            if b in mol.adj[a]:
                continue
            gap = .65 if mol.labeled(a) and mol.labeled(b) else .4
            score += max(0, gap - dist(points[a], points[b])) ** 2
        for i in range(mol.n):
            if not mol.labeled(i):
                continue
            p = points[i]
            for edge in mol.order:
                a, b = tuple(edge)
                if i in edge:
                    continue
                q, r = points[a], points[b]
                dx, dy = r[0] - q[0], r[1] - q[1]
                t = max(0, min(1, ((p[0] - q[0]) * dx + (p[1] - q[1]) * dy) / (dx * dx + dy * dy or 1)))
                score += max(0, .3 - dist(p, (q[0] + t * dx, q[1] + t * dy))) ** 2
        return score
    for _ in range(3):
        current, best = clutter(pos), None
        if current < 1e-9:
            break
        for edge in mol.order:
            if edge in mol.ring_bonds:
                continue
            a, b = tuple(edge)
            if mol.order[edge] == 2 and len(mol.adj[a]) > 1 and len(mol.adj[b]) > 1:
                continue        # a reflection about a double bond with groups at both ends turns its E into Z
            for root, child in ((a, b), (b, a)):
                side = mol.subtree(child, root)
                if len(side) < 2 or len(side) > mol.n / 2:
                    continue
                p, q = pos[root], pos[child]
                length = dist(p, q)
                ux, uy = (q[0] - p[0]) / length, (q[1] - p[1]) / length
                candidate = dict(pos)
                for k in side:
                    x, y = pos[k][0] - p[0], pos[k][1] - p[1]
                    projection = x * ux + y * uy
                    candidate[k] = (p[0] + 2 * projection * ux - x, p[1] + 2 * projection * uy - y)
                score = clutter(candidate)
                if score < current - 1e-9 and (best is None or score < best[0]):
                    best = (score, candidate)
        if best is None:
            break
        pos = best[1]
    # A temporary hydrogen-bond ring can push a terminal double bond between
    # the two arms of a chain. Set its direction after the arms have settled.
    if intra and not (kept or mol.sp.get('ts') or mol.sp.get('xy') or mol.sp.get('geometry')):
        for i, nb in enumerate(mol.adj):
            if len(nb) != 3 or mol.in_ring[i]:
                continue
            terminal = [j for j in nb if len(mol.adj[j]) == 1 and mol.order[frozenset((i, j))] == 2]
            if len(terminal) == 1 and any(abs(d - 120) > SHAPE_CHAIN_DEG for _, d in gaps([direction(i, j) for j in nb])):
                start, size = max(gaps([direction(i, j) for j in nb if j not in terminal]), key=lambda g: g[1])
                move(i, terminal[0], start + size / 2)
    return pos


def wedge_pairs(mol, xy):
    """Maps of the stereocenters with four bonds where two bonds that may carry the wedge and the hash (single, out of
    rings, to no other stereocenter: iupac_stereobonds) stand 60 degrees apart (10 either way).  xy: {map: (x, y)}."""
    out = set()
    for i in mol.stereogenic:
        nb = mol.adj[i]
        if len(nb) != 4 or mol.atoms[i]['map'] not in xy:
            continue
        p = xy[mol.atoms[i]['map']]
        simple = [ang(xy[mol.map[j]][0] - p[0], xy[mol.map[j]][1] - p[1]) for j in nb if j not in mol.stereogenic
                  and frozenset((i, j)) not in mol.ring_bonds and mol.order[frozenset((i, j))] == 1]
        if any(abs(adiff(a, b) - 60) <= 10 for a, b in itertools.combinations(simple, 2)):
            out.add(mol.atoms[i]['map'])
    return out


def _semicircle(nb, way, styles, center, mol):
    """One wedge or hash at the four-bond atom with map center (neighbor indices nb) in styles, and its three plain
    bonds within 180 degrees (check_rules.py stereo_display).  way: {neighbor index: direction}."""
    directed = [j for j in nb if styles.get(frozenset((center, mol.map[j])), ('plain', (None,)))[0] in ('wedge', 'hash')
                and styles[frozenset((center, mol.map[j]))][1][0] == center]
    if len(directed) != 1:
        return False
    plain = sorted(way[j] for j in nb if j not in directed)
    return max((plain[(k + 1) % 3] - plain[k]) % 360 for k in range(3)) >= 180 - 1


def iupac_stereobonds(mol, xy, styles):
    """Prefer adjacent wedge/hash pairs on four explicit neighbors; validate their CIP assignment.  A pair is also
    refused when it takes from a double bond the E/Z it reads without it (a hash on the only other bond of the N of
    C=N-C*: the drawing then gives that double bond no E or Z)."""
    import stereochemistry
    sid = mol.sp['id']
    (wanted, wanted_b), _, stubs = stereochemistry.expected(sid, mol.sp['smiles_written'], relaxed=bool(mol.sp.get('ts')))
    refs = {i: '%s:%d' % (sid, mol.map[i]) for i in range(mol.n)}
    atoms = {refs[i]: {'el': 'C' if a['dummy'] else a['symbol'], 'charge': a['charge'], 'h': a['h'],
                      'x': xy[mol.map[i]][0], 'y': xy[mol.map[i]][1]} for i, a in enumerate(mol.atoms)}

    def labels(candidate):
        edges = []
        for e, order in mol.order.items():
            i, j = sorted(e)
            st, (a, b) = candidate.get(frozenset((mol.map[i], mol.map[j])), ('plain', (mol.map[i], mol.map[j])))
            edges.append({'a': '%s:%d' % (sid, a), 'b': '%s:%d' % (sid, b), 'order': order, 'style': st})
        return stereochemistry.perceived(atoms, edges, stubs, relaxed=bool(mol.sp.get('ts')))

    result = dict(styles)
    try:
        plain_b = labels(result)[1]
    except (ValueError, RuntimeError):
        plain_b = {}
    keep_b = {pair: value for pair, value in wanted_b.items() if plain_b.get(pair) == value}
    for i, atom in enumerate(mol.atoms):
        if refs[i] not in wanted:
            continue
        nb = mol.adj[i]
        simple = [j for j in nb if j not in mol.stereogenic and frozenset((i, j)) not in mol.ring_bonds
                  and mol.order[frozenset((i, j))] == 1]
        choices = []
        small_ring_substituent = (mol.in_ring[i] and len(nb) == 4 and len(simple) == 2
                                 and sorted(len(mol.subtree(j, i)) for j in simple)[0] == 1
                                 and sorted(len(mol.subtree(j, i)) for j in simple)[1] > 1)
        if mol.in_ring[i] and len(simple) == 1:
            choices = [(simple[0],)]
        elif small_ring_substituent:
            choices = [(min(simple, key=lambda j: len(mol.subtree(j, i))),)]
        elif len(nb) == 4 and len(simple) >= 2:
            p = xy[atom['map']]
            way = {j: ang(xy[mol.map[j]][0] - p[0], xy[mol.map[j]][1] - p[1]) for j in nb}
            for apart in (60, 90):
                # a pair 90 degrees apart (acceptable) only where no pair stands 60 apart and a lone stereobond here
                # leaves three plain bonds in a semicircle, which check_rules.py stereo_display refuses
                if apart == 90 and (choices or mol.in_ring[i] or not _semicircle(nb, way, result, atom['map'], mol)):
                    break
                choices = [(a, b) for a, b in itertools.combinations(simple, 2) if abs(adiff(way[a], way[b]) - apart) <= 10]
        elif len(nb) == 3:
            # the implicit H must stay readable: a stereobond to a branched substituent leaves it ambiguous (the rule
            # stereo_display checks), so such a neighbor comes last; then the smallest substituent first
            rings = {k for k in range(mol.n) if mol.in_ring[k]}
            wide = lambda j: stereochemistry.wide_end(i, j, lambda x: mol.adj[x], lambda x: 'C' if mol.atoms[x]['dummy'] else mol.atoms[x]['symbol'], rings)
            choices = [(j,) for j in sorted(simple, key=lambda j: (wide(j), len(mol.subtree(j, i))))]
        for choice in choices:
            accepted = None
            for first in ('wedge', 'hash'):
                candidate = {e: v for e, v in result.items() if not (v[0] in ('wedge', 'hash') and v[1][0] == atom['map'])}
                for k, j in enumerate(choice):
                    candidate[frozenset((atom['map'], mol.map[j]))] = (first if k == 0 else 'hash' if first == 'wedge' else 'wedge', (atom['map'], mol.map[j]))
                try:
                    have, have_b = labels(candidate)
                except (ValueError, RuntimeError):
                    continue
                if have.get(refs[i]) == wanted[refs[i]] and all(have.get(r) == value for r, value in wanted.items()) \
                        and all(have_b.get(pair) == value for pair, value in keep_b.items()):
                    accepted = candidate
                    break
            if accepted is not None:
                result = accepted
                break
    return result


def skeleton_maps(mol, omol):
    """The maps whose atom has the same element and the same bonds (neighbor maps and orders) in both molecules: the
    part of a molecule that a reaction step leaves as it was."""
    bonds = lambda g, k: {(g.map[x], g.order[frozenset((k, x))]) for x in g.adj[k]}
    return [m for m in mol.map if m in omol.idx and mol.atoms[mol.idx[m]]['symbol'] == omol.atoms[omol.idx[m]]['symbol']
            and bonds(mol, mol.idx[m]) == bonds(omol, omol.idx[m])]


def orientation(old, new, mirror_ok=True):
    """How points old {key: (x, y)} stand against new (the same keys), up to a shift: (RMS left after the best turn,
    or mirror image and turn, when mirror_ok; that turn in degrees, 0-180; whether it is a mirror image; RMS as they
    stand).  Points almost on one line are never called mirrored."""
    ks = list(old)
    cx, cy = sum(old[k][0] for k in ks) / len(ks), sum(old[k][1] for k in ks) / len(ks)
    nx, ny = sum(new[k][0] for k in ks) / len(ks), sum(new[k][1] for k in ks) / len(ks)
    A = [(old[k][0] - cx, old[k][1] - cy) for k in ks]
    B = [(new[k][0] - nx, new[k][1] - ny) for k in ks]
    sa, sb = sum(x * x + y * y for x, y in A), sum(x * x + y * y for x, y in B)
    xx = sum(x * x for x, _ in A) - sum(y * y for _, y in A)
    xy2 = 2 * sum(x * y for x, y in A)
    flat = math.hypot(xx, xy2) > 0.9 * sa               # the spread across is under about a fifth of the length
    best = None
    for f in ((1, -1) if mirror_ok and not flat else (1,)):
        a = sum(p[0] * q[0] + f * p[1] * q[1] for p, q in zip(A, B))
        b = sum(p[0] * q[1] - f * p[1] * q[0] for p, q in zip(A, B))
        res = math.sqrt(max(0.0, sa + sb - 2 * math.hypot(a, b)) / len(ks))
        if best is None or res < best[0] - 1e-9:
            best = (res, abs(math.degrees(math.atan2(b, a))), f == -1)
    kept = math.sqrt(sum((p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 for p, q in zip(A, B)) / len(ks))
    return best + (kept,)


def six_rings(mol):
    """The six-membered rings of a molecule (tuples of atom indices in ring order)."""
    rings = {}
    for e in mol.ring_bonds:
        a, b = tuple(e)
        stack = [(b, (b,))]
        while stack:
            x, path = stack.pop()
            for y in mol.adj[x]:
                if y == a and len(path) == 5:
                    rings.setdefault(frozenset(path + (a,)), path + (a,))
                elif y != a and y not in path and len(path) < 5:
                    stack.append((y, path + (y,)))
    return list(rings.values())


def lattice_turn(mol, pos, key=None):
    """Degrees (within +-15, counterclockwise on the page) that put a molecule's bonds on the 30-degree lattice of
    standard drawings, so that its rings and chains run level or upright: the bonds of its most regular six-membered ring
    (a ring a reaction left undistorted) if it has one, else its bonds between heavy atoms.  pos is keyed by
    key(atom index), the atom's map by default."""
    key = key or (lambda i: mol.map[i])
    def phase(bonds):
        sx = sy = 0.0
        n = 0
        for i, j in bonds:
            a, b = pos.get(key(i)), pos.get(key(j))
            if a is None or b is None or dist(a, b) < 1e-6:
                continue
            t = math.radians(ang(b[0] - a[0], b[1] - a[1]) * 12)
            sx, sy, n = sx + math.cos(t), sy + math.sin(t), n + 1
        return (math.hypot(sx, sy) / n if n else 0.0), sx, sy
    def doubles(r):               # among equally regular rings, the one with more double bonds (an aromatic ring)
        return sum(1 for i, j in zip(r, r[1:] + r[:1]) if float(mol.order[frozenset((i, j))]) > 1)
    rings = [(round(ph[0], 2), doubles(r), ph) for r in six_rings(mol) for ph in [phase(list(zip(r, r[1:] + r[:1])))]]
    best = max(rings, key=lambda x: x[:2])[2] if rings else phase([tuple(e) for e in mol.order if not any(mol.is_h[k] for k in e)])
    if best[0] < 1e-6:
        return 0.0
    turn = -math.degrees(math.atan2(best[2], best[1])) / 12
    return turn if abs(turn) > 0.5 else 0.0


def straighten(mol, pos, key=None):
    """pos turned about its middle onto the 30-degree lattice (lattice_turn)."""
    turn = lattice_turn(mol, pos, key)
    if not turn or not pos:
        return pos
    cx, cy = sum(x for x, _ in pos.values()) / len(pos), sum(y for _, y in pos.values()) / len(pos)
    out = transform({k: (x - cx, y - cy) for k, (x, y) in pos.items()}, turn)
    return {k: (x + cx, y + cy) for k, (x, y) in out.items()}


# ------------------------------------------------------------------------------------------ the figure


def fold_path(mol, xy, hand, path, score, rigid_double=False, depth=0, stiff=(), penalty=None):
    """Layout.fold_chain on the coordinates xy ({map: (x, y)}) of molecule mol; hand: maps that do not move; stiff:
    atom indices nothing pivots at. The search may pass through a fold that reverses an E/Z bond or crowds two
    bonds at a pivot, but cannot keep it even if it brings the contact closer."""
    acc = path[-1]
    wrong = ez_wrong(mol, xy, True)
    existing = _fold_defects(mol, xy)
    def kept(cand):
        return ez_wrong(mol, cand, True) <= wrong and _fold_defects(mol, cand) <= existing
    def reflect(xy, idxs, p, q):
        (px, py), (qx, qy) = xy[mol.map[p]], xy[mol.map[q]]
        ux, uy = qx - px, qy - py
        n2 = ux * ux + uy * uy or 1.0
        out = dict(xy)
        for k in idxs:
            x, y = xy[mol.map[k]]
            t = ((x - px) * ux + (y - py) * uy) / n2
            out[mol.map[k]] = (2 * (px + t * ux) - x, 2 * (py + t * uy) - y)
        return out
    def turn(xy, idxs, r, deg):
        c = xy[mol.map[r]]
        out = dict(xy)
        moved = transform({mol.map[k]: (xy[mol.map[k]][0] - c[0], xy[mol.map[k]][1] - c[1]) for k in idxs}, deg)
        out.update({m: (c[0] + x, c[1] + y) for m, (x, y) in moved.items()})
        return out
    def fixed(e):
        return e in mol.ring_bonds or rigid_double and mol.order.get(e, 1) >= 2
    @functools.lru_cache(None)
    def movable(k):
        r, toward, back = path[k], path[k - 1], path[k + 1]
        if r in stiff or fixed(frozenset((r, back))):
            return None
        beyond = [i for i in mol.subtree(r, back) if i != r]
        if acc in beyond:
            return None
        branch = mol.subtree(toward, r)
        if acc in branch or fixed(frozenset((r, toward))):
            branch = ()
        return r, back, beyond, branch
    def changes(xy, k):
        move = movable(k)
        if not move:
            return []
        r, back, beyond, branch = move
        cands = [reflect(xy, beyond, r, back)]
        if branch:
            cands += [reflect(xy, branch, r, back), turn(xy, branch, r, 120), turn(xy, branch, r, -120)]
        return cands
    def cost(cand, limit):
        # Letter and bond penalties are nonnegative. A fold that already
        # loses on geometry can still lead to a better fold at the next depth.
        base = score(cand)
        return base + penalty(cand) if penalty and base < limit else base
    xy = dict(xy)
    best = start = cost(xy, math.inf)
    level, seen = [xy], set()
    for _ in range(depth):
        nxt = []
        for here in level:
            for k in range(1, len(path) - 1):
                for cand in changes(here, k):
                    key = tuple(sorted((m, round(q[0], 3), round(q[1], 3)) for m, q in cand.items()))
                    if key in seen or any(dist(cand[m], here[m]) > 1e-6 for m in hand):
                        continue
                    seen.add(key)
                    nxt.append(cand)
                    s_ = cost(cand, best)
                    if s_ < best - 1e-6 and kept(cand):
                        best, xy = s_, cand
        level = nxt
    for _ in range(4):
        improved = False
        for k in range(1, len(path) - 1):
            for cand in changes(xy, k):
                if any(dist(cand[m], xy[m]) > 1e-6 for m in hand):
                    continue
                s_ = cost(cand, best)
                if s_ < best - 1e-6 and kept(cand):
                    best, xy, improved = s_, cand, True
        if not improved:
            break
    return xy if best < start - 1e-6 else None
