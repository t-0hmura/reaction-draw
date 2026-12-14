#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Automatic 2D layout of a format-2 spec: atom positions of every species, panels in rows, titles, reaction arrows,
texts and boxes.  Used by specutil.resolve(); needs RDKit for stereo and for species with rings.

Units are bond lengths (1.0 = 14.4 pt in ACS style); x grows to the right and y DOWN.  Angles are as seen on the page:
degrees counterclockwise from the right (90 = up).  The rules applied are listed under "Layout" in the repository's docs/backend.md.
"""
import collections
import functools
import itertools
import math
import re

import numpy as np

CONTACT_BASE = 1.3          # distance between the two atoms of a contact (bond lengths), +0.2 per labeled atom
FISHHOOK_ROOM = 1.0         # more between two species a fishhook joins: its tail sits on a dot, and its half head meets the other fishhook's tip there
HBOND_WEIGHT = 1.5          # weight of a hydrogen-bond contact (contacts)
ARROW_GAP = 0.75            # space between a reaction arrow and the drawings on either side
ARROW_MIN = 3.0             # shortest reaction arrow
PANEL_GAP = 2.0             # space between two panels that no arrow joins
ROW_GAP = 1.2               # space between rows
TITLE_GAP = 0.8             # from the lowest drawing of a row to the middle of its titles (about 7.5 pt of white above them)
TITLE_SEP = 0.7             # least space between the titles of two neighboring panels of a row (about 10 pt)
ROW_WIDTH_PT = 504.0        # the ACS double column (7 in, draw_figure.ACS_COLUMNS_PT): without "rows" in the input,
                            # panels wrap to fit, preferring two or more panels per row
SPECIES_GAP = 0.5           # white space kept between two species of a panel (bond lengths; check_rules.det_species_gap)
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

# Arial (= Helvetica, Liberation Sans) advance widths per 1000 em, ASCII
_ARIAL = dict(zip(' !"#$%&\'()*+,-./', (278, 278, 355, 556, 556, 889, 667, 191, 333, 333, 389, 584, 278, 333, 278, 278)))
_ARIAL.update({c: 556 for c in '0123456789'})
_ARIAL.update(dict(zip(':;<=>?@', (278, 278, 584, 584, 584, 556, 1015))))
_ARIAL.update(dict(zip('ABCDEFGHIJKLMNOPQRSTUVWXYZ', (667, 667, 722, 722, 667, 611, 778, 722, 278, 500, 667, 556, 833, 722, 778,
                                                     667, 778, 722, 667, 611, 722, 667, 944, 667, 667, 611))))
_ARIAL.update(dict(zip('[\\]^_`', (278, 278, 278, 469, 556, 333))))
_ARIAL.update(dict(zip('abcdefghijklmnopqrstuvwxyz', (556, 556, 500, 556, 556, 278, 556, 556, 222, 222, 500, 222, 833, 556, 556,
                                                     556, 556, 333, 500, 278, 556, 500, 722, 500, 500, 500))))
_ARIAL.update({'{': 334, '|': 260, '}': 334, '~': 584, '′': 191, '″': 382, '−': 584, '–': 556})


class LayoutError(ValueError):
    """The spec cannot be laid out; the message says why."""


# ------------------------------------------------------------------------------------------ geometry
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
    from specutil import plain_text as plain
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


def _box_gap(a, b):
    """Signed gap between two boxes (x1, y1, x2, y2): > 0 apart, < 0 overlapping (as check_rules.box_gap)."""
    dx = max(a[0] - b[2], b[0] - a[2])
    dy = max(a[1] - b[3], b[1] - a[3])
    if dx >= 0 or dy >= 0:
        return math.hypot(max(dx, 0.0), max(dy, 0.0))
    return max(dx, dy)


def text_width(text, size_pt, bond_pt=14.4):
    """Width of a plain text in Arial at size_pt, in bond lengths (digits after a letter in a label count as subscripts)."""
    return sum(_ARIAL.get(ch, 556) for ch in text) / 1000.0 * size_pt / bond_pt


def label_width(text, size_pt=10.0, bond_pt=14.4):
    w = 0.0
    for k, ch in enumerate(text):
        small = ch.isdigit() and k > 0 and text[k - 1].isalpha() or (ch.isdigit() and k > 0 and text[k - 1].isdigit())
        w += _ARIAL.get(ch, 556) / 1000.0 * size_pt * (0.75 if small else 1.0)
    return w / bond_pt


@functools.lru_cache(maxsize=4096)
def _label_metrics(text, size_pt, bond_pt):
    """(plain text, width, width of its first letter, whether a subscript digit follows a letter) of a label text, for
    label_box: they depend on the text alone, and the layout asks for the boxes of the same labels at many places."""
    import specutil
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


def _cip_double_bonds(m):
    from rdkit.Chem import rdCIPLabeler
    try:
        rdCIPLabeler.AssignCIPLabels(m)
    except Exception:
        return {}
    out = {}
    for b in m.GetBonds():
        if b.HasProp('_CIPCode') and b.GetBondTypeAsDouble() == 2.0:
            out[frozenset((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))] = b.GetProp('_CIPCode')
    return out


def _stereo_wanted(mol):
    if '/' not in mol.sp['smiles_written'] and '\\' not in mol.sp['smiles_written']:
        return {}
    m = _rd_mol(mol, mol.sp['smiles_written'])
    return _cip_double_bonds(m)


def _stereo_drawn(mol, pos):
    Chem, _ = _rdkit()
    m = Chem.Mol(_rd_mol(mol))
    try:
        Chem.SanitizeMol(m, Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES)
    except Exception:
        pass
    conf = Chem.Conformer(mol.n)
    conf.Set3D(False)
    for i, (x, y) in pos.items():
        conf.SetAtomPosition(i, (x, -y, 0.0))
    m.AddConformer(conf, assignId=True)
    Chem.DetectBondStereochemistry(m)
    Chem.AssignStereochemistry(m, cleanIt=True, force=True)
    return _cip_double_bonds(m)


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
    for a, na, b, nb, trans in ez_specified(mol):
        p = [xy.get(mol.map[k] if maps else k) for k in (a, na, b, nb)]
        if any(q is None for q in p):
            continue
        (ax, ay), (nax, nay), (bx, by), (nbx, nby) = p
        s1 = (bx - ax) * (nay - ay) - (by - ay) * (nax - ax)
        s2 = (bx - ax) * (nby - ay) - (by - ay) * (nbx - ax)
        if abs(s1) < EZ_LINE or abs(s2) < EZ_LINE or (s1 * s2 < 0) != trans:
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


def depict(sp, force_rdkit=False, chain=False):
    """Shape of one species in its own frame: {map: (x, y)} (bond length 1.0, y down) and the main chain (maps).  chain:
    an open chain drawn as a zigzag even with a hydrogen bond inside it (Layout.fit_intra_hbonds)."""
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
        want = _stereo_wanted(mol)
        signed = any(_text_sign(a) and mol.adj[i] for i, a in enumerate(mol.atoms))
        best = None
        for phase in (1, -1):
            cis = set()
            for _ in range(4):
                pos, path = zigzag(mol, phase, cis)
                if not want:
                    break
                got = _stereo_drawn(mol, pos)
                wrong = [e for e, c in want.items() if got.get(e) not in (None, c)]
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
        if i in kept:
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
        doubles = [j for j in nb if mol.order[frozenset((i, j))] == 2]
        square = not stereo and (len(terminal) == 4 or not terminal and all(len(mol.adj[j]) >= 3 for j in nb) or len(doubles) >= 2)
        small = len(terminal) in (1, 3) and not square and not (poly and len(nb) - len(terminal) == 2)
        pattern = [0, 90, 180, 270] if square else [0, 60, 180, 300] if small else [0, 60, 150, 270]
        best = None
        for rotation in range(0, 360, 30):
            if small and rotation % 90:
                continue
            angles = [(rotation + a) % 360 for a in pattern]
            for perm in itertools.permutations(nb):
                at = dict(zip(perm, angles))
                if square and len(doubles) == 2 and adiff(at[doubles[0]], at[doubles[1]]) < 179:
                    continue
                if small and perm[0] not in terminal:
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
        import specutil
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
            for a, b in itertools.combinations(simple, 2):
                pa, pb, p = xy[mol.map[a]], xy[mol.map[b]], xy[atom['map']]
                separation = adiff(ang(pa[0] - p[0], pa[1] - p[1]), ang(pb[0] - p[0], pb[1] - p[1]))
                if abs(separation - 60) <= 10:
                    choices.append((a, b))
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


def transform(pos, rot=0.0, mirror=False, flip=None):
    """Turn a {key: (x, y)} shape by rot degrees (counterclockwise on the page) after mirroring it up-down (mirror)
    and/or applying flip ('x' left-right, 'y' up-down, 'xy')."""
    c, s = math.cos(math.radians(rot)), math.sin(math.radians(rot))
    out = {}
    for k, (x, y) in pos.items():
        if flip and 'x' in flip:
            x = -x
        if flip and 'y' in flip:
            y = -y
        if mirror:
            y = -y
        # rotation on the page (y down): x' = x c + y s, y' = -x s + y c
        out[k] = (x * c + y * s, -x * s + y * c)
    return out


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
_ORIENT_CHOICE = collections.OrderedDict()     # input -> the ways the search chose (Layout.run)


def fold_path(mol, xy, hand, path, score, rigid_double=False, depth=0, stiff=(), penalty=None):
    """Layout.fold_chain on the coordinates xy ({map: (x, y)}) of molecule mol; hand: maps that do not move; stiff:
    atom indices nothing pivots at.  A fold that draws an E/Z the input specifies the other way round where xy draws it
    as specified (ez_wrong) is not kept, however it scores; the search still passes through it."""
    acc = path[-1]
    wrong = ez_wrong(mol, xy, True)
    kept = lambda cand: ez_wrong(mol, cand, True) <= wrong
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
    def changes(xy, k):
        r, toward, back = path[k], path[k - 1], path[k + 1]
        if r in stiff:
            return []
        beyond = [i for i in mol.subtree(r, back) if i != r]
        if acc in beyond or fixed(frozenset((r, back))):
            return []
        branch = mol.subtree(toward, r)
        cands = [reflect(xy, beyond, r, back)]
        if acc not in branch and not fixed(frozenset((r, toward))):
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


def _spec_key(spec):
    """The input as the search reads it: its panels and molecules (hand coordinates and all), and the layout settings
    the drawing's retries change are left out on purpose (they keep the chosen ways)."""
    import hashlib
    return hashlib.sha1(repr((spec.get('name'), spec.get('drawing'), spec.get('style'), spec['panels'], sorted(
        (k, sorted((kk, repr(vv)) for kk, vv in v.items())) for k, v in spec['species_by_id'].items()))).encode()).hexdigest()


class Layout(object):
    def __init__(self, spec, orient=True, orient_off=(), whole=()):
        self.spec = spec
        self.style = spec['style']
        self.panels = spec['panels']
        self.pidx = {p['id']: k for k, p in enumerate(self.panels)}
        self.sp = dict(spec['species_by_id'])      # align_hand replaces entries of this copy, not of the spec
        self.orient = orient            # the same molecule kept the way round it stands in earlier panels ...
        self.orient_off = set(orient_off)   # ... except in these panels (run: where keeping it made the estimate worse)
        self.whole = set(whole)         # panels turned as one piece once placed (turn_whole), not molecule by molecule
        self.orient_used = False
        self.panel_est = {}             # panel -> settle's estimate where the molecules end (settle._whole, no orientation term)
        self.free_pairs = {}            # panel -> [(text index, left, right)]: free "+" texts drawn as plus pairs (arrange)
        self.text_over = {}             # (panel, text index) -> the text as align_hand turned its "xy" into "near"
        self.poly_frames = {}           # panel -> {index of a polymer frame in its boxes: SRU brackets (x1, y1, x2, y2)}
        self.unhanded = set()           # molecules whose hand coordinates align_hand set aside
        self.reshaped = set()           # molecules whose hand coordinates own_shape_if_better set aside
        self.deviant = set()            # molecules drawn turned against the earlier panels all the same (earlier skips them)
        self.mol = {sid: Mol(s) for sid, s in self.sp.items()}
        same = ['%s: atoms %d and %d are bonded but their "xy" are one point; give them places about one bond apart'
                % (sid, mol.map[i], mol.map[j]) for sid, mol in self.mol.items() for i, j in sorted(map(sorted, mol.order))
                if mol.map[i] in self.sp[sid]['xy'] and mol.map[j] in self.sp[sid]['xy']
                and dist(self.sp[sid]['xy'][mol.map[i]], self.sp[sid]['xy'][mol.map[j]]) < HAND_SAME_POINT]
        if same:                        # no bond direction to start from: an input error, before any is measured
            from specutil import SpecError
            raise SpecError(same)
        self.xy = {}                    # sid -> {map: (x, y)} in its panel's frame
        self.chain = {}                 # sid -> main chain maps
        self.kept_centers = {}          # sid -> four-bond atoms derive kept as they stood in the previous panel
        self.vacated = set()            # (panel, map): an atom whose former partner (a kept product) stepped aside for it
        self.shapes = {}                # key -> (shape, chain) of the first depiction
        self.notes = []
        self.contact_maps = collections.defaultdict(set)     # sid -> maps used as contact / arrow ends
        self.next_panel = {}
        for r in spec['reaction_arrows']:
            self.next_panel.setdefault(r['from'], r['to'])
        for k, p in enumerate(self.panels[:-1]):
            self.next_panel.setdefault(p['id'], self.panels[k + 1]['id'])
        self.prev_panel = {v: k for k, v in self.next_panel.items()}
        for p in self.panels:                     # atoms that face another molecule (they stay put when a bond is lengthened)
            for sa, ea, sb, eb, _ in self.contacts(p['id']):
                for sid, (m, m2) in ((sa, ea), (sb, eb)):
                    self.contact_maps[sid].add(m)
                    if m2 is not None:
                        self.contact_maps[sid].add(m2)
        self.moves = {sid: self._moves(sid) for sid in self.sp}

    # ---- basic shapes
    def shape(self, sid):
        sp = self.sp[sid]
        if sp['key'] not in self.shapes:
            self.shapes[sp['key']] = depict(sp)
        shape, chain = self.shapes[sp['key']]
        mol = self.mol[sid]
        if set(shape) != set(mol.idx):           # first depicted from another appearance: depict this one on its own
            shape, chain = depict(sp)
        return dict(shape), list(chain)

    def panel_points(self, pid, skip=None):
        """[(point, labeled)] of everything placed in a panel (atoms and points along bonds)."""
        pts = []
        for key in self.panels[self.pidx[pid]]['species']:
            sid = '%s.%s' % (pid, key)
            if sid == skip or sid not in self.xy:
                continue
            pts += self.points_of(sid, self.xy[sid])
        return pts

    def pair_sources(self, sid):
        """Maps of the atoms of sid that a curved arrow of its panel starts from: their pair or unpaired-electron dots."""
        return {ar['from']['atom'] for ar in self.panels[self.pidx[self.sp[sid]['panel']]]['arrows']
                if ar['from']['sid'] == sid and ar['from']['atom2'] is None}

    def ink(self, sid, xy, pads=False, skip=()):
        """What a species draws, for spacing: ([points along its bare bonds and at its bare vertices], [label boxes]).
        With pads, the box of an atom an arrow starts from grows by PAIR_PAD on every side: its dots go on a side chosen later."""
        mol = self.mol[sid]
        ex = self.expanded(sid, xy)
        src = self.pair_sources(sid) if pads else set()
        grow = lambda b: (b[0] - PAIR_PAD, b[1] - PAIR_PAD, b[2] + PAIR_PAD, b[3] + PAIR_PAD)
        labeled = [mol.labeled(i) for i in range(mol.n)]
        boxes = [grow(self.label_box(sid, mol.map[i], ex)) if mol.map[i] in src else self.label_box(sid, mol.map[i], ex)
                 for i in range(mol.n) if labeled[i] and mol.map[i] not in skip]
        boxes += [grow(self.label_box(sid, mol.map[i], ex)) for i in range(mol.n)
                  if not labeled[i] and mol.map[i] in src and mol.map[i] not in skip]
        pts = [ex[mol.map[i]] for i in range(mol.n) if not labeled[i] and mol.map[i] not in skip]
        for e in mol.order:
            a, b = (mol.map[i] for i in e)
            pts += [(ex[a][0] + t * (ex[b][0] - ex[a][0]), ex[a][1] + t * (ex[b][1] - ex[a][1])) for t in (0.25, 0.5, 0.75)]
        return pts + self.cut_waves(sid, ex, skip), boxes

    def cut_waves(self, sid, xy, skip=()):
        """Points along the wavy mark drawn across the bond at each cut atom of sid (CUT_WAVE either side of the atom):
        the ink the checks read there, which the atom's small box does not reach."""
        import specutil
        mol, out = self.mol[sid], []
        for i, a in enumerate(mol.atoms):
            if a['map'] in skip or not mol.adj[i] or specutil.atom_kind(self.sp[sid], a) != 'cut':
                continue
            p, q = xy[a['map']], xy[mol.map[mol.adj[i][0]]]
            d = dist(p, q)
            if d > 1e-9:
                n = ((p[1] - q[1]) / d, (q[0] - p[0]) / d)
                out += [(p[0] + s * n[0], p[1] + s * n[1]) for s in (-CUT_WAVE, -CUT_WAVE / 2, CUT_WAVE / 2, CUT_WAVE)]
        return out

    def panel_ink(self, pid, skip=None, pads=False, ends=None):
        """The ink of everything placed in a panel except species skip, with the hydrogen-bond lines between them.
        ends: {species: atoms} left out (the far ends of skip's hydrogen bonds)."""
        pts, boxes = [], []
        for key in self.panels[self.pidx[pid]]['species']:
            o = '%s.%s' % (pid, key)
            if o != skip and o in self.xy:
                p, b = self.ink(o, self.xy[o], pads, (ends or {}).get(o, ()))
                pts += p
                boxes += b
        return pts, boxes + self.hbond_line_boxes(pid, skip)

    def shortfall(self, sid, xy, other, pads=False, skip=(), gap=SPECIES_GAP):
        """Sum of squares of how much species sid at xy falls short of gap (SPECIES_GAP) from the ink other (panel_ink)."""
        g = gap
        pts, boxes = self.ink(sid, xy, pads, skip)
        if not pts and not boxes:        # a lone atom that is a hydrogen bond's end: nothing left to keep apart
            return 0.0
        xs = [p[0] for p in pts] + [b[0] for b in boxes] + [b[2] for b in boxes]
        ys = [p[1] for p in pts] + [b[1] for b in boxes] + [b[3] for b in boxes]
        lo_x, hi_x, lo_y, hi_y = min(xs) - g, max(xs) + g, min(ys) - g, max(ys) + g
        opts = [q for q in other[0] if lo_x <= q[0] <= hi_x and lo_y <= q[1] <= hi_y]
        oboxes = [c for c in other[1] if c[2] >= lo_x and c[0] <= hi_x and c[3] >= lo_y and c[1] <= hi_y]
        out = 0.0
        for p in pts:
            for q in opts:
                d = dist(p, q)
                if d < g:
                    out += (g - d) ** 2
            for c in oboxes:
                d = _box_gap((p[0], p[1], p[0], p[1]), c)
                if d < g:
                    out += (g - d) ** 2
        for b in boxes:
            for q in opts:
                d = _box_gap(b, (q[0], q[1], q[0], q[1]))
                if d < g:
                    out += (g - d) ** 2
            for c in oboxes:
                d = _box_gap(b, c)
                if d < g:
                    out += (g - d) ** 2
        return out

    def hbond_line_boxes(self, pid, skip=None):
        """Small boxes along each hydrogen bond drawn between two placed species of a panel (neither of them skip)."""
        boxes = []
        for a, b in self.panels[self.pidx[pid]]['hbonds']:
            if skip in (a['sid'], b['sid']) or a['sid'] not in self.xy or b['sid'] not in self.xy or a['sid'] == b['sid']:
                continue
            pa, pb = self.xy[a['sid']][a['atom']], self.xy[b['sid']][b['atom']]
            for k in range(2, 9):
                x, y = pa[0] + k / 10.0 * (pb[0] - pa[0]), pa[1] + k / 10.0 * (pb[1] - pa[1])
                boxes.append((x - 0.03, y - 0.03, x + 0.03, y + 0.03))
        return boxes

    def _moves(self, sid):
        """{bond (frozenset of maps): (moved map, its side as a set of maps)} for every chain bond between two labels: the
        backend lengthens these bonds by moving one side; the side without the atoms that face other molecules moves (else
        the smaller side)."""
        mol = self.mol[sid]
        out = {}
        for e in mol.order:
            if e in mol.ring_bonds:
                continue
            i, j = sorted(e)
            if not (mol.labeled(i) and mol.labeled(j)):
                continue
            si, sj = mol.subtree(i, j), mol.subtree(j, i)
            ci = any(mol.map[k] in self.contact_maps[sid] for k in si)
            cj = any(mol.map[k] in self.contact_maps[sid] for k in sj)
            move, side = (j, sj) if ci and not cj else (i, si) if cj and not ci else ((i, si) if len(si) <= len(sj) else (j, sj))
            other = i if move == j else j
            out[frozenset((mol.map[i], mol.map[j]))] = (mol.map[move], mol.map[other], {mol.map[k] for k in side})
        return out

    def arrow_bonds(self, sid):
        """Bonds of sid (frozensets of maps) that a curved arrow of its panel starts from or ends at."""
        out = set()
        for ar in self.panels[self.pidx[self.sp[sid]['panel']]]['arrows']:
            for e in (ar['from'], ar['to']):
                if e['sid'] == sid and e['atom2'] is not None:
                    out.add(frozenset((e['atom'], e['atom2'])))
        return out

    def expanded(self, sid, xy):
        """Collision and panel measurements see each two-label bond as the drawing page draws it: a bond that a curved
        arrow uses, or whose line would read as a dot, grows until LINE_SHOW of line shows, the side in self.moves
        moving out along the bond (adapter.ts lengthenLabelBonds)."""
        out = dict(xy)
        used = None
        for e, (move, other, side) in self.moves[sid].items():
            if move not in xy or other not in xy:
                continue
            dx, dy = xy[move][0] - xy[other][0], xy[move][1] - xy[other][1]
            length = math.hypot(dx, dy)
            if length < 1e-6:
                continue
            ux, uy = dx / length, dy / length
            visible = length - 2 * LABEL_CUT
            if visible >= LINE_SHOW:
                continue
            if visible >= LINE_DOT:
                if used is None:
                    used = self.arrow_bonds(sid)
                if e not in used:
                    continue
            grow = LINE_SHOW - max(visible, 0.0)
            for m in side:
                if m in out:
                    out[m] = (out[m][0] + ux * grow, out[m][1] + uy * grow)
        return out

    def points_of(self, sid, xy):
        mol = self.mol[sid]
        xy = self.expanded(sid, xy)
        pts = [(xy[mol.map[i]], mol.labeled(i)) for i in range(mol.n)]
        for e in mol.order:
            a, b = (mol.map[i] for i in e)
            for t in (0.25, 0.5, 0.75):
                pts.append(((xy[a][0] + t * (xy[b][0] - xy[a][0]), xy[a][1] + t * (xy[b][1] - xy[a][1])), False))
        return pts

    def label_box(self, sid, m, xy, name=False):
        """Approximate box (x1, y1, x2, y2) of the label of atom m, or a small box around a skeletal vertex.  name: a
        residue name as wide as its caption is drawn (its digits full size), for the room kept between names."""
        import specutil
        mol = self.mol[sid]
        a = mol.atoms[mol.idx[m]]
        text = specutil.label_text(self.sp[sid], a, xy)
        x, y = xy[m]
        if not text:
            return (x - 0.12, y - 0.12, x + 0.12, y + 0.12)
        size = self.style['font_size_pt']
        h = CAP * size / self.style['bond_length_pt']
        plain, w, first, sub = _label_metrics(text, size, self.style['bond_length_pt'])
        kind = specutil.atom_kind(self.sp[sid], a)
        numbered = kind == 'atom' and re.match(r'^%s\d+[\'"\u2032\u2033]*$' % re.escape(a['symbol']), plain)
        if numbered:
            # an atom numbered with its element (O3, N1'): the number follows the symbol at full size, and may sit a
            # little low to clear a bond (octet_draw.number_after_seat), so it hangs like a subscript
            w, sub = text_width(plain, size, self.style['bond_length_pt']), True
        # a subscript (the 3 of CH3, the 2 of NH2) hangs below the line by about a tenth of a bond
        low = SUBSCRIPT_DROP if kind != 'residue' and sub else 0.0
        nbrs = [xy[mol.map[j]] for j in mol.adj[mol.idx[m]]]
        dx = sum(p[0] - x for p in nbrs)
        if kind == 'abbrev':
            ab = self.sp[sid]['abbrev'][m]
            side = _octet().text_side((x, y), nbrs)
            if _octet().caption_abbrev(text, ab['element'] or 'C', ab['charge'], ab.get('chemical'), side):
                kind = 'residue'                   # a phrase or a label Octet would garble when read to the left
            elif _octet().written_side(text, side) == 'centre':
                return (x - w / 2, y - h / 2 - 0.05, x + w / 2, y + h / 2 + 0.05 + low)
        if kind == 'residue':                      # beside the root vertex, away from its bond (octet_draw.text_side)
            if name:
                w = text_width(plain, size, self.style['bond_length_pt'])
            dy = sum(p[1] - y for p in nbrs)
            if nbrs and abs(dx) < 0.3 * math.hypot(dx, dy):   # a steep bond: the name centred above or below the vertex
                if dy > 0:
                    return (x - w / 2, y - 0.15 - h, x + w / 2, y - 0.15)
                return (x - w / 2, y + 0.15, x + w / 2, y + 0.15 + h)
            if dx <= 0:
                return (x + 0.15, y - h / 2, x + 0.15 + w, y + h / 2)
            return (x - 0.15 - w, y - h / 2, x - 0.15, y + h / 2)
        # a +1 or -1 charge drawn without a circle: the drawing writes its sign at the end of the label's line, past the H
        # of an HnX label, or across from stacked H (about 4 pt and a small gap)
        circled, ion = specutil.charge_display(self.spec, self.sp[sid], a)
        sign = SIGN_ROOM if kind == 'atom' and a['charge'] and not (circled or ion) else 0.0
        if ion and specutil._is_monatomic_ion(self.sp[sid], a):
            # A free ion can put its superscript on either side of the element.
            q = abs(int(a['charge']))
            sign = SIGN_ROOM - 0.75 * text_width('+', size, self.style['bond_length_pt']) \
                + 0.75 * text_width(('%d' % q if q > 1 else '') + '+', size, self.style['bond_length_pt'])
            if '.' in self.sp[sid]['smiles']:  # another fragment shares this species
                return (x - first / 2 - sign, y - h / 2 - 0.05, x - first / 2 + w + sign, y + h / 2 + 0.05)
        # A trial move may collapse a bond before the candidate is rejected.
        drawn = [xy[mol.map[j]] for j in mol.adj[mol.idx[m]]
                 if not mol.atoms[j].get('hidden_h') and dist(xy[mol.map[j]], (x, y)) > 0]
        if kind == 'atom' and m in self.sp[sid]['label'] and not numbered and text != a['symbol']:
            # A written formula that differs from the atom's H count is
            # aligned as text by build_job. Include the side it actually
            # occupies when reserving space for frames and reaction arrows.
            parsed = _octet().parse_h_label(text, a['symbol'])
            if parsed is None or parsed[1] != (a.get('display_h', a['h']) or 0):
                side = _octet().written_side(text, _octet().text_side((x, y), drawn))
                left = x - (w - first / 2 if side == 'right' else w / 2 if side == 'centre' else first / 2)
                return (left, y - h / 2 - 0.05, left + w + sign, y + h / 2 + 0.05 + low)
        if kind == 'atom' and a['symbol'] != 'H' and len(drawn) >= 2 and re.match(r'^H\d*%s$' % re.escape(a['symbol']), plain) \
                and abs(sum((p[1] - y) / dist(p, (x, y)) for p in drawn)) \
                > abs(sum((p[0] - x) / dist(p, (x, y)) for p in drawn)) * math.tan(math.radians(70)):
            # a label written H first (HN) whose drawn bonds point steeply: the drawing page keeps the H before the
            # symbol unless a bond lies within 45 degrees of it, and then writes it on the first side 45 degrees or more
            # from every drawn bond, in the order right, above, below (adapter.ts placeFoldedHydrogens), the sign across
            # from stacked H (render.ts signSpot)
            def clear(u):
                return all((p[0] - x) * u[0] + (p[1] - y) * u[1] < math.cos(math.radians(45)) * dist(p, (x, y)) for p in drawn)
            if not clear((-1, 0)):
                if clear((1, 0)):
                    return (x - first / 2, y - h / 2 - 0.05, x - first / 2 + w + sign, y + h / 2 + 0.05 + low)
                hw = max(text_width(a['symbol'], size, self.style['bond_length_pt']),
                         label_width(plain.replace(a['symbol'], '', 1), size, self.style['bond_length_pt']))
                # Match hydrogenInDoubleBondV: the H of an imine lies outside the angle at N.
                inside = len(drawn) == 2 and all(p[1] < y for p in drawn) and any(
                    mol.order[frozenset((mol.idx[m], j))] == 2 for j in mol.adj[mol.idx[m]])
                if clear((0, -1)) and not inside:
                    return (x - hw / 2, y - h / 2 - 1.25 * h, x + hw / 2, y + h / 2 + 0.05 + low + sign)
                return (x - hw / 2, y - h / 2 - 0.05 - sign, x + hw / 2, y + h / 2 + 1.25 * h + low)
        if kind == 'atom' and a['symbol'] != 'H' and plain.startswith(a['symbol'] + 'H') and len(nbrs) >= 2:
            # Octet stacks the H of a label (NH) above or below the symbol when its two or more bonds point steeply
            # down or up (render.ts: steeper than 70 degrees from horizontal)
            vx = sum((p[0] - x) / (dist(p, (x, y)) or 1.0) for p in nbrs)
            vy = sum((p[1] - y) / (dist(p, (x, y)) or 1.0) for p in nbrs)
            if math.hypot(vx, vy) > 1e-6 and abs(vy) > abs(vx) * math.tan(math.radians(70)):
                sym = text_width(a['symbol'], size, self.style['bond_length_pt'])
                hw = max(sym, label_width(plain.replace(a['symbol'], '', 1), size, self.style['bond_length_pt']))
                if vy > 0:                         # bonds go down: the H on top
                    return (x - hw / 2, y - h / 2 - 1.25 * h, x + hw / 2, y + h / 2 + 0.05 + low + sign)
                return (x - hw / 2, y - h / 2 - 0.05 - sign, x + hw / 2, y + h / 2 + 1.25 * h + low)
        if plain[:1] == 'H' and a['symbol'] != 'H' and kind == 'atom' or (kind == 'abbrev' and side == 'right'):
            return (x + first / 2 - w - sign, y - h / 2 - 0.05, x + first / 2, y + h / 2 + 0.05 + low)
        return (x - first / 2, y - h / 2 - 0.05, x - first / 2 + w + sign, y + h / 2 + 0.05 + low)

    def letter_shortfall(self, sid, xy):
        """layout_repair._letter_shortfall of species sid laid out at xy (its maps -> points), at LETTER_CLEAR_PT."""
        import check_rules
        from layout_repair import _letter_shortfall
        had, was = sid in self.xy, self.xy.get(sid)
        self.xy[sid] = xy
        try:
            return _letter_shortfall(self, sid, check_rules.LETTER_CLEAR_PT / self.style['bond_length_pt'])
        finally:
            if had:
                self.xy[sid] = was
            else:
                del self.xy[sid]

    def head_lane_shortfall(self, sid, xy):
        """How far the lanes of this panel's curved arrows into atoms of species sid laid out at xy fall short of HEAD_ROOM
        (bonds; squared, summed over heads): the widest lane HEAD_LANE out from the atom within HEAD_BESIDE_DEG of the
        middle of its widest gap between bonds, clear of the species' other bonds, other letters and the circle a +1 or
        -1 label takes on any side (settle.CIRCLE_OFF + CIRCLE_HALF beyond its box; the atom's own circle steps aside)."""
        import settle
        from check_rules import HEAD_BESIDE_DEG
        mol = self.mol[sid]
        import specutil
        heads = {end[0][1] for ar in self.panels[self.pidx[self.sp[sid]['panel']]]['arrows']
                 for _, end in [specutil.arrow_chord(ar)]
                 if len(end) == 1 and end[0][0] == sid and end[0][1] in mol.idx}
        if not heads:
            return 0.0
        had, was = sid in self.xy, self.xy.get(sid)
        self.xy[sid] = xy
        try:
            full = self.expanded(sid, xy)
            boxes = {m: self.label_box(sid, m, full) for m in full if m in mol.idx and mol.labeled(mol.idx[m])}
        finally:
            if had:
                self.xy[sid] = was
            else:
                del self.xy[sid]
        grow = settle.CIRCLE_OFF + settle.CIRCLE_HALF

        def box_gap(p, b, pad):
            return math.hypot(max(b[0] - pad - p[0], 0, p[0] - b[2] - pad), max(b[1] - pad - p[1], 0, p[1] - b[3] - pad))

        def seg_gap(p, a, b):
            dx, dy = b[0] - a[0], b[1] - a[1]
            t = max(0.0, min(1.0, ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / (dx * dx + dy * dy or 1)))
            return math.hypot(p[0] - a[0] - t * dx, p[1] - a[1] - t * dy)
        total = 0.0
        for m in heads:
            i, o = mol.idx[m], full[m]
            if not mol.adj[i]:
                continue
            start, size = max(gaps([ang(full[mol.map[j]][0] - o[0], full[mol.map[j]][1] - o[1]) for j in mol.adj[i]]),
                              key=lambda g: g[1]) if len(mol.adj[i]) > 1 else \
                ((ang(full[mol.map[mol.adj[i][0]]][0] - o[0], full[mol.map[mol.adj[i][0]]][1] - o[1]) + 180) % 360, 0.0)
            middle = start + size / 2
            obstacles = []
            for k in range(mol.n):
                km = mol.map[k]
                if km != m and km in boxes:
                    pad = grow if specutil.charge_display(self.spec, self.sp[sid], mol.atoms[k])[0] else 0.0
                    obstacles.append(lambda p, b=boxes[km], pad=pad: box_gap(p, b, pad))
            for e in mol.order:
                if i not in e:
                    a, b = (full[mol.map[k]] for k in e)
                    obstacles.append(lambda p, a=a, b=b: seg_gap(p, a, b))
            room = 0.0
            for off in range(-HEAD_BESIDE_DEG, HEAD_BESIDE_DEG + 1, 5):
                u = vec(middle + off)
                lane = min([9.0] + [f(add(o, (u[0] * s, u[1] * s))) for s in
                                    [HEAD_LANE[0] + (HEAD_LANE[1] - HEAD_LANE[0]) * n / 7 for n in range(8)] for f in obstacles])
                room = max(room, lane)
            total += max(0.0, HEAD_ROOM - room) ** 2
        return total

    def inner_arrows(self, sid):
        """[(tail maps, head map)] of this panel's curved arrows from an atom or a bond of species sid to an atom of it."""
        mol = self.mol[sid]
        out = []
        for ar in self.panels[self.pidx[self.sp[sid]['panel']]]['arrows']:
            t, e = ar['from'], ar['to']      # the head's atom (a forming bond lists both its atoms as members)
            far = [x for x in e.get('members') or [] if not (x.get('sid') == t.get('sid') and x.get('atom') in (t.get('atom'), t.get('atom2')))]
            if len(far) == 1:                # a bond the tail's atom forms, whichever atom it lists first: its partner
                e = far[0]
            if not t.get('members') and t.get('sid') == sid and e.get('sid') == sid and e.get('atom2') is None \
                    and e.get('atom') in mol.idx and t.get('atom') in mol.idx and t.get('atom2') in (None, *mol.idx):
                out.append(([m for m in (t['atom'], t.get('atom2')) if m is not None], e['atom']))
        return out

    def head_way_crossings(self, sid, xy, arrows=None):
        """How many bonds of species sid laid out at xy cross the straight way from the tail to the head of its curved
        arrows inside it (inner_arrows; bonds at either end not counted): each makes the arrow run around it."""
        mol = self.mol[sid]

        def side(p, q, r):
            return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
        count = 0
        for tail, head in self.inner_arrows(sid) if arrows is None else arrows:
            a = xy[tail[0]] if len(tail) == 1 else ((xy[tail[0]][0] + xy[tail[1]][0]) / 2, (xy[tail[0]][1] + xy[tail[1]][1]) / 2)
            b = xy[head]
            for e in mol.order:
                if {mol.map[k] for k in e} & (set(tail) | {head}):
                    continue
                c, d = (xy[mol.map[k]] for k in e)
                if side(a, b, c) * side(a, b, d) < 0 and side(c, d, a) * side(c, d, b) < 0:
                    count += 1
        return count

    def head_facing(self, sid, xy):
        """A curved arrow inside species sid from an atom (or bond) to an end atom (the H a base takes) whose straight
        way crosses a bond of the molecule (head_way_crossings): the head stands on the far side of its own atom's
        bond, and the arrow must run round it, where the head's neighbours crowd it.  The acyclic branch that holds
        both ends is turned over at its root bond, so that the tail and the head trade sides (the upper one comes
        below), when that lowers the molecule's letter shortfall with no narrower head lanes; the best such branch is
        kept.  The reflection keeps E/Z (a single bond on its axis) and the wedges are chosen afterwards; branches with
        hand-placed atoms or ring atoms stay."""
        mol = self.mol[sid]
        hand = {mol.idx[m] for m in self.sp[sid]['xy'] if m in mol.idx}
        blocked = [(tail, head) for tail, head in self.inner_arrows(sid) if len(mol.adj[mol.idx[head]]) == 1
                   and self.head_way_crossings(sid, xy, [(tail, head)])]
        if not blocked:
            return xy
        now, best = (self.letter_shortfall(sid, xy), self.head_lane_shortfall(sid, xy)), None
        for tail, head in blocked:
            ends = {mol.idx[m] for m in tail} | {mol.idx[head]}
            for c in range(mol.n):
                for r in mol.adj[c]:
                    side = mol.subtree(c, r)
                    if r in side or not ends <= set(side) or hand.intersection(side) \
                            or any(mol.in_ring[k] for k in side) or mol.order[frozenset((r, c))] != 1:
                        continue
                    p, q = xy[mol.map[r]], xy[mol.map[c]]
                    length = dist(p, q)
                    ux, uy = (q[0] - p[0]) / length, (q[1] - p[1]) / length
                    turned = dict(xy)
                    for k in side:
                        x, y = xy[mol.map[k]][0] - p[0], xy[mol.map[k]][1] - p[1]
                        projection = x * ux + y * uy
                        turned[mol.map[k]] = (p[0] + 2 * projection * ux - x, p[1] + 2 * projection * uy - y)
                    score = (self.letter_shortfall(sid, turned), self.head_lane_shortfall(sid, turned))
                    if score[0] < now[0] - 1e-9 and score[1] <= now[1] + 1e-9 and (best is None or score < best[0]):
                        best = (score, turned)
        if best is not None:
            self.notes.append('%s: the branch holding both ends of a curved arrow turned over (tail and head trade sides)' % sid)
            xy = best[1]
        # still crossed: a branch that holds one end only (the O- of a carbonate whose other O stands lower) turned over
        # at its root bond, when that takes bonds out of the way with no more letter shortfall and no narrower head lanes
        crossings = lambda z: sum(self.head_way_crossings(sid, z, [a]) for a in blocked)
        now = (crossings(xy), self.letter_shortfall(sid, xy), self.head_lane_shortfall(sid, xy))
        if not now[0]:
            return xy
        best = None
        for tail, head in blocked:
            ends = {mol.idx[m] for m in tail} | {mol.idx[head]}
            for c in range(mol.n):
                for r in mol.adj[c]:
                    side = mol.subtree(c, r)
                    if r in side or not ends.intersection(side) or ends <= set(side) or hand.intersection(side) \
                            or any(mol.in_ring[k] for k in side) or mol.order[frozenset((r, c))] != 1:
                        continue
                    p, q = xy[mol.map[r]], xy[mol.map[c]]
                    length = dist(p, q)
                    ux, uy = (q[0] - p[0]) / length, (q[1] - p[1]) / length
                    turned = dict(xy)
                    for k in side:
                        x, y = xy[mol.map[k]][0] - p[0], xy[mol.map[k]][1] - p[1]
                        projection = x * ux + y * uy
                        turned[mol.map[k]] = (p[0] + 2 * projection * ux - x, p[1] + 2 * projection * uy - y)
                    score = (crossings(turned), self.letter_shortfall(sid, turned), self.head_lane_shortfall(sid, turned))
                    if score[0] < now[0] and score[1] <= now[1] + 1e-9 and score[2] <= now[2] + 1e-9 \
                            and (best is None or score < best[0]):
                        best = (score, turned)
        if best is None:
            return xy
        self.notes.append('%s: a branch holding one end of a curved arrow turned over (the arrow no longer crosses a bond)' % sid)
        return best[1]

    def bbox(self, sids):
        xs, ys = [], []
        for sid in sids:
            xy = self.expanded(sid, self.xy[sid])
            for m in xy:
                b = self.label_box(sid, m, xy)
                xs += [b[0], b[2]]
                ys += [b[1], b[3]]
        return (min(xs), min(ys), max(xs), max(ys)) if xs else (0.0, 0.0, 0.0, 0.0)

    # ---- placement
    def hbond_crossings(self, pid):
        """How many (dotted line, bond) pairs of the panel cross, the bond not sharing an atom with the line."""
        panel = self.panels[self.pidx[pid]]
        segs = []
        for key in panel['species']:
            sid = '%s.%s' % (pid, key)
            if sid in self.xy:
                mol = self.mol[sid]
                segs += [((sid, mol.map[i]), (sid, mol.map[j])) for i, j in map(tuple, mol.order)]
        def side(o, a, b):
            return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
        out = 0
        for a, b in panel['hbonds']:
            ea, eb = (a['sid'], a['atom']), (b['sid'], b['atom'])
            if a['sid'] not in self.xy or b['sid'] not in self.xy:
                continue
            p, q = self.xy[a['sid']][a['atom']], self.xy[b['sid']][b['atom']]
            for u, v in segs:
                if {u, v} & {ea, eb}:
                    continue
                r, t = self.xy[u[0]][u[1]], self.xy[v[0]][v[1]]
                out += side(p, q, r) * side(p, q, t) < 0 and side(r, t, p) * side(r, t, q) < 0
        return out

    @staticmethod
    def _bridge_dirs(mol, xy, at, other):
        p = xy[mol.map[at]]
        return [ang(xy[mol.map[k]][0] - p[0], xy[mol.map[k]][1] - p[1]) for k in mol.adj[at] if k != other]

    def _bridge_dev(self, mol, xy, anchor, free, seat):
        """The largest deviation from 120 degrees of the bond angles at a bridge's anchor and free atom (a chain atom
        with two or three bonds, not on a ring and not linear) with the free atom at the seat (degrees) from the anchor
        and its branch moved with it."""
        worst = 0.0
        for at, other, d in ((free, anchor, (seat + 180) % 360), (anchor, free, seat)):
            if mol.in_ring[at] or len(mol.adj[at]) not in (2, 3) or mol.is_linear(at):
                continue
            ds = sorted(self._bridge_dirs(mol, xy, at, other) + [d])
            spans = [(ds[(k + 1) % len(ds)] - ds[k]) % 360 for k in range(len(ds))]
            if len(ds) == 2:
                spans = [min(spans)]
            worst = max([worst] + [abs(s - 120) for s in spans])
        return worst

    def _bridge_seats(self, mol, xy, anchor, free):
        """Seats (directions from the anchor) where the free atom's bonds, or the anchor's, take standard angles."""
        seats = []
        for at, flip in ((free, 180), (anchor, 0)):
            ds = self._bridge_dirs(mol, xy, at, anchor if at == free else free)
            if len(ds) == 1:
                turns = (180,) if mol.is_linear(at) else (120, -120)
                seats += [(ds[0] + t + flip) % 360 for t in turns]
            elif len(ds) >= 2:
                start, size = max(gaps(ds), key=lambda g: g[1])
                seats.append((start + size / 2 + flip) % 360)
        return seats

    def _bridge_clear(self, mol, xy, anchor, free, branch, seat):
        """The branch moved to the seat stands no nearer to the rest of the molecule than it does now (and at least
        0.75 bonds, bonded atoms aside)."""
        o, e = xy[mol.map[anchor]], xy[mol.map[free]]
        t = add(o, vec(seat))
        shift = (t[0] - e[0], t[1] - e[1])
        rest = [i for i in range(mol.n) if i not in branch]
        def least(s):
            return min([dist(add(xy[mol.map[i]], s), xy[mol.map[j]]) for i in branch for j in rest
                        if j not in mol.adj[i]] or [9.0])
        return least(shift) >= min(0.75, least((0.0, 0.0))) - 1e-9

    def separate_fragments(self, sid, xy):
        """Keep disconnected products apart even when written as one dot-separated SMILES.
        A refit to the preceding panel can leave a released ion in the middle of a ring.
        Translate whole fragments, keeping the largest in place and preserving each shape."""
        mol = self.mol[sid]
        if '.' not in mol.sp['smiles'] or mol.sp.get('ts') or mol.sp.get('intra_hbonds') or mol.sp.get('geometry'):
            return xy
        left, parts = set(range(mol.n)), []
        while left:
            part = set(mol.subtree(min(left), None))
            left -= part
            parts.append(sorted(mol.map[i] for i in part))
        if len(parts) == 1:
            return xy
        xy = dict(xy)
        expanded = self.expanded(sid, xy)
        placed = []
        for maps in sorted(parts, key=len, reverse=True):
            boxes = [self.label_box(sid, m, expanded) for m in maps]
            l, t, r, b = (fn(box[i] for box in boxes) for i, fn in enumerate((min, min, max, max)))
            # The nearest clear seat along either axis, including the original position.
            shifts = [(0., 0.)]
            for x1, y1, x2, y2 in placed:
                shifts.extend([(x1 - SPECIES_GAP - r, 0.), (x2 + SPECIES_GAP - l, 0.),
                               (0., y1 - SPECIES_GAP - b), (0., y2 + SPECIES_GAP - t)])
            for dx, dy in sorted(shifts, key=lambda d: math.hypot(*d)):
                box = (l + dx, t + dy, r + dx, b + dy)
                if all(_box_gap(box, other) >= SPECIES_GAP - 1e-9 for other in placed):
                    placed.append(box)
                    for m in maps:
                        xy[m] = add(xy[m], (dx, dy))
                    break
        return xy

    def place(self, sid, xy):
        sp = self.sp[sid]
        mark = len(self.notes)
        if sp.get('geometry'):
            from iupac_features import geometry_layout
            xy = geometry_layout(sp, xy)
        if sp['offset']:
            xy = {m: (x + sp['offset'][0], y + sp['offset'][1]) for m, (x, y) in xy.items()}
            if not sp['xy']:
                # an offset keeps SPECIES_GAP, counting the dots of reacting pairs, from what this panel already holds
                cleared = self.clear_of_panel(sid, xy, pads=True)
                if cleared is not xy:
                    self.notes.append('%s: offset left it closer than half a bond to another molecule; moved it clear' % sid)
                xy = cleared
        if len(sp['xy']) == 1:
            (m, p), = sp['xy'].items()       # one hand-placed atom places the molecule, not that atom alone
            if m in xy:
                d = (p[0] - xy[m][0], p[1] - xy[m][1])
                xy = {k: (x + d[0], y + d[1]) for k, (x, y) in xy.items()}
        for m, p in sp['xy'].items():
            xy[m] = p
        mol = self.mol[sid]
        # A partial xy overlay can move an anchored group away from its free
        # neighbor. Restore that bridge's standard length by translating only
        # the unconstrained branch; rings and explicit coordinates stay intact.
        fixed = {mol.idx[m] for m in sp['xy']}
        for edge in mol.order:
            a, b = tuple(edge)
            if (a in fixed) == (b in fixed):
                continue
            anchor, free = (a, b) if a in fixed else (b, a)
            branch = set(mol.subtree(free, anchor))
            if anchor in branch or fixed.intersection(branch):
                continue
            origin, end = xy[mol.map[anchor]], xy[mol.map[free]]
            length = dist(origin, end)
            if length < 1e-8:
                continue
            # a branch holding a ring keeps its way round, and the bridge takes the seat that leaves the bond angles at
            # its two atoms nearest 120 degrees (the larger deviation of the two), when that is nearer than where it
            # stands (a hand-placed phosphate on a depicted ring's CH2-O arm); a smaller hand-placed side without a
            # ring steps to it, so that the depicted part keeps its place, else the branch does
            here = ang(end[0] - origin[0], end[1] - origin[1])
            best = (self._bridge_dev(mol, xy, anchor, free, here), 0, here)
            if any(frozenset((i, j)) in mol.ring_bonds for i in branch for j in mol.adj[i]):
                for k, seat in enumerate(self._bridge_seats(mol, xy, anchor, free)):
                    cand = (self._bridge_dev(mol, xy, anchor, free, seat), k + 1, seat)
                    if cand[0] < best[0] - 1.0 and self._bridge_clear(mol, xy, anchor, free, branch, seat):
                        best = min(best, cand)
            if best[1] == 0 and abs(length - 1) <= 1e-4:
                continue
            target = add(origin, vec(best[2]))
            shift = (target[0] - end[0], target[1] - end[1])
            hand_side = mol.subtree(anchor, free)
            if best[1] and len(hand_side) < len(branch) and not any(
                    frozenset((i, j)) in mol.ring_bonds for i in hand_side for j in mol.adj[i]):
                for i in hand_side:
                    xy[mol.map[i]] = add(xy[mol.map[i]], (-shift[0], -shift[1]))
            else:
                for i in branch:
                    xy[mol.map[i]] = add(xy[mol.map[i]], shift)
        # Hand coordinates that hold two bonded atoms far from one bond apart (a misplaced atom, not a ring closure, a
        # transition state or a bond to a metal; a guanidinium N given 1.73 bonds from its C, 30 degrees from the other
        # N): the atom on the smaller side comes back to one bond.  At an atom with three neighbors the largest branch
        # stays and the other two take the two 120-degree seats in the order the hand coordinates gave them; elsewhere
        # the moved branch takes the widest gap.  Each moved branch is shifted (its own bonds keep their directions, so
        # an H aimed at a partner stays aimed) or turned with the move, whichever leaves the wider angle at the atom.
        for edge in sorted(mol.order, key=sorted):
            a, b = sorted(edge)
            if a not in fixed or b not in fixed or edge in mol.ring_bonds or sp.get('ts') \
                    or any(mol.atoms[k]['dummy'] or mol.atoms[k]['symbol'] not in HAND_REPAIR_ELEMENTS for k in (a, b)):
                continue
            off = abs(dist(xy[mol.map[a]], xy[mol.map[b]]) - 1)

            def squeezed(i, j):
                d = ang(xy[mol.map[j]][0] - xy[mol.map[i]][0], xy[mol.map[j]][1] - xy[mol.map[i]][1])
                return any(adiff(d, ang(xy[mol.map[k]][0] - xy[mol.map[i]][0], xy[mol.map[k]][1] - xy[mol.map[i]][1]))
                           < HAND_COLLAPSE_DEG for k in mol.adj[i] if k != j)
            if off <= 0.25 or off <= HAND_LENGTH_FAR and not (squeezed(a, b) or squeezed(b, a)):
                continue
            anchor, free = (a, b) if len(mol.subtree(b, a)) <= len(mol.subtree(a, b)) else (b, a)
            if anchor in mol.subtree(free, anchor):
                continue
            o = xy[mol.map[anchor]]
            towards = lambda j: ang(xy[mol.map[j]][0] - o[0], xy[mol.map[j]][1] - o[1])
            was = dist(o, xy[mol.map[free]])
            nb = mol.adj[anchor]
            stay = max(nb, key=lambda j: (len(mol.subtree(j, anchor)), -j))
            if len(nb) == 3 and stay != free and not any(frozenset((anchor, j)) in mol.ring_bonds for j in nb):
                kids = sorted((j for j in nb if j != stay), key=lambda j: (towards(j) - towards(stay)) % 360)
                seats = {j: (towards(stay) + 120 * (k + 1)) % 360 for k, j in enumerate(kids)}
            else:
                st, g = max(gaps([towards(j) for j in nb if j != free]), key=lambda t: t[1]) if len(nb) > 1 else (towards(free), 0.0)
                seats = {free: (st + g / 2.0) % 360 if len(nb) > 1 else towards(free)}
            for kid, target in seats.items():
                rel = {mol.map[k]: (xy[mol.map[k]][0] - o[0], xy[mol.map[k]][1] - o[1]) for k in mol.subtree(kid, anchor)}
                fp = rel[mol.map[kid]]
                shifted = {m: add(add(q, fp, -1), vec(target)) for m, q in rel.items()}
                turned = transform(rel, target - ang(fp[0], fp[1]))
                tp = turned[mol.map[kid]]
                turned = {m: add(q, tp, 1 / math.hypot(tp[0], tp[1]) - 1) for m, q in turned.items()}

                def widest(shape, kid=kid):
                    f = shape[mol.map[kid]]
                    return min([adiff(ang(-f[0], -f[1]), ang(shape[mol.map[j]][0] - f[0], shape[mol.map[j]][1] - f[1]))
                                for j in mol.adj[kid] if j != anchor] or [180.0])
                for m, q in (shifted if widest(shifted) >= widest(turned) - 1e-6 else turned).items():
                    xy[m] = add(o, q)
            self.notes.append('%s: hand coordinates put %d %.2f bonds from %d; set the bonds of %d one bond long in standard seats'
                              % (sid, mol.map[free], was, mol.map[anchor], mol.map[anchor]))
        # A one-atom end (a residue name, a lone donor atom) that hand coordinates hold far from the metal it binds
        # comes back along the given direction until METAL_LINE of the bond's line shows between the two labels
        # (their boxes and LABEL_GAP each), at least one bond
        from iupac_features import METALS

        def cut(m, u, pos):
            x1, y1, x2, y2 = self.label_box(sid, m, pos)
            x, y = pos[m]
            ts = [(e - c) / d for d, c, lo, hi in ((u[0], x, x1, x2), (u[1], y, y1, y2)) if abs(d) > 1e-9
                  for e in ((hi,) if d > 0 else (lo,))]
            return max(0.0, min(ts or [0.0])) + LABEL_GAP
        for edge in sorted(mol.order, key=sorted):
            for metal, end in (sorted(edge), sorted(edge)[::-1]):
                if metal not in fixed or end not in fixed or mol.atoms[metal]['symbol'] not in METALS \
                        or mol.atoms[end]['symbol'] in METALS or len(mol.adj[end]) != 1 or sp.get('ts'):
                    continue
                o, q = xy[mol.map[metal]], xy[mol.map[end]]
                was = dist(o, q)
                if abs(was - 1) <= 0.25 or was < 1e-6:
                    continue
                u = ((q[0] - o[0]) / was, (q[1] - o[1]) / was)
                pos = dict(xy)
                pos[mol.map[end]] = (o[0] + u[0], o[1] + u[1])
                want = max(1.0, cut(mol.map[metal], u, pos) + cut(mol.map[end], (-u[0], -u[1]), pos) + METAL_LINE)
                if want >= was - 0.05:
                    continue
                xy[mol.map[end]] = (o[0] + u[0] * want, o[1] + u[1] * want)
                self.notes.append('%s: hand coordinates put %d %.2f bonds from metal %d; brought to %.2f'
                                  % (sid, mol.map[end], was, mol.map[metal], want))
        positioned = iupac_positions(mol, {i: xy[mol.map[i]] for i in range(mol.n)},
                                     {mol.idx[m] for m in self.kept_centers.get(sid, ())},
                                     crowded=lambda pos: self.letter_shortfall(sid, {mol.map[i]: p for i, p in pos.items()}),
                                     blocked=lambda pos: self.head_lane_shortfall(sid, {mol.map[i]: p for i, p in pos.items()}))
        changed = [dist(xy[mol.map[i]], positioned[i]) for i in range(mol.n) if mol.map[i] in sp['xy']
                   and dist(xy[mol.map[i]], positioned[i]) > 1e-4]
        if changed:
            self.notes.append('%s: IUPAC geometry adjusted %d hand coordinates (at most %.3f bonds)' % (sid, len(changed), max(changed)))
        xy = {mol.map[i]: p for i, p in positioned.items()}
        xy = self.head_facing(sid, xy)
        if len(sp['xy']) >= 2 and not (sp.get('geometry') or sp.get('projection') or sp.get('ts')):
            xy = self.own_shape_if_better(sid, xy)
            if sid in self.reshaped:            # the notes on repairs of the hand coordinates set aside go with them
                self.notes[mark:-1] = [n for n in self.notes[mark:-1] if not n.startswith(sid + ': ')]
        xy = self.separate_fragments(sid, xy)
        if sp['xy']:
            # hand coordinates keep their shape, but not on top of what the panel already holds (the molecule placed
            # first can move when its own hand coordinates are made regular)
            cleared = self.clear_of_panel(sid, xy, pads=True, hbond_ends=True)
            if cleared is not xy:
                self.notes.append('%s: hand coordinates stood closer than half a bond to another molecule; moved it clear' % sid)
            xy = cleared
        self.xy[sid] = xy

    def own_shape_if_better(self, sid, xy):
        """Hand coordinates (xy: as placed from them) that misdraw the molecule's shape (shape_defects) give way to its own
        depiction laid over the hand-placed points (refit, mirrored if that fits better) when that has fewer defects; the
        molecule is then placed as one without hand coordinates."""
        sp, mol = self.sp[sid], self.mol[sid]
        excused = {int(r.rsplit(':', 1)[1]) for r in self.panels[self.pidx[sp['panel']]].get('angle_exceptions', {})
                   if r.rsplit(':', 1)[0] == sid}
        kw = dict(ts=bool(sp.get('ts')), excused=excused, polymer=bool(sp.get('polymer')))
        hand = shape_defects(mol, xy, **kw)
        if not hand:
            return xy
        own = self.head_facing(sid, self.refit(sid, {m: p for m, p in sp['xy'].items() if m in mol.idx}))
        mine = shape_defects(mol, own, **kw)
        if len(mine) >= len(hand):
            return xy
        self.sp[sid] = dict(sp, xy={})
        self.reshaped.add(sid)
        self.notes.append('%s: hand coordinates misdrew its shape (%s); drawn in its own shape over them' % (
            sid, ', '.join('%s %d %.0f' % (k, m, a) for k, m, a in hand[:4])))
        return own

    def earlier(self, sid):
        """The appearance of the same molecule in the nearest earlier panel that is placed, else None."""
        here = self.pidx[self.sp[sid]['panel']]
        for k in range(here - 1, -1, -1):
            other = '%s.%s' % (self.panels[k]['id'], self.sp[sid]['key'])
            if other in self.xy and (other not in self.deviant or self.sp[sid]['panel'] in self.whole):
                return other        # a panel searched as one piece compares with the earlier panels as drawn
        return None

    def align_hand(self, pid):
        """The same molecule drawn the same way round in neighboring panels: a molecule placed by hand whose hand
        coordinates stand turned (over ORIENT_DEG) or mirrored against its drawing in the nearest earlier panel, when
        that drawing fits them ORIENT_GAIN nearer, gives up its hand coordinates; the layout then copies the earlier
        drawing (derive) and seats it at its partners by its contacts, and settle arranges the panel.  Compared are the
        atoms a reaction step leaves as they were (skeleton_maps).  Kept as given: the panel's first molecule (the frame
        of the hand coordinates), a molecule no arrow or hydrogen bond joins to the rest, a transition state, a molecule
        the input turns or mirrors, and one with a stereocenter or a wedge or hash asked in bond_style.  A text given at
        a place ("xy") whose nearest atom belongs to such a molecule goes with that atom (as "near" it, in the same
        direction and distance)."""
        if not self.orient:
            return
        if pid in self.whole and pid not in self.orient_off:
            return                      # turned as one piece once placed (turn_whole)
        panel = self.panels[self.pidx[pid]]
        keys = panel['species']
        joined = {s for sa, _, sb, _, _ in self.contacts(pid) for s in (sa, sb)}
        gone = set()
        for key in keys:
            sid = '%s.%s' % (pid, key)
            sp, mol = self.sp[sid], self.mol[sid]
            ref = self.earlier(sid) if sp['xy'] else None
            if ref is None:
                continue
            maps = [m for m in skeleton_maps(mol, self.mol[ref]) if m in sp['xy'] and m in self.xy[ref]]
            if len(maps) < 3:
                continue
            res, deg, mirrored, kept = orientation({m: sp['xy'][m] for m in maps}, {m: self.xy[ref][m] for m in maps})
            if kept - res < ORIENT_GAIN or not mirrored and deg <= ORIENT_DEG:
                continue
            if pid in self.orient_off or key == keys[0] or sid not in joined or sp.get('ts') or sp['rotate'] or sp['flip'] or mol.stereogenic \
                    or any(st in ('wedge', 'hash') for st in sp['bond_style'].values()):
                self.deviant.add(sid)       # kept as given: later panels compare with the drawing before it
                continue
            gone.add(sid)
            self.unhanded.add(sid)
            self.sp[sid] = dict(sp, xy={})
            self.orient_used = True
            self.notes.append('%s: hand coordinates stood %s against %s; drawn as there (%d atoms, %.2f -> %.2f bonds)'
                              % (sid, 'mirrored' if mirrored else 'turned %.0f degrees' % deg, ref, len(maps), kept, res))
        if not gone:
            return
        hand = [('%s.%s' % (pid, k), m, p) for k in keys for m, p in self.spec['species_by_id']['%s.%s' % (pid, k)]['xy'].items()]
        for i, t in enumerate(panel['texts']):
            if 'xy' not in t or not hand:
                continue
            sid, m, p = min(hand, key=lambda h: dist(h[2], t['xy']))
            if sid in gone:
                d = dist(p, t['xy'])
                self.text_over[(pid, i)] = dict({k: v for k, v in t.items() if k != 'xy'}, near={'sid': sid, 'atom': m},
                                                from_xy=True, dir=ang(t['xy'][0] - p[0], t['xy'][1] - p[1]) if d > 1e-6 else None,
                                                dist=max(0.0, d - CAP * t['size'] / self.style['bond_length_pt'] / 2))

    def turn_whole(self, pid):
        """A panel searched as one piece (run), once its molecules joined to the first one are placed: the whole panel
        turned (by HAND_STEP) and, when no molecule of it has a stereocenter, a wedge or hash asked, is a transition state
        or is turned or mirrored by the input, mirrored, so that its molecules stand nearest the way round of the same
        molecules in the nearest earlier panel (as placed) and in the next panel (its hand coordinates); every place
        keeps its distance to every other, so arrows, hydrogen bonds and texts keep their places on the molecules.  The
        molecules placed later (hand coordinates) and the texts and "near" directions turn with it."""
        if pid not in self.whole or pid in self.orient_off or not self.orient:
            return
        panel = self.panels[self.pidx[pid]]
        sids = ['%s.%s' % (pid, k) for k in panel['species']]
        placed = [sid for sid in sids if sid in self.xy]
        if not placed:
            return
        nxt = self.next_panel.get(pid)
        pairs = []                  # (sid, {map: place here}, {map: place there})
        for sid in sids:
            here = self.xy.get(sid) or self.sp[sid]['xy']
            ref = self.earlier(sid)
            if ref is not None:
                maps = [m for m in skeleton_maps(self.mol[sid], self.mol[ref]) if m in here and m in self.xy[ref]]
                if len(maps) >= 3:
                    pairs.append(({m: here[m] for m in maps}, {m: self.xy[ref][m] for m in maps}))
            later = '%s.%s' % (nxt, self.sp[sid]['key']) if nxt is not None else None
            if later in self.sp and self.spec['species_by_id'][later]['xy']:
                there = self.spec['species_by_id'][later]['xy']
                maps = [m for m in skeleton_maps(self.mol[sid], self.mol[later]) if m in here and m in there]
                if len(maps) >= 3:
                    pairs.append(({m: here[m] for m in maps}, {m: there[m] for m in maps}))
        if not pairs:
            return
        mirror_ok = not any(self.mol[sid].stereogenic or self.sp[sid].get('ts') or self.sp[sid]['rotate'] or self.sp[sid]['flip']
                            or any(st in ('wedge', 'hash') for st in self.sp[sid]['bond_style'].values()) for sid in sids)
        pts = [p for sid in placed for p in self.xy[sid].values()]
        cx, cy = sum(p[0] for p in pts) / len(pts), sum(p[1] for p in pts) / len(pts)

        def turn(rot, f):
            c, sn = math.cos(math.radians(rot)), math.sin(math.radians(rot))
            return lambda p: (cx + (p[0] - cx) * c + f * (p[1] - cy) * sn, cy - (p[0] - cx) * sn + f * (p[1] - cy) * c)

        def cost(go):
            out = 0.0
            for a, b in pairs:
                _, deg, mirrored, _ = orientation({m: go(p) for m, p in a.items()}, b)
                out += 1.0 if mirrored else deg / 180.0
            return out
        kept = cost(turn(0.0, 1))
        best = min((cost(turn(rot, f)), rot != 0 or f != 1, rot, f) for f in ((1, -1) if mirror_ok else (1,))
                   for rot in range(0, 360, int(HAND_STEP)))
        if best[0] > kept - ORIENT_WHOLE_GAIN:
            return
        go = turn(best[2], best[3])
        o = go((cx, cy))
        go_dir = lambda d: ang(go(add((cx, cy), vec(d)))[0] - o[0], go(add((cx, cy), vec(d)))[1] - o[1])
        for sid in sids:
            if sid in self.xy:
                self.xy[sid] = {m: go(p) for m, p in self.xy[sid].items()}
            near = self.sp[sid]['near']
            if near is not None and near.get('dir') is not None:
                near = dict(near, dir=go_dir(float(near['dir'])))
            self.sp[sid] = dict(self.sp[sid], xy={m: go(p) for m, p in self.sp[sid]['xy'].items()}, near=near)
        for i, t in enumerate(panel['texts']):
            if 'xy' in t:
                self.text_over[(pid, i)] = dict(t, xy=go(t['xy']))
            elif t.get('dir') is not None:
                self.text_over[(pid, i)] = dict(t, dir=go_dir(float(t['dir'])))
        self.orient_used = True
        self.notes.append('panel %s: turned %.0f degrees%s as one piece, nearer the way round of the panels on either side '
                          '(%.2f -> %.2f)' % (pid, best[2], ' and mirrored' if best[3] == -1 else '', kept, best[0]))

    def mismatch(self, pid):
        """How far the panel's molecules stand turned from the same molecules in the nearest earlier panel that holds
        them: per molecule 1 when mirrored, else the turn over 180 degrees (skeleton_maps, at least 3 atoms)."""
        out = 0.0
        here = self.pidx[pid]
        for key in self.panels[here]['species']:
            sid = '%s.%s' % (pid, key)
            ref = next(('%s.%s' % (self.panels[k]['id'], key) for k in range(here - 1, -1, -1)
                        if '%s.%s' % (self.panels[k]['id'], key) in self.xy), None)
            if ref is None or sid not in self.xy:
                continue
            maps = [m for m in skeleton_maps(self.mol[sid], self.mol[ref]) if m in self.xy[ref] and m in self.xy[sid]]
            if len(maps) >= 3:
                _, deg, mirrored, _ = orientation({m: self.xy[sid][m] for m in maps}, {m: self.xy[ref][m] for m in maps})
                out += 1.0 if mirrored else deg / 180.0
        return out

    def _planar_reference(self, sid):
        # Perspective coordinates belong to their own panel, even when the species name is reused.
        return sid in self.xy and not (self.sp[sid].get('ts') or self.sp[sid].get('projection'))

    def reference(self, sid):
        """The placed appearance of the same molecule this one copies: the nearest earlier panel, else the nearest later one."""
        sp = self.sp[sid]
        here = self.pidx[sp['panel']]
        cands = []
        for p in self.panels:
            other = '%s.%s' % (p['id'], sp['key'])
            if other != sid and self._planar_reference(other):
                k = self.pidx[p['id']]
                # a drawing kept turned against the panels before it (align_hand) is copied last
                cands.append(((other in self.deviant and sp['panel'] not in self.orient_off | self.whole, 0 if k < here else 1,
                               abs(k - here)), other))
        return min(cands)[1] if cands else None

    def before(self, sid):
        """Where this molecule's atoms last stood in an earlier panel, whatever molecule they were part of there (a
        transition state, drawn in perspective, is skipped): ({map: place}, [(map, place of an atom it was bonded to
        there and is not bonded to in this molecule, that atom's map)])."""
        sp, mol = self.sp[sid], self.mol[sid]
        prev = self.prev_panel.get(sp['panel'])
        was, broken, seen = {}, [], {sp['panel']}
        while prev is not None and prev not in seen and not was:     # reaction arrows may close a loop
            seen.add(prev)
            for key in self.panels[self.pidx[prev]]['species']:
                other = '%s.%s' % (prev, key)
                if not self._planar_reference(other):
                    continue
                for m in mol.idx:
                    if m in self.xy[other]:
                        was[m] = self.xy[other][m]
                        broken += [(m, self.xy[other][q], q) for q in self.mol[other].nb_maps(m) if q not in mol.idx]
            prev = self.prev_panel.get(prev)
        return was, broken

    def history(self, sid):
        """A molecule that is new under this name but whose atoms stood in an earlier panel as part of other molecules
        (a leaving group, a released product): its own depiction laid over the places those atoms had, then moved out
        along the broken bond until it is a contact distance from the atom it left and clear of what stands in the
        panel (the group that took its place). None without such atoms or when the spec places it."""
        sp, mol = self.sp[sid], self.mol[sid]
        if sp['near'] is not None:
            return None
        was, broken = self.before(sid)
        if not was:
            return None
        kept = None if sp.get('intra_hbonds') else self.kept_shape(sid, was)
        pos = kept or self.refit(sid, was)
        if broken:
            m, q, _ = broken[0]
            if kept:
                # it keeps its orientation and steps sideways, away from where the atoms it broke from stood, until those
                # atoms (the leaving OH) can stay there at a contact distance from every atom of it
                away = (1.0 if pos[m][0] >= q[0] else -1.0, 0.0)
                room = lambda at: all(dist(p, qq) >= CONTACT_BASE + 0.2 * mol.labeled(mol.idx[k]) + 0.2 - 1e-9
                                      for k, p in at.items() if k != m for _, qq, _ in broken)
                step = 0.0
                self.vacated |= {(sp['panel'], qm_) for _, _, qm_ in broken}
            elif (sp['panel'], m) in self.vacated:       # the product stepped aside for it: it stays, clear of the rest
                return self.clear_of_panel(sid, pos)
            else:
                d = dist(pos[m], q) or 1.0
                away = ((pos[m][0] - q[0]) / d, (pos[m][1] - q[1]) / d)
                room = None
                step = max(0.0, CONTACT_BASE + 0.2 * mol.labeled(mol.idx[m]) - d)
            crowd = self.crowding(sid)
            for _ in range(24):
                moved = {k: add(p, away, step) for k, p in pos.items()}
                if crowd(moved) <= 1e-9 and (room is None or room(moved)):
                    break
                step += 0.25
            pos = moved
        return pos

    def anchor_frame(self, sid):
        shape, chain = self.shape(sid)
        mol = self.mol[sid]
        sp = self.sp[sid]
        shape = transform(shape, sp['rotate'], False, sp['flip'])
        x0, y0 = shape[mol.map[0]]
        self.chain[sid] = chain
        return {m: (x - x0, y - y0) for m, (x, y) in shape.items()}

    def derive(self, sid, ref_sid):
        """Copy the placement of another appearance of the same molecule; re-place the reacting atoms' end groups."""
        mol, rmol = self.mol[sid], self.mol[ref_sid]
        ref = self.xy[ref_sid]
        common = [m for m in mol.idx if m in rmol.idx and m in ref]
        if self.sp[sid].get('intra_hbonds') and len(common) >= 2:
            # a hydrogen bond inside it shapes this molecule: its own drawing, laid over the earlier places
            return self.refit(sid, {m: ref[m] for m in common})
        pos = {m: ref[m] for m in common}
        self.chain[sid] = [m for m in self.chain.get(ref_sid, []) if m in mol.idx]
        reacting = [m for m in common if mol.nb_maps(m) != rmol.nb_maps(m)]

        def settled(r):
            """A reacting atom with at most three bonds whose bonds from before already stand at the standard angle:
            its end groups stay where they were, and a new bond takes the open place.  So does a trigonal atom that gains
            a fourth bond with one or three terminal neighbors (an amine N methylated where its lone pair stood): the
            new bond halves one of its 120-degree gaps, the standard 60/60/120/120 four-bond layout."""
            nb = mol.nb_maps(r)
            before = [n for n in nb if n in rmol.nb_maps(r) and n in ref]
            if len(nb) == 4 and len(before) == 3 and mol.idx[r] not in mol.stereogenic and not mol.in_ring[mol.idx[r]]:
                if sum(1 for n in nb if len(mol.nb_maps(n)) == 1) not in (1, 3):
                    return False
            elif len(nb) > 3 or not before:
                return False
            if len(before) == 1:
                return True
            dirs = sorted(ang(ref[n][0] - ref[r][0], ref[n][1] - ref[r][1]) for n in before)
            turns = [(dirs[(k + 1) % len(dirs)] - dirs[k]) % 360 for k in range(len(dirs))]
            want = 180 if len(nb) == 2 and mol.is_linear(mol.idx[r]) else 120
            return abs(min(turns) - want) <= 10 if len(before) == 2 else all(abs(t - 120) <= 10 for t in turns)
        free_terminal = {m for m in common for r in reacting
                         if mol.nb_maps(m) == {r} and len(mol.nb_maps(r)) > 1 and m not in reacting and not settled(r)}
        self.kept_centers[sid] = {r for r in reacting if len(mol.nb_maps(r)) == 4 and settled(r)}
        for m in free_terminal:
            pos.pop(m)
        old = {m: ref[m] for m in free_terminal}
        for r in sorted(reacting, key=lambda r: -len([n for n in mol.nb_maps(r) if n not in pos])):
            fixed = [n for n in mol.nb_maps(r) if n in pos]
            free = sorted(n for n in mol.nb_maps(r) if n not in pos)
            if not free:
                continue
            self.assign_slots(sid, r, fixed, free, pos, old)
        # new atoms further out (attached to new atoms): grow them
        for _ in range(mol.n):
            todo = [m for m in mol.idx if m not in pos]
            if not todo:
                break
            progressed = False
            for m in todo:
                placed_nb = [n for n in mol.nb_maps(m) if n in pos]
                if placed_nb:
                    r = placed_nb[0]
                    fixed = [n for n in mol.nb_maps(r) if n in pos]
                    free = sorted(n for n in mol.nb_maps(r) if n not in pos)
                    self.assign_slots(sid, r, fixed, free, pos, old)
                    progressed = True
                    break
            if not progressed:
                shape, _ = self.shape(sid)
                for m in todo:
                    pos[m] = shape[m]
                break
        # A new partial ring closure cannot inherit distant endpoints from
        # the open chain. Keep explicit perspective coordinates authoritative.
        if (not mol.sp.get('ts') or not mol.sp['xy']) and any(
                abs(dist(pos[mol.map[i]], pos[mol.map[j]]) - 1.0) > 0.45 for i, j in map(tuple, mol.order)):
            # a bond formed between atoms that were far apart (a rearrangement): draw the molecule anew and lay it over
            # the reference by the atoms whose neighbors did not change
            kept = [m for m in common if m not in reacting]
            return self.keep_ez(sid, self.keep_sides(sid, rmol, self.refit(sid, {m: ref[m] for m in (kept if len(kept) >= 2 else common)})))
        return self.keep_ez(sid, self.keep_sides(sid, rmol, pos))

    def ez_kept(self, sid, new, old=None):
        """Whether places new ({map: (x, y)}) of species sid draw every E/Z the input specifies that old (by default
        where it stands) draws as specified: a change may mend a double bond (ez_wrong), never turn one."""
        mol = self.mol[sid]
        return ez_wrong(mol, new, True) <= ez_wrong(mol, self.xy[sid] if old is None else old, True)

    def keep_ez(self, sid, pos):
        """A double bond whose E/Z the inherited places got wrong (one formed where a single bond stood): the smaller side
        of one of its ends turned over that bond, as kept_shape does.  Ring bonds and hand-placed atoms stay."""
        mol = self.mol[sid]
        want = _stereo_wanted(mol)
        if not want or any(m not in pos for m in mol.idx):
            return pos
        at = {mol.idx[m]: p for m, p in pos.items() if m in mol.idx}
        hand = {mol.idx[m] for m in self.sp[sid]['xy'] if m in mol.idx}
        for _ in range(len(want)):
            got = _stereo_drawn(mol, at)
            wrong = [e for e, c in want.items() if got.get(e) not in (None, c) and e not in mol.ring_bonds]
            if not wrong:
                break
            a, b = tuple(wrong[0])
            sides = []
            for end, other in ((a, b), (b, a)):
                atoms = set()
                for n in mol.adj[end]:
                    if n != other:
                        atoms |= set(mol.subtree(n, end))
                if atoms and not atoms & hand and other not in atoms:
                    sides.append((len(atoms), end, other, atoms))
            if not sides:
                break
            _, end, other, atoms = min(sides, key=lambda t: t[0])
            (px, py), (qx, qy) = at[end], at[other]
            ux, uy = qx - px, qy - py
            n2 = ux * ux + uy * uy or 1.0
            for k in atoms:
                x, y = at[k]
                t = ((x - px) * ux + (y - py) * uy) / n2
                at[k] = (2 * (px + t * ux) - x, 2 * (py + t * uy) - y)
            self.notes.append('%s: turned %s over the %d=%d bond for its E/Z' % (
                sid, ', '.join(str(mol.map[k]) for k in sorted(atoms)), mol.map[end], mol.map[other]))
        return {mol.map[i]: p for i, p in at.items()}

    def keep_sides(self, sid, rmol, pos):
        """A group that joins this molecule here and was part of another molecule in the previous panel (CO2 taken up
        as a carboxylate) keeps the side each of its atoms had there: mirrored across its new bond when that fits better."""
        mol = self.mol[sid]
        for c in mol.idx:
            if c in rmol.idx:
                continue
            for p in mol.nb_maps(c):
                if p not in rmol.idx or frozenset((mol.idx[p], mol.idx[c])) in mol.ring_bonds:
                    continue
                group, stack = {c}, [c]
                while stack:
                    for n in mol.nb_maps(stack.pop()):
                        if n != p and n not in group:
                            group.add(n)
                            stack.append(n)
                was = {m: self.came_from(sid, m) for m in group}
                if (len(group) < 3 or any(m in rmol.idx or was[m] is None or m not in pos for m in group)
                        or any(mol.idx[m] in mol.stereogenic for m in group)):
                    continue
                (px, py), (cx, cy) = pos[p], pos[c]
                ux, uy = cx - px, cy - py
                n2 = ux * ux + uy * uy or 1.0
                def mirror(q):
                    t = ((q[0] - px) * ux + (q[1] - py) * uy) / n2
                    fx, fy = px + t * ux, py + t * uy
                    return (2 * fx - q[0], 2 * fy - q[1])
                def miss(at):
                    return sum(adiff(ang(at[m][0] - at[c][0], at[m][1] - at[c][1]),
                                     ang(was[m][0] - was[c][0], was[m][1] - was[c][1])) for m in group if m != c)
                flipped = {m: mirror(pos[m]) for m in group}
                if miss(flipped) < miss(pos) - 1e-6:
                    pos.update(flipped)
        return pos

    def kept_shape(self, sid, was):
        """The places the atoms had, when every atom of this molecule stood in the earlier panel, each bond there is a
        bond length and a double bond's E/Z needs the smaller side of one end turned over that bond (the CH3 of
        crotonaldehyde to where the leaving OH stood): then its own depiction would be tilted to fit.  None otherwise
        (refit then lays the depiction over the places)."""
        sp, mol = self.sp[sid], self.mol[sid]
        if mol.ring_bonds or any(m not in was for m in mol.idx):
            return None
        pos = {mol.idx[m]: p for m, p in was.items() if m in mol.idx}
        if any(abs(dist(pos[i], pos[j]) - 1.0) > 0.45 for i, j in map(tuple, mol.order)):
            return None
        want = _stereo_wanted(mol)
        if not want:
            return None
        turned = []
        for _ in range(len(want) + 1):
            got = _stereo_drawn(mol, pos)
            wrong = [e for e, c in want.items() if got.get(e) not in (None, c)]
            if not wrong:
                if not turned:
                    return None
                self.notes += ['%s: kept the places of the earlier panel; turned %s over the %d=%d bond for its E/Z' % t
                               for t in turned]
                _, chain = depict(sp)
                self.chain[sid] = chain
                return {mol.map[i]: p for i, p in pos.items()}
            a, b = tuple(wrong[0])
            sides = []
            for end, other in ((a, b), (b, a)):
                atoms = set()
                for n in mol.adj[end]:
                    if n != other:
                        atoms |= set(mol.subtree(n, end))
                sides.append((len(atoms), end, other, atoms))
            _, end, other, atoms = min(sides, key=lambda t: t[0])
            turned.append((sid, ', '.join(str(mol.map[k]) for k in sorted(atoms)), mol.map[end], mol.map[other]))
            (px, py), (qx, qy) = pos[end], pos[other]
            ux, uy = qx - px, qy - py
            n2 = ux * ux + uy * uy or 1.0
            for k in atoms:
                x, y = pos[k]
                t = ((x - px) * ux + (y - py) * uy) / n2
                pos[k] = (2 * (px + t * ux) - x, 2 * (py + t * uy) - y)
        return None

    def refit(self, sid, target):
        """This molecule's own depiction (from this panel's bonds, not the shared one), turned (and mirrored if that fits
        better) and moved onto the target points."""
        sp = self.sp[sid]
        shape, chain = depict(sp)
        shape = transform(shape, sp['rotate'], False, sp['flip'])
        self.chain[sid] = chain
        keys = [m for m in target if m in shape]
        if sp.get('polymer'):
            ca = tuple(sum(shape[m][k] for m in keys) / len(keys) for k in (0, 1)) if keys else (0.0, 0.0)
            cb = tuple(sum(target[m][k] for m in keys) / len(keys) for k in (0, 1)) if keys else (0.0, 0.0)
            return {m: (x - ca[0] + cb[0], y - ca[1] + cb[1]) for m, (x, y) in shape.items()}
        best = None
        for mirror in (False, True):
            src = {m: (x, -y if mirror else y) for m, (x, y) in shape.items()}
            ca = tuple(sum(src[m][k] for m in keys) / len(keys) for k in (0, 1))
            cb = tuple(sum(target[m][k] for m in keys) / len(keys) for k in (0, 1))
            sx = sum((src[m][0] - ca[0]) * (target[m][1] - cb[1]) - (src[m][1] - ca[1]) * (target[m][0] - cb[0]) for m in keys)
            cx = sum((src[m][0] - ca[0]) * (target[m][0] - cb[0]) + (src[m][1] - ca[1]) * (target[m][1] - cb[1]) for m in keys)
            t = math.atan2(sx, cx)
            c, s = math.cos(t), math.sin(t)
            out = {m: (cb[0] + (x - ca[0]) * c - (y - ca[1]) * s, cb[1] + (x - ca[0]) * s + (y - ca[1]) * c) for m, (x, y) in src.items()}
            err = sum(dist(out[m], target[m]) ** 2 for m in keys)
            if best is None or err < best[0] - 1e-9:
                best = (err, out)
        # a molecule laid over its earlier places keeps that turn when a curved arrow reaches another molecule from it:
        # turning it would break the room the arrow has to its partner
        return best[1] if sp['xy'] or self.arrow_ends_to_others(sid) else straighten(self.mol[sid], best[1])

    def arrow_ends_to_others(self, sid):
        """The atoms (maps) of this molecule at the ends of curved arrows that reach another molecule in its panel
        (a forming bond between two molecules counts both of its atoms)."""
        out = set()
        for ar in self.panels[self.pidx[self.sp[sid]['panel']]]['arrows']:
            pairs = []
            for e in (ar['from'], ar['to']):
                for m in e.get('members') or [e]:
                    pairs += [(m['sid'], m['atom'])] + ([(m['sid'], m['atom2'])] if m.get('atom2') is not None else [])
            if len({x for x, _ in pairs}) > 1:
                out.update(a for x, a in pairs if x == sid)
        return out

    def assign_slots(self, sid, r, fixed, free, pos, old):
        rp = pos[r]
        fdirs = [ang(pos[n][0] - rp[0], pos[n][1] - rp[1]) for n in fixed]
        cands = slot_dirs(fdirs, len(free))
        if len(fdirs) == 3 and len(free) == 1:          # a fourth bond on a trigonal atom: any of its wide gaps
            cands = [(st + g / 2.0) % 360 for st, g in gaps(fdirs) if g >= 100] or cands
        if len(cands) < len(free):
            cands = cands + [(c + 180.0) % 360 for c in cands]
        cand_sets = [cands]
        if len(fdirs) == 1 and len(free) == 3:          # the four-bond layout, turning either way
            cand_sets.append(slot_dirs(fdirs, 3, -1))
        pid = self.sp[sid]['panel']
        panel = self.panels[self.pidx[pid]]
        prefer = {}
        for n in free:
            if n in old:
                prefer[n] = [(ang(old[n][0] - rp[0], old[n][1] - rp[1]), 0.3)]
            else:
                came = self.came_from(sid, n)
                if came is not None:
                    prefer[n] = [(ang(came[0] - rp[0], came[1] - rp[1]), 1.0)]
            base = self.base_of(sid, n)
            if base is not None:
                prefer.setdefault(n, []).append((ang(base[0] - rp[0], base[1] - rp[1]), 1.0))
        others = [p for p, _ in self.panel_points(pid, skip=sid)] + [pos[m] for m in pos if m != r]
        for key in panel['species']:               # molecules not placed yet will take the place they had before
            other = '%s.%s' % (pid, key)
            if other != sid and other not in self.xy and self.reference(other):
                others += [p for p, _ in self.points_of(self.reference(other), self.xy[self.reference(other)])]
        mol = self.mol[sid]
        sign_at = mol.atoms[mol.idx[r]] if _text_sign(mol.atoms[mol.idx[r]]) else None
        best = None
        for perm in (p for cs in cand_sets for p in itertools.permutations(cs, len(free))):
            cost = 0.0
            dirs = dict(zip(free, perm))
            for n, dg in dirs.items():
                for want, w in prefer.get(n, []):
                    cost += w * adiff(dg, want)
                p = add(rp, vec(dg))
                for q in others:
                    d = dist(p, q)
                    if d < 0.9:
                        cost += 200.0 * (0.9 - d)
            alld = dict(zip(fixed, fdirs))
            alld.update(dirs)
            if sign_at is not None and len(alld) == len(mol.nb_maps(r)):
                cost += 1000.0 * sign_seat(sign_at, list(alld.values()))    # the turn that leaves the sign a raised seat
            for ar in panel['arrows']:
                ends = [e for e in (ar['from'], ar['to']) if e['sid'] == sid and e['atom2'] is not None and r in (e['atom'], e['atom2'])]
                if len(ends) == 2:
                    x = ends[0]['atom2'] if ends[0]['atom'] == r else ends[0]['atom']
                    y = ends[1]['atom2'] if ends[1]['atom'] == r else ends[1]['atom']
                    if x in alld and y in alld:
                        a1, a2 = alld[x], alld[y]
                        span = (a2 - a1) % 360.0
                        lo, size = (a1, span) if span <= 180 else (a2, 360.0 - span)
                        between = [n for n, d in alld.items() if n not in (x, y) and 0 < (d - lo) % 360.0 < size]
                        if between:
                            cost += 100.0
            if best is None or cost < best[0] - 1e-9:
                best = (cost, dirs)
        for n, dg in best[1].items():
            pos[n] = add(rp, vec(dg))
            self.grow_new(sid, n, r, dg, pos)

    def grow_new(self, sid, n, parent, dg, pos):
        """Place the not-yet-placed atoms behind n (a group that is new here) as a zigzag pointing along dg."""
        mol = self.mol[sid]
        ipos = {mol.idx[m]: p for m, p in pos.items()}
        _grow(mol, mol.idx[n], mol.idx[parent], dg, ipos)
        for i, p in ipos.items():
            pos.setdefault(mol.map[i], p)

    def came_from(self, sid, m):
        """Where atom m was in the previous panel when it belonged to another molecule there."""
        sp = self.sp[sid]
        prev = self.prev_panel.get(sp['panel'])
        if prev is None:
            return None
        for key in self.panels[self.pidx[prev]]['species']:
            other = '%s.%s' % (prev, key)
            if key != sp['key'] and other in self.xy and m in self.xy[other]:
                return self.xy[other][m]
        return None

    def base_of(self, sid, m):
        """For an H that a curved arrow of this panel takes (arrow ending at it from another molecule): where that arrow starts."""
        sp = self.sp[sid]
        if self.mol[sid].atoms[self.mol[sid].idx[m]]['symbol'] != 'H':
            return None
        for ar in self.panels[self.pidx[sp['panel']]]['arrows']:
            t, f = ar['to'], ar['from']
            if t['sid'] == sid and t['atom'] == m and t['atom2'] is None and f['sid'] != sid and f['sid'] in self.xy:
                return self.xy[f['sid']][f['atom']]
        return None

    # ---- contacts between molecules of a panel
    def contacts(self, pid):
        """[(sid_a, end_a, sid_b, end_b, weight)] with end = (map, map2 or None)."""
        panel = self.panels[self.pidx[pid]]
        out = []
        nxt = self.next_panel.get(pid)
        if nxt is not None:
            where = {}
            for key in panel['species']:
                sid = '%s.%s' % (pid, key)
                for m in self.mol[sid].idx:
                    where.setdefault(m, sid)
            for key in self.panels[self.pidx[nxt]]['species']:
                nmol = self.mol['%s.%s' % (nxt, key)]
                for e in nmol.order:
                    a, b = (nmol.map[i] for i in e)
                    sa, sb = where.get(a), where.get(b)
                    if sa and sb and sa != sb:
                        out.append((sa, (a, None), sb, (b, None), 3.0))
        for ar in panel['arrows']:
            f, t = ar['from'], ar['to']
            # a forming bond the tail's molecule takes part in: below (forming), whichever atom is the end's own
            if f['sid'] != t['sid'] and not any(m['sid'] == f['sid'] for m in t.get('members') or ()):
                w = 2.0 if f['atom2'] is None and t['atom2'] is None else 1.0
                out.append((f['sid'], (f['atom'], f['atom2']), t['sid'], (t['atom'], t['atom2']), w))
        for h in panel['hbonds']:
            if h[0]['sid'] != h[1]['sid']:
                out.append((h[0]['sid'], (h[0]['atom'], None), h[1]['sid'], (h[1]['atom'], None), HBOND_WEIGHT))
        have = {frozenset(((sa, ea), (sb, eb))) for sa, ea, sb, eb, _ in out}
        forming = []                # bonds an arrow forms between two molecules, whichever atom it lists first
        for ar in panel['arrows']:
            ms = ar['to'].get('members') or []
            if len(ms) == 2 and ms[0]['sid'] != ms[1]['sid']:
                forming.append((ms[0]['sid'], ms[0]['atom'], ms[1]['sid'], ms[1]['atom']))
        for sa, ma, sb, mb in self.open_gaps(pid) + forming:
            if frozenset(((sa, (ma, None)), (sb, (mb, None)))) not in have:
                out.append((sa, (ma, None), sb, (mb, None), 3.0))
                have.add(frozenset(((sa, (ma, None)), (sb, (mb, None)))))
        return out

    def end_point(self, sid, end, xy):
        m, m2 = end
        if m2 is None:
            return xy[m]
        return ((xy[m][0] + xy[m2][0]) / 2.0, (xy[m][1] + xy[m2][1]) / 2.0)

    def open_dirs(self, sid, end, xy):
        """Free directions at a contact end: bisectors of the gaps between its bonds (an atom), or the bond's normals."""
        mol = self.mol[sid]
        m, m2 = end
        if m2 is not None:
            a, b = xy[m], xy[m2]
            d = ang(b[0] - a[0], b[1] - a[1])
            return [(d + 90) % 360, (d - 90) % 360]
        p = xy[m]
        dirs = [ang(xy[n][0] - p[0], xy[n][1] - p[1]) for n in mol.nb_maps(m) if n in xy]
        if not dirs:
            return None
        if len(dirs) == 1:
            return [(dirs[0] + 180.0) % 360]
        gs = gaps(dirs)
        top = max(g for _, g in gs)
        return [(s + g / 2.0) % 360 for s, g in gs if g >= top - 1.0]

    def contact_dist(self, sid_a, end_a, sid_b, end_b):
        n = 0
        for sid, (m, m2) in ((sid_a, end_a), (sid_b, end_b)):
            if m2 is None and self.mol[sid].labeled(self.mol[sid].idx[m]):
                n += 1
        ends = {(sid_a, m) for m in end_a if m is not None} | {(sid_b, m) for m in end_b if m is not None}
        def refs(ar):                            # the atoms an arrow joins (both atoms of a forming bond it points to)
            return {(r['sid'], r[k]) for e in (ar['from'], ar['to']) for r in (e.get('members') or [e])
                    for k in ('atom', 'atom2') if r[k] is not None}
        hook = any(ar.get('electrons') == 1 and {sid_a, sid_b} <= {s for s, _ in refs(ar)} and refs(ar) & ends
                   for ar in self.panels[self.pidx[self.sp[sid_a]['panel']]]['arrows'])
        return CONTACT_BASE + 0.2 * n + (FISHHOOK_ROOM if hook else 0.0)

    def open_gaps(self, pid):
        """[(sid_a, map_a, sid_b, map_b)]: forming bonds between two molecules whose arrows point at the middle of the
        gap (fishhooks, or a pair from a bond whose atoms are both outside the gap), not at a receiving atom."""
        import specutil
        out = []
        for ar in self.panels[self.pidx[pid]]['arrows']:
            if not ar['to'].get('members'):
                continue
            _, ends = specutil.arrow_chord(ar)
            if len(ends) != 2 or ends[0][0] == ends[1][0]:
                continue
            g = (*ends[0], *ends[1])
            if g not in out:
                out.append(g)
        return out

    def pair_misread(self, sid, xy):
        """True when a third atom of the panel would occupy the middle of a forming bond."""
        pid = self.sp[sid]['panel']
        for sa, ma, sb, mb in self.open_gaps(pid):
            if sid not in (sa, sb):
                continue
            (sid_, m), (osid, om) = ((sa, ma), (sb, mb)) if sa == sid else ((sb, mb), (sa, ma))
            if osid not in self.xy:
                continue
            p, q = xy[m], self.xy[osid][om]
            mid = ((p[0] + q[0]) / 2.0, (p[1] + q[1]) / 2.0)
            own = dist(p, q) / 2.0
            others = [v for k, v in xy.items() if k != m]
            others += [v for s, pos in self.xy.items() if s != sid and self.sp[s]['panel'] == pid
                       for k, v in pos.items() if (s, k) != (osid, om)]
            if others and min(dist(mid, v) for v in others) < own:
                return True
        return False

    def place_by_contact(self, sid, links):
        """links: [(my_end, other_sid, other_end, weight)].  Returns the best placement {map: (x, y)}."""
        sp = self.sp[sid]
        shape, chain = self.shape(sid)
        self.chain[sid] = chain
        shape = transform(shape, sp['rotate'], False, sp['flip'])
        fixed_orientation = bool(sp['flip']) or bool(sp['rotate'])
        # a molecule drawn in an earlier panel starts from that drawing: turns and mirror images away from it cost
        ref = self.earlier(sid) if self.orient and sp['panel'] not in self.orient_off and not fixed_orientation else None
        if ref is not None:
            chain = self.chain.get(sid)
            shape = self.derive(sid, ref)
            self.chain[sid] = chain or self.chain.get(sid, [])
        links = sorted(links, key=lambda l: -l[3])
        my_end, osid, oend, weight = links[0]
        apt = self.end_point(osid, oend, self.xy[osid])
        ua = self.open_dirs(osid, oend, self.xy[osid])
        d = self.contact_dist(osid, oend, sid, my_end)
        pid = sp['panel']
        other_ink = self.panel_ink(pid, skip=sid)
        partner_ink = self.ink(osid, self.xy[osid])
        placed_sids = [o for o in ('%s.%s' % (pid, k) for k in self.panels[self.pidx[pid]]['species']) if o in self.xy and o != sid]
        base_box = self.bbox(placed_sids) if placed_sids else None
        best = None
        rots = [0] if fixed_orientation else list(range(0, 360, 30))
        mirrors = [False] if fixed_orientation else [False, True]
        for rot in rots:
            for mirror in mirrors:
                cand = transform(shape, rot, mirror)
                ub = self.open_dirs(sid, my_end, cand)
                if ub is None:                      # a lone atom (ion, water O): any side; sit in front of the partner
                    ub = [(ua[0] + 180.0) % 360] if ua else [90.0]
                for ub_dir in ub:
                    bpt = self.end_point(sid, my_end, cand)
                    target = add(apt, vec(ub_dir), -d)
                    shift = (target[0] - bpt[0], target[1] - bpt[1])
                    xy = {m: (x + shift[0], y + shift[1]) for m, (x, y) in cand.items()}
                    score = 0.0
                    if ua:
                        face = ang(target[0] - apt[0], target[1] - apt[1])
                        score += 1.0 * min(adiff(face, u) for u in ua)
                    t = rot % 180
                    score += 2.0 * min(t, 180 - t)
                    if ref is not None:
                        score += ORIENT_TURN * min(rot, 360 - rot) / 180.0 + (ORIENT_TURN if mirror else 0.0)
                    score += 300.0 * self.shortfall(sid, xy, other_ink)
                    ex = self.expanded(sid, xy)
                    mine = [self.label_box(sid, m, ex) for m in ex]
                    for my2, osid2, oend2, w in links[1:]:
                        want = self.contact_dist(osid2, oend2, sid, my2)
                        got = dist(self.end_point(sid, my2, xy), self.end_point(osid2, oend2, self.xy[osid2]))
                        score += 10.0 * w * abs(got - want)
                    if base_box:
                        xs = [b[0] for b in mine] + [b[2] for b in mine] + [base_box[0], base_box[2]]
                        ys = [b[1] for b in mine] + [b[3] for b in mine] + [base_box[1], base_box[3]]
                        score += 1.5 * (max(xs) - min(xs)) * (max(ys) - min(ys)) ** 0.5
                    mol = self.mol[sid]
                    for m in sp['residue']:
                        i = mol.idx[m]
                        if mol.adj[i]:                  # a residue label reads beside its root: avoid a vertical root bond
                            q = xy[mol.map[mol.adj[i][0]]]
                            dv = ang(xy[m][0] - q[0], xy[m][1] - q[1])
                            if min(adiff(dv, 90), adiff(dv, 270)) < 20:
                                score += 40.0
                    key = (round(score, 6), rot, mirror)
                    if best is None or key < best[0]:
                        best = (key, xy, ub_dir)
        xy, ub_dir = best[1], best[2]
        if sid in self.unhanded and ref is not None:
            # set aside for its earlier drawing, it cannot keep that drawing's way round at its partners either: it
            # takes back its hand coordinates (place lays them over these places)
            maps = [m for m in skeleton_maps(self.mol[sid], self.mol[ref]) if m in self.xy[ref]]
            _, deg, mirrored, _ = orientation({m: xy[m] for m in maps}, {m: self.xy[ref][m] for m in maps})
            if mirrored or deg > ORIENT_DEG:
                self.sp[sid] = self.spec['species_by_id'][sid]
                self.unhanded.discard(sid)
                self.deviant.add(sid)
                self.notes.append('%s: at its partners it cannot stand as %s does; hand coordinates kept' % (sid, ref))
                return xy
        # two an arrow or a forming bond joins: where their letters or bonds come within SPECIES_GAP of each other
        # (a written CH3 facing its attacker), the molecule steps out along the same line, by at most one bond length,
        # into no more crowding than it had
        if weight != HBOND_WEIGHT and self.shortfall(sid, xy, partner_ink) > 1e-9:
            base = self.shortfall(sid, xy, other_ink)
            for k in range(1, 11):
                out = vec(ub_dir)
                moved = {m: (x - out[0] * k / 10.0, y - out[1] * k / 10.0) for m, (x, y) in xy.items()}
                if self.shortfall(sid, moved, partner_ink) <= 1e-9 and self.shortfall(sid, moved, other_ink) <= base + 1e-9:
                    return moved
        return xy

    def crowding(self, sid):
        """A function xy -> how much this molecule, placed at xy, runs into what stands in its panel (atoms, bonds, label
        boxes, frames it is not in); 0 when it is clear."""
        sp = self.sp[sid]
        other_ink = self.panel_ink(sp['panel'], skip=sid)
        # frames drawn around groups of this panel that this species is not in: stay clear of them (and out of them)
        frames = []
        for fr in self.panels[self.pidx[sp['panel']]].get('boxes') or []:
            fs = ['%s.%s' % (sp['panel'], k) for k in fr['species']]
            if sid not in fs and all(o in self.xy for o in fs):
                b = self.bbox(fs)
                frames.append((b[0] - fr['pad'] - 0.3, b[1] - fr['pad'] - 0.3, b[2] + fr['pad'] + 0.3, b[3] + fr['pad'] + 0.3))

        def measure(xy):
            coll = self.shortfall(sid, xy, other_ink)
            ex = self.expanded(sid, xy)
            for b1 in (self.label_box(sid, m, ex) for m in ex):
                for b2 in frames:
                    ox = min(b1[2], b2[2]) - max(b1[0], b2[0])
                    oy = min(b1[3], b2[3]) - max(b1[1], b2[1])
                    if ox > 0 and oy > 0:
                        coll += 1.0 + ox * oy
            return coll
        return measure

    def follow_contact(self, sid, xy, links):
        """A molecule kept where it stood in an earlier panel (derive) follows the atom it touches there (a hydrogen
        bond's H, an arrow's end) when that atom has moved since: shifted as that atom was, keeping its side, or, where
        that runs into what is placed, turned and shifted as that atom and the atoms bonded to it were.  links:
        [(my_end, other_sid, other_end, weight)], the strongest first.  A molecule the spec places (offset, xy, near)
        stays as placed."""
        sp = self.sp[sid]
        if sp.get('offset') or sp['xy'] or sp['near'] is not None:
            return xy
        if sid in self.unhanded:
            return self.place_by_contact(sid, links)     # its hand coordinates set aside: seated at its partners
        ref_panel = self.sp[self.reference(sid)]['panel']
        for _, osid, oend, _ in sorted(links, key=lambda l: -l[3]):
            oref = '%s.%s' % (ref_panel, self.sp[osid]['key'])
            m = oend[0]
            if oref not in self.xy or m not in self.xy[oref] or m not in self.xy[osid]:
                continue
            if dist(self.xy[oref][m], self.xy[osid][m]) <= 0.3:
                return xy
            dx, dy = self.xy[osid][m][0] - self.xy[oref][m][0], self.xy[osid][m][1] - self.xy[oref][m][1]
            shifted = {k: (p[0] + dx, p[1] + dy) for k, p in xy.items()}
            if self.shortfall(sid, shifted, self.panel_ink(self.sp[sid]['panel'], skip=sid)) <= 1e-9:
                return shifted
            if self.orient and sp['panel'] not in self.orient_off:
                # keeping orientation: seated at its partners, turns away from the earlier drawing priced
                return self.place_by_contact(sid, links)
            pts = [m] + [n for n in self.mol[osid].nb_maps(m) if n in self.xy[oref] and n in self.xy[osid]]
            go = rigid_fit({k: self.xy[oref][k] for k in pts}, {k: self.xy[osid][k] for k in pts})
            return {k: go(p) for k, p in xy.items()}
        return xy

    def hbond_ends(self, sid):
        """(own atoms, {other species: atoms}) at the two ends of sid's hydrogen bonds to other molecules."""
        own, ends = set(), {}
        for a, b in self.panels[self.pidx[self.sp[sid]['panel']]]['hbonds']:
            for x, y in ((a, b), (b, a)):
                if x['sid'] == sid and y['sid'] != sid:
                    own.add(x['atom'])
                    ends.setdefault(y['sid'], set()).add(y['atom'])
        return own, ends

    def clear_of_panel(self, sid, xy, pads=False, hbond_ends=False):
        """A molecule kept where it stood in another panel (derive) moves only when it now stands closer than SPECIES_GAP
        to what is placed in this panel: the shortest shift (0.1 to 2 bonds, every 30 degrees) that clears it, else the
        one that leaves it least short.  pads: count the dots of reacting pairs (see ink).  hbond_ends: the two end atoms
        of a hydrogen bond to another molecule are left out, as check_rules.det_species_gap leaves them out."""
        pid = self.sp[sid]['panel']
        own, ends = self.hbond_ends(sid) if hbond_ends else (set(), {})
        other = self.panel_ink(pid, skip=sid, pads=pads, ends=ends)
        if self.shortfall(sid, xy, other, pads, own) <= 1e-9:
            return xy
        best = None
        for k in range(1, 21):
            d = k / 10.0
            for dg in range(0, 360, 30):
                u = vec(dg)
                moved = {m: (x + u[0] * d, y + u[1] * d) for m, (x, y) in xy.items()}
                short = self.shortfall(sid, moved, other, pads, own)
                key = (round(short, 6), d)
                if best is None or key < best[0]:
                    best = (key, moved)
            if best[0][0] <= 1e-9:
                break
        return best[1]

    def place_near(self, sid):
        sp = self.sp[sid]
        near = sp['near']
        osid = '%s.%s' % (sp['panel'], near['species'])
        if osid not in self.xy:
            return None
        shape, chain = self.shape(sid)
        self.chain[sid] = chain
        shape = transform(shape, sp['rotate'], False, sp['flip'])
        cx = sum(p[0] for p in shape.values()) / len(shape)
        cy = sum(p[1] for p in shape.values()) / len(shape)
        apt = self.xy[osid][near['atom']]
        d = float(near['dist']) if near.get('dist') is not None else NEAR_DIST
        dirs, dists = near_candidates(near.get('dir'), d)
        crowd = self.crowding(sid)
        best = None
        for k, dg in enumerate(dirs):
            for j, dd0 in enumerate(dists):
                c = add(apt, vec(dg), dd0)
                xy = {m: (x - cx + c[0], y - cy + c[1]) for m, (x, y) in shape.items()}
                coll = crowd(xy)
                # the asked place if it is free, else the free place nearest to it (direction steps count with distance steps)
                key = (coll > 1e-9, k + j, k, round(coll, 6))
                if best is None or key < best[0]:
                    best = (key, xy, dg, dd0)
        if best[0][1] > 0 and near.get('dir') is not None:
            self.notes.append('%s: the place asked by "near" (%.0f degrees, %.2f) is taken; put at %.0f degrees, %.2f'
                              % (sid, float(near['dir']), d, best[2] % 360.0, best[3]))
        return best[1]

    def place_free(self, sid):
        sp = self.sp[sid]
        shape, chain = self.shape(sid)
        self.chain[sid] = chain
        shape = transform(shape, sp['rotate'], False, sp['flip'])
        pid = sp['panel']
        placed = [o for o in ('%s.%s' % (pid, k) for k in self.panels[self.pidx[pid]]['species']) if o in self.xy and o != sid]
        tmp = dict(shape)
        self.xy[sid] = tmp
        box = self.bbox([sid])
        del self.xy[sid]
        if not placed:
            return {m: (x - box[0], y) for m, (x, y) in shape.items()}
        pb = self.bbox(placed)
        dx = pb[2] + 1.0 - box[0]
        dy = (pb[1] + pb[3]) / 2.0 - (box[1] + box[3]) / 2.0
        return {m: (x + dx, y + dy) for m, (x, y) in shape.items()}

    # ---- the whole figure
    def run(self):
        """The layout (arrange).  Where keeping the molecules the way round they stand in earlier panels (align_hand,
        settle's orientation term) made a panel's settle estimate worse than the layout without it, those panels are
        laid out again without it."""
        if not self.orient or self.orient_off or self.whole:
            return self._run()                 # a layout of the search itself, or one asked without it
        key = _spec_key(self.spec)
        if key in _ORIENT_CHOICE:
            # the drawing's retries lay the same input out again: the panels keep the ways the search chose
            off, whole, notes = _ORIENT_CHOICE[key]
            final = Layout(self.spec, orient_off=off, whole=whole)
            out = final._run()
            self.__dict__.update(final.__dict__)
            self.notes.extend(notes)
            return out
        base = Layout(self.spec, orient=False)
        best_out = base._run()
        best = base
        ids = [p['id'] for p in self.panels if p['species']]
        total = lambda lay: sum(lay.mismatch(pid) for pid in ids)
        chosen, tries = {}, 0
        # panel by panel in order, each tried molecule by molecule and as one piece with the panels before it as
        # chosen and the later ones as given; a way is kept when no panel's estimate grows over the layout as given
        # and the molecules stand nearer the earlier panels' way round
        for pid in ids:
            if best.mismatch(pid) < 1e-6:
                continue
            pick = None
            for way in ('molecules', 'whole'):
                if tries >= ORIENT_TRIES:
                    break
                tries += 1
                trial = dict(chosen, **{pid: way})
                lay = Layout(self.spec, orient_off=set(ids) - set(trial), whole={q for q, w in trial.items() if w == 'whole'})
                out = lay._run()
                if lay.orient_used and all(lay.panel_est.get(q, 0.0) <= base.panel_est.get(q, 0.0) + ORIENT_SLACK for q in ids) \
                        and total(lay) < total(best) - 1e-6:
                    best, best_out, pick = lay, out, trial
            if pick is not None:
                chosen = pick
        off = set(ids) - set(chosen)
        whole = {q for q, w in chosen.items() if w == 'whole'}
        notes = ['panel %s: kept the way round of the earlier panels (%s; turned %.2f -> %.2f)'
                 % (q, chosen[q], base.mismatch(q), best.mismatch(q)) for q in sorted(chosen)]
        _ORIENT_CHOICE[key] = (off, whole, notes)
        while len(_ORIENT_CHOICE) > 20:
            _ORIENT_CHOICE.popitem(last=False)
        self.__dict__.update(best.__dict__)
        self.notes.extend(notes)
        return best_out

    def _run(self):
        order = [p['id'] for p in self.panels]
        for pid in order:
            panel = self.panels[self.pidx[pid]]
            keys = panel['species']
            if not keys:
                continue
            self.align_hand(pid)
            anchor = '%s.%s' % (pid, keys[0])
            ref = self.reference(anchor)
            self.place(anchor, self.derive(anchor, ref) if ref else self.history(anchor) or self.anchor_frame(anchor))
            if not ref:
                self.fold_forming(anchor)
            # partners joined by contacts, nearest first
            links = self.contacts(pid)
            for _ in range(len(keys)):
                progress = False
                for key in keys[1:]:
                    sid = '%s.%s' % (pid, key)
                    if sid in self.xy:
                        continue
                    mine = []
                    for sa, ea, sb, eb, w in links:
                        if sa == sid and sb in self.xy:
                            mine.append((ea, sb, eb, w))
                        elif sb == sid and sa in self.xy:
                            mine.append((eb, sa, ea, w))
                    if not mine:
                        continue
                    ref = self.reference(sid)
                    # the retry that brings a molecule an arrow joins next to the arrow's other end places it there,
                    # also where it would keep its place from an earlier panel; it waits for that other molecule
                    if self.sp[sid]['near'] is not None and self.sp[sid].get('near_retry'):
                        near = self.place_near(sid)
                        if near is not None:
                            self.place(sid, near)
                            progress = True
                        continue
                    if ref and self.pidx[self.sp[ref]['panel']] < self.pidx[pid]:
                        kept = self.derive(sid, ref)
                        followed = self.follow_contact(sid, kept, mine)
                        if followed is not kept and self.shortfall(sid, followed, self.panel_ink(pid, skip=sid)) > 1e-9:
                            followed = self.place_by_contact(sid, mine)    # turned with its contact it runs into others
                        elif self.pair_misread(sid, followed):
                            followed = self.place_by_contact(sid, mine)    # its arrow's head would point at a third atom
                        self.place(sid, self.clear_of_panel(sid, followed))
                    else:
                        was = self.history(sid)
                        if was is not None and self.pair_misread(sid, was):
                            was = None                                 # its arrow's head would point at a third atom
                        elif was is not None and any(
                                dist(was[m], self.xy[o][om]) > self.contact_dist(o, (om, None), sid, (m, None)) + 1.0
                                for sa, ma, sb, mb in self.open_gaps(pid)
                                for s_, m, o, om in ((sa, ma, sb, mb), (sb, mb, sa, ma)) if s_ == sid and o in self.xy):
                            was = None          # where it stood is far from the partner it forms a bond with (open gap)
                        self.place(sid, was or self.place_by_contact(sid, mine))
                    progress = True
                if not progress:
                    break
            self.turn_whole(pid)
        for _ in range(2):
            for pid in order:
                for key in self.panels[self.pidx[pid]]['species']:
                    sid = '%s.%s' % (pid, key)
                    if sid in self.xy:
                        continue
                    ref = self.reference(sid)
                    if ref and not self.sp[sid].get('near_retry'):
                        self.place(sid, self.clear_of_panel(sid, self.derive(sid, ref)))
                    elif self.sp[sid]['near'] is not None:
                        xy = self.place_near(sid)
                        if xy is not None:
                            self.place(sid, xy)
        for pid in order:
            for key in self.panels[self.pidx[pid]]['species']:
                sid = '%s.%s' % (pid, key)
                if sid not in self.xy:
                    ref = self.reference(sid)
                    self.place(sid, self.clear_of_panel(sid, self.derive(sid, ref)) if ref else self.history(sid) or self.place_free(sid))
        self.fit_intra_hbonds()
        self.iupac_hbond_spacing()
        from layout_repair import untangle_letters     # a molecule's letters against its own letters and bonds
        untangle_letters(self)
        from layout_repair import raise_signs          # a charge sign the bonds would push below its symbol
        raise_signs(self)
        from layout_repair import seat_satellites     # residues held only by hydrogen bonds, where a dotted line crosses
        seat_satellites(self)
        from settle import settle      # one score for every panel decides the last places
        settle(self)
        was, notes = {s: dict(xy) for s, xy in self.xy.items()}, list(self.notes)
        crossings = {p['id']: self.hbond_crossings(p['id']) for p in self.panels}
        if self.fit_intra_hbonds(regularize=True):
            # the redrawn chain's panel settled again round it, kept when that panel's estimate does not grow, no more
            # dotted lines cross bonds and no other molecule moves more than RESETTLE_MOVE (else the panel stands as
            # first settled); the orientation search (run) compares the layouts as first settled
            est = dict(self.panel_est)
            settle(self)
            for p in self.panels:
                pid = p['id']
                moved = max([dist(self.xy[s][m], was[s][m]) for s in was if self.sp[s]['panel'] == pid
                             and not any(n.startswith(s + ': drawn at 120') for n in self.notes) for m in was[s]] or [0.0])
                if self.panel_est.get(pid, 0.0) > est.get(pid, 0.0) + 1e-6 or self.hbond_crossings(pid) > crossings[pid] \
                        or moved > RESETTLE_MOVE:
                    self.xy.update({s: was[s] for s in was if self.sp[s]['panel'] == pid})
                    self.notes = [n for n in self.notes if n in notes or not (n.startswith(pid + '.') or n.startswith('panel %s:' % pid))]
            self.panel_est = est
        self.snap_substituents()
        self.face_partners()
        self.project_views()
        # The full-size number following an element (O3) cannot sit between
        # two bonds opening to the right in a cyclic transition state.
        for sid, xy in self.xy.items():
            sp = self.sp[sid]
            if not sp.get('ts') or sp['xy'] or sp['rotate'] or sp['flip'] or sp['offset'] or not sp['label'] \
                    or len(self.panels[self.pidx[sp['panel']]]['species']) != 1:
                continue
            mol = self.mol[sid]
            numbered = [m for m, name in sp['label'].items() if mol.in_ring[mol.idx[m]] and _octet().NUMBERED.fullmatch(name)]

            def blocked(pos):
                count = 0
                for m in numbered:
                    x, y = pos[m]
                    dy = [q[1] - y for j in mol.adj[mol.idx[m]] if (q := pos[mol.map[j]])[0] - x > 0.3 * dist(pos[m], q)]
                    if dy and min(dy) <= 0 <= max(dy) and len(dy) >= 2:
                        count += 1
                return count

            if numbered and blocked(xy):
                turned = transform(xy, 180)
                if blocked(turned) < blocked(xy):
                    self.xy[sid] = turned
        # A single ring has no relative molecule placements to compare.
        # Rotating a distorted ring cannot repair its lengths. Leave those
        # rings to the structural candidates before moving their labels.
        from layout_repair import distorted_ring
        for pid, rank in self.spec.get('_choice', {}).items():
            panel = self.panels[self.pidx[pid]]
            if len(panel['species']) != 1 or pid in getattr(self, 'settle_found', {}):
                continue
            sid = '%s.%s' % (pid, next(iter(panel['species'])))
            sp, mol = self.sp[sid], self.mol[sid]
            if (sp['xy'] or sp['rotate'] or sp['flip'] or sp['offset'] or not any(mol.in_ring)
                    or distorted_ring(mol, self.xy[sid], self.style) or not any(mol.labeled(i) for i in range(mol.n))
                    or any('xy' in t for t in panel['texts'])):
                continue
            turns = (0, -30, 30, -90, 90, -60, 60, 180)
            choices = [(abs(a), {sid: transform(self.xy[sid], a)}) for a in turns]
            self.__dict__.setdefault('settle_found', {})[pid] = choices
            self.xy.update(choices[min(rank, len(choices) - 1)][1])
        return self.arrange()

    def project_views(self, panels=None):
        """Keep the same view for every independently generated candidate."""
        for panel in self.panels:
            if panels is not None and panel['id'] not in panels:
                continue
            for key in panel['species']:
                sid = panel['id'] + '.' + key
                sp = self.sp[sid]
                if sp.get('projection') or (sp.get('ts') and len(sp['xy']) >= 3):
                    import projections
                    self.xy[sid] = projections.place(sp, self.xy[sid])
                if sp.get('ts') and not sp.get('projection') and '1.5' in sp['bond_style'].values():
                    import projections
                    self.xy[sid] = projections.reserve_ink(sp, self.xy[sid], self.style)
            for eta in panel.get('eta', []):
                a, *rest = eta['atoms']
                sid, metal = a['sid'], eta['metal']
                if len(rest) != 1 or sid == metal['sid'] or self.sp[sid]['xy'] or self.sp[sid]['rotate']:
                    continue
                # A two-centre ligand faces the metal broadside. Preserve all
                # internal angles and stereo by rotating the entire ligand.
                xy = self.xy[sid]
                p, q = xy[a['atom']], xy[rest[0]['atom']]
                center = tuple((x + y) / 2 for x, y in zip(p, q))
                m = self.xy[metal['sid']][metal['atom']]
                theta = math.atan2(q[1]-p[1], q[0]-p[0]) - math.atan2(center[1]-m[1], center[0]-m[0])
                turn = (math.degrees(theta) % 180) - 90
                local = {k: (x-center[0], y-center[1]) for k, (x, y) in xy.items()}
                self.xy[sid] = {k: (x+center[0], y+center[1]) for k, (x, y) in transform(local, turn).items()}

    def face_partners(self):
        """An explicit H at an end of a curved arrow whose other end is on another molecule (an H a base takes) and
        whose bond points more than 90 degrees away from that end: the arrow comes round the H's atom and its head
        lands beside the bond, where a hook of that bond's electrons onto the atom also needs room.  The H is turned
        about its atom into the open gap (100 degrees or more between the atom's other bonds, not inside a ring) that
        faces the other end, as layout_repair._h_turns turns it after a drawing, and kept there only when it stands as
        far from every other atom of its panel as SNAP_CLEAR (or as it stood), its bond crosses no other bond and the
        panel's estimate does not grow."""
        import layout_repair as lr

        def cross(p1, p2, p3, p4):
            def o(a, b, c):
                return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
            return o(p1, p2, p3) * o(p1, p2, p4) < -1e-9 and o(p3, p4, p1) * o(p3, p4, p2) < -1e-9

        for p in self.panels:
            pid = p['id']
            for ar in p['arrows']:
                ends = list(dict.fromkeys((r['sid'], r[k]) for e in (ar['from'], ar['to']) for r in lr._ends(e)
                                          for k in ('atom', 'atom2') if r.get(k) is not None))
                for sid, m in ends:
                    sp, mol = self.sp.get(sid), self.mol.get(sid)
                    if mol is None or sid not in self.xy or m not in self.xy[sid] or sp.get('ts') or m in sp['xy']:
                        continue
                    i = mol.idx[m]
                    if not mol.is_h[i] or len(mol.adj[i]) != 1:
                        continue
                    others = [(s, q) for s, q in ends if s != sid and s in self.xy and q in self.xy[s]]
                    if not others:
                        continue
                    xy = self.xy[sid]
                    root = mol.map[mol.adj[i][0]]
                    c, t = xy[root], self.xy[others[0][0]][others[0][1]]
                    cur, want = ang(xy[m][0] - c[0], xy[m][1] - c[1]), ang(t[0] - c[0], t[1] - c[1])
                    if root in sp['xy'] or adiff(cur, want) <= 90:
                        continue
                    nbs = [q for q in mol.nb_maps(root) if q != m and q in xy]
                    dirs = {q: ang(xy[q][0] - c[0], xy[q][1] - c[1]) for q in nbs}
                    ring = [dirs[q] for q in nbs if frozenset((mol.idx[root], mol.idx[q])) in mol.ring_bonds]
                    inside = lambda st, g: g < 180 and any(adiff(st, a) < 1e-6 for a in ring) and \
                        any(adiff((st + g) % 360, a) < 1e-6 for a in ring)
                    mids = [(st + g / 2.0) % 360 for st, g in gaps(list(dirs.values())) if g >= 100 and not inside(st, g)] \
                        if len(dirs) > 1 else [(d + s) % 360 for d in dirs.values() for s in (120, -120)]
                    if not mids:
                        continue
                    best = min(mids, key=lambda d: adiff(d, want))
                    if adiff(best, cur) < 30:
                        continue
                    u, r = vec(best), dist(c, xy[m])
                    new = dict(xy)
                    new[m] = (c[0] + u[0] * r, c[1] + u[1] * r)
                    panel = [o for o in self.xy if self.sp[o]['panel'] == pid]
                    rest = [self.xy[o][q] for o in panel for q in self.xy[o] if not (o == sid and q in (m, root))]
                    near = lambda h: min([dist(h, q) for q in rest] or [9.0])
                    if near(new[m]) < min(SNAP_CLEAR, near(xy[m])) - 1e-9:
                        continue
                    bonds = [(o, self.mol[o].map[a], self.mol[o].map[b]) for o in panel for a, b in (tuple(e) for e in self.mol[o].order)]
                    if any(cross(c, new[m], self.xy[o][a], self.xy[o][b]) for o, a, b in bonds
                           if a in self.xy[o] and b in self.xy[o] and not (o == sid and root in (a, b))) \
                            or not self.ez_kept(sid, new):         # the H of a double bond keeps its side
                        continue
                    before = lr.panel_cost(self, pid)
                    self.xy[sid] = new
                    if lr.panel_cost(self, pid) > before + 1e-6:
                        self.xy[sid] = xy
                        continue
                    self.notes.append('%s: H %d turned toward %s:%d' % (sid, m, others[0][0], others[0][1]))

    def snap_substituents(self):
        """Last turns of end groups, each kept only when it brings no atom nearer than SNAP_CLEAR (or than it stood) to
        any other atom of its panel and no bond of it crosses another bond: (a) the two groups on a ring atom outside the
        ring (two ring bonds, two others) turned to the outer bisector of the ring angle, 60 degrees apart (a third of the
        outer angle when both continue; on a six-ring a large and a one-atom group: the large one on the bisector, the
        small one a quarter of the angle beside it), each keeping its side; (b) an atom off a ring with one chain bond
        and three one-atom groups: the three fanned at 120, 180 and 240 degrees from the chain bond, so one continues the
        chain.  A turn is also undone when the panel's predicted letter collisions or hydrogen-bond troubles (dotted
        lines across bonds, lines or labels) grow, or when it brings the species' letters closer than the letters check
        allows (layout_repair._letter_shortfall, as untangle_letters counts them).  Species with a wedge or hash asked
        in bond_style, metals, atoms with a metal geometry and transition states are left; a stereocenter is turned too
        (its wedges are drawn later from the final coordinates)."""
        from iupac_features import METALS
        import layout_repair as lr
        clear = lr.rules.LETTER_CLEAR_PT / self.style['bond_length_pt']

        def ang_(c, q):
            return math.degrees(math.atan2(q[1] - c[1], q[0] - c[0])) % 360.0

        def cross(p1, p2, p3, p4):
            def o(a, b, c):
                return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
            return o(p1, p2, p3) * o(p1, p2, p4) < -1e-9 and o(p3, p4, p1) * o(p3, p4, p2) < -1e-9

        for sid in list(self.xy):
            sp, mol = self.sp[sid], self.mol[sid]
            if sp.get('ts') or sp['bond_style'] and any(v in ('wedge', 'hash') for v in sp['bond_style'].values()):
                continue
            pid = sp['panel']
            # a polymer's continuation bonds are not end groups: polymer_frame lays them across the brackets
            poly_ends = {sp['polymer']['left'], sp['polymer']['right']} if sp.get('polymer') else set()
            for m in list(self.xy[sid]):
                xy = self.xy[sid]
                i = mol.idx[m]
                if mol.atoms[i]['symbol'] in METALS or (sp.get('geometry') or {}).get(str(m)):
                    continue
                nbs = [mol.map[j] for j in mol.adj[i] if mol.map[j] in xy]
                if poly_ends & set(nbs):
                    continue
                deg = lambda q: len([j for j in mol.adj[mol.idx[q]] if mol.map[j] in xy])
                ring = [q for q in nbs if frozenset((i, mol.idx[q])) in mol.ring_bonds]
                exo = [q for q in nbs if q not in ring]
                c = xy[m]
                targets = {}
                if len(ring) == 2 and len(exo) == 2:
                    a0, a1 = sorted(ang_(c, xy[q]) for q in ring)
                    span = a1 - a0
                    start, gap = (a0, span) if span >= 180 else (a1, 360 - span)
                    bis = (start + gap / 2.0) % 360
                    if adiff(bis, round(bis / 30.0) * 30 % 360) <= 5:
                        bis = round(bis / 30.0) * 30 % 360
                    size = None
                    seen, queue = {i, mol.idx[ring[0]]}, collections.deque([(mol.idx[ring[0]], 2)])
                    while queue:
                        x, dpt = queue.popleft()
                        if x == mol.idx[ring[1]]:
                            size = dpt
                            break
                        for y in mol.adj[x]:
                            if y not in seen and frozenset((x, y)) in mol.ring_bonds:
                                seen.add(y)
                                queue.append((y, dpt + 1))
                    cur = [ang_(c, xy[q]) for q in exo]
                    sgn = [1.0 if ((a - bis + 180) % 360 - 180) >= 0 else -1.0 for a in cur]
                    if sgn[0] == sgn[1]:
                        sgn = [1.0, -1.0] if ((cur[0] - cur[1] + 180) % 360 - 180) >= 0 else [-1.0, 1.0]
                    sizes = [len([j for j in mol.subtree(mol.idx[q], i) if mol.map[j] in xy]) for q in exo]
                    if size == 6 and min(sizes) == 1 and max(sizes) > 1:
                        big = sizes.index(max(sizes))
                        want = {exo[big]: bis, exo[1 - big]: (bis + sgn[1 - big] * gap / 4.0) % 360}
                    else:
                        if size == 4:
                            continue
                        w = gap / 3.0 if all(deg(q) >= 3 for q in exo) else 60.0
                        want = {q: (bis + sg * w / 2.0) % 360 for q, sg in zip(exo, sgn)}
                    if all(adiff(ang_(c, xy[q]), want[q]) <= 6 for q in exo):
                        continue
                    targets = want
                elif len(nbs) == 4 and not ring:
                    ends = [q for q in nbs if deg(q) == 1]
                    chain = [q for q in nbs if deg(q) > 1]
                    if len(chain) != 1 or len(ends) != 3:
                        continue
                    if any(min(adiff(ang_(c, xy[q]), a) for a in (0, 90, 180, 270)) <= 6 for q in ends):
                        continue
                    ac = ang_(c, xy[chain[0]])
                    slots = [(ac + d) % 360 for d in (120, 180, 240)]
                    order = sorted(ends, key=lambda q: (ang_(c, xy[q]) - ac) % 360)
                    targets = dict(zip(order, slots))
                if not targets:
                    continue
                new = dict(xy)
                moved = set()
                ok = True
                for q, a in targets.items():
                    sub = [mol.map[j] for j in mol.subtree(mol.idx[q], i) if mol.map[j] in xy]
                    if m in sub or any(r in sub for r in ring):
                        ok = False
                        break
                    t = math.radians(a - ang_(c, xy[q]))
                    for k in sub:
                        dx, dy = xy[k][0] - c[0], xy[k][1] - c[1]
                        new[k] = (c[0] + dx * math.cos(t) - dy * math.sin(t), c[1] + dx * math.sin(t) + dy * math.cos(t))
                    moved.update(sub)
                if not ok or not moved:
                    continue
                others = [(o, k) for o in self.xy if self.sp[o]['panel'] == pid for k in self.xy[o] if not (o == sid and k in moved)]
                place = lambda o, k, pos: pos[k] if o == sid else self.xy[o][k]

                def nearest(pos):
                    return min([dist(pos[k], place(o, q, pos)) for k in moved for o, q in others if not (o == sid and q in mol.nb_maps(k))] or [9.0])
                if nearest(new) < min(SNAP_CLEAR, nearest(xy)) - 1e-9:
                    continue
                bonds = [(o, mol_.map[a], mol_.map[b]) for o in self.xy if self.sp[o]['panel'] == pid for mol_ in [self.mol[o]]
                         for a, b in (tuple(e) for e in mol_.order) if mol_.map[a] in self.xy[o] and mol_.map[b] in self.xy[o]]
                mine = [(a, b) for o, a, b in bonds if o == sid and (a in moved or b in moved)]
                rest = [(o, a, b) for o, a, b in bonds if not (o == sid and (a in moved or b in moved))]
                if any(cross(new[a], new[b], place(o, x, new), place(o, y, new)) for a, b in mine for o, x, y in rest
                       if not (o == sid and {a, b} & {x, y})):
                    continue
                before = (lr.panel_cost(self, pid), len(lr.hbond_trouble(self, pid)), lr._letter_shortfall(self, sid, clear))
                self.xy[sid] = new
                after = (lr.panel_cost(self, pid), len(lr.hbond_trouble(self, pid)), lr._letter_shortfall(self, sid, clear))
                if after[0] > before[0] + 1e-6 or after[1] > before[1] or after[2] > before[2] + 1e-9:
                    self.xy[sid] = xy
                    continue
                self.notes.append('%s: end groups at %s turned to %s' % (sid, m, ', '.join('%s %.0f' % (q, a) for q, a in sorted(targets.items()))))

    def fit_intra_hbonds(self, regularize=False):
        """A hydrogen bond inside one species (a residue's backbone N-H to an oxyanion of the same chain): on the path
        between the H and its acceptor, reflect the part beyond each atom about the bond toward the acceptor, or turn the
        branch holding the H by 120 degrees, keeping the change that brings the H to the dotted-bond span the IUPAC
        spacing asks for without crowding other atoms.  Hand-placed atoms do not move.  regularize (after settle): an
        open chain drawn with the bond closed as a ring (depict) has that ring's angles, not 120 degrees; its zigzag,
        laid over where it stands and folded (fold_path) to keep the span, clear of the rest of the panel (SPECIES_GAP)
        and nearest those places, takes its place (True returned when one did)."""
        bpt = self.style['bond_length_pt']
        height = CAP * self.style['font_size_pt'] / bpt
        margin = self.style['label_margin_pt'] / bpt
        regular, changed = set(), False
        for panel in self.panels:
            for a, b in panel['hbonds']:
                if a['sid'] != b['sid']:
                    continue
                sid, mol = a['sid'], self.mol[a['sid']]
                hand = set(self.sp[sid]['xy'])
                h, acc = mol.idx[a['atom']], mol.idx[b['atom']]
                prev, todo = {h: None}, [h]
                while todo:
                    x = todo.pop(0)
                    for y in mol.adj[x]:
                        if y not in prev:
                            prev[y] = x
                            todo.append(y)
                if acc not in prev:
                    continue
                path = [acc]
                while path[-1] != h:
                    path.append(prev[path[-1]])
                path.reverse()                                # h ... acc
                others = [q for s2 in self.xy if s2 != sid and self.sp[s2]['panel'] == panel['id'] for q in self.xy[s2].values()]
                others_a = np.array(others, dtype=float).reshape(-1, 2)
                bonded = {frozenset(e) for e in mol.order}
                def crossed(p1, p2, q1, q2):
                    def side(o, a_, b_):
                        return (a_[0] - o[0]) * (b_[1] - o[1]) - (a_[1] - o[1]) * (b_[0] - o[0])
                    return (side(p1, p2, q1) * side(p1, p2, q2) < 0) and (side(q1, q2, p1) * side(q1, q2, p2) < 0)
                def wanted(xy):
                    pa, pb = xy[a['atom']], xy[b['atom']]
                    d = dist(pa, pb) or 1.0
                    u = ((pb[0] - pa[0]) / d, (pb[1] - pa[1]) / d)
                    cut = 0.0
                    for e in (a, b):
                        box = self.label_box(sid, e['atom'], xy)
                        if box is not None:
                            cut += (box[2] - box[0]) / 2 * abs(u[0]) + (box[3] - box[1]) / 2 * abs(u[1]) + margin
                    return 2 * height + cut + .05
                def score(xy):
                    d = dist(xy[a['atom']], xy[b['atom']])
                    w = wanted(xy)
                    crowd = 0.0
                    maps = list(xy)
                    # only the pairs nearer than 0.75 (0.9 to another molecule) add: an array pass finds them (with a
                    # little to spare for rounding), and each is measured and added as before, in the same order
                    pa_ = np.array([xy[m] for m in maps], dtype=float).reshape(-1, 2)
                    d2 = (pa_[:, None, 0] - pa_[None, :, 0]) ** 2 + (pa_[:, None, 1] - pa_[None, :, 1]) ** 2
                    close = d2 < (0.75 * (1 + 1e-9)) ** 2
                    close_o = ((pa_[:, None, 0] - others_a[None, :, 0]) ** 2 + (pa_[:, None, 1] - others_a[None, :, 1]) ** 2
                               < (0.9 * (1 + 1e-9)) ** 2)
                    for i, m in enumerate(maps):
                        for j in np.nonzero(close[i, i + 1:])[0].tolist():
                            n = maps[i + 1 + j]
                            if {m, n} == {a['atom'], b['atom']} or frozenset((mol.idx[m], mol.idx[n])) in bonded:
                                continue
                            crowd += max(0.0, 0.75 - dist(xy[m], xy[n])) * 20
                        crowd += sum(max(0.0, 0.9 - dist(xy[m], others[k])) * 20 for k in np.nonzero(close_o[i])[0].tolist())
                    # the dotted line crosses no bond of this species
                    ends = (xy[a['atom']], xy[b['atom']])
                    crowd += 10 * sum(crossed(ends[0], ends[1], xy[mol.map[i]], xy[mol.map[j]])
                                      for i, j in map(tuple, mol.order) if not {mol.map[i], mol.map[j]} & {a['atom'], b['atom']})
                    return max(0.0, d - w) + 5 * max(0.0, w - d) + crowd
                if regularize:
                    if mol.ring_bonds or hand or sid in regular:
                        continue
                    regular.add(sid)
                    was = self.xy[sid]
                    zig, _ = depict(self.sp[sid], chain=True)
                    go = rigid_fit(zig, was)
                    zig = {m: go(q) for m, q in zig.items()}
                    near = lambda xy: math.sqrt(sum(dist(xy[m], was[m]) ** 2 for m in was) / len(was))
                    own, ends = self.hbond_ends(sid)
                    ink = self.panel_ink(panel['id'], skip=sid, pads=True, ends=ends)
                    short = lambda xy: 20 * self.shortfall(sid, xy, ink, True, own, gap=SPECIES_GAP + REGULAR_SPARE)
                    # its hydrogen bonds to other molecules: their dotted lines cross none of its bonds and pass clear
                    # of its letters
                    outer = [(x['atom'], self.xy[y['sid']][y['atom']]) for pair in panel['hbonds'] for x, y in (pair, pair[::-1])
                             if x['sid'] == sid and y['sid'] != sid]
                    # and the straight chords of the panel's curved arrows that end on it cross none of its bonds and
                    # pass clear of its other atoms
                    from layout_repair import _chords
                    chords = [ch for ch in _chords(self, panel['id']) if any(r.rsplit(':', 1)[0] == sid for r in ch[0] + ch[1])]
                    def at(xy, ref):
                        s_, m_ = ref.rsplit(':', 1)
                        return xy[int(m_)] if s_ == sid else self.xy[s_][int(m_)]
                    def problems(xy):
                        out = short(xy) + 20 * self.letter_shortfall(sid, xy)
                        segs = [(m, xy[m], q) for m, q in outer]
                        for ch in chords:
                            ps = [[at(xy, r) for r in end] for end in ch]
                            ends = {int(r.rsplit(':', 1)[1]) for r in ch[0] + ch[1] if r.rsplit(':', 1)[0] == sid}
                            segs.append((ends, tuple(sum(c) / len(c) for c in zip(*ps[0])), tuple(sum(c) / len(c) for c in zip(*ps[1]))))
                        for ends, p, q in segs:
                            ends = ends if isinstance(ends, set) else {ends}
                            for i, j in map(tuple, mol.order):
                                if not ends & {mol.map[i], mol.map[j]}:
                                    out += 10 * crossed(p, q, xy[mol.map[i]], xy[mol.map[j]])
                            for i in range(mol.n):
                                if mol.labeled(i) and mol.map[i] not in ends:
                                    out += 20 * max(0.0, LINE_CLEAR - _seg_dist(xy[mol.map[i]], p, q))
                        return out
                    stiff = {i for i in range(mol.n) if len(mol.adj[i]) > 3}
                    new = fold_path(mol, zig, (), path, lambda xy: score(xy) + near(xy), depth=3,
                                    stiff=stiff, penalty=problems) or zig
                    # kept when it keeps the E/Z the input specifies, its own letters stand no closer and its dotted
                    # line crosses none of its bonds (settle then moves the other molecules round it)
                    if self.ez_kept(sid, new) and self.letter_shortfall(sid, new) <= self.letter_shortfall(sid, was) + 1e-9 and not any(
                            crossed(new[a['atom']], new[b['atom']], new[mol.map[i]], new[mol.map[j]])
                            for i, j in map(tuple, mol.order) if not {mol.map[i], mol.map[j]} & {a['atom'], b['atom']}):
                        self.xy[sid] = new
                        changed = True
                        self.notes.append('%s: drawn at 120-degree angles along its hydrogen bond %d-%d' % (sid, a['atom'], b['atom']))
                    continue
                xy = self.fold_chain(sid, path, score, depth=3)
                if xy is not None:
                    self.xy[sid] = xy
                    self.notes.append('%s: turned toward its hydrogen bond %d-%d' % (sid, a['atom'], b['atom']))
        return changed

    def fold_chain(self, sid, path, score, rigid_double=False, depth=0):
        """Fold species sid along path (atom indices from the end that moves to the other end): reflect the part beyond
        each atom about the bond toward the other end, or turn or reflect the branch holding the moving end, keeping each
        change that lowers score(xy); the folded coordinates, or None when nothing lowered it.  Ring bonds stay; with
        rigid_double, no change pivots at a double bond either (its E/Z stays).  Hand-placed atoms do not move.  depth:
        first every sequence of up to that many changes is scored (a fold whose single changes each score worse)."""
        return fold_path(self.mol[sid], self.xy[sid], set(self.sp[sid]['xy']), path, score, rigid_double, depth)

    def fold_forming(self, sid):
        """A bond a curved arrow forms inside one molecule (a [3,3] shift, a ring closure) whose two atoms stand more than
        FORM_FOLD bond lengths apart: fold the chain between them (fold_chain) to bring them within FORM_NEAR, without
        crowding the molecule or crossing its own bonds, before its partners are placed by their contacts."""
        if self.sp[sid]['xy']:
            return
        mol = self.mol[sid]
        bonded = {frozenset(e) for e in mol.order}
        def crossed(p1, p2, q1, q2):
            def side(o, a_, b_):
                return (a_[0] - o[0]) * (b_[1] - o[1]) - (a_[1] - o[1]) * (b_[0] - o[0])
            return (side(p1, p2, q1) * side(p1, p2, q2) < 0) and (side(q1, q2, p1) * side(q1, q2, p2) < 0)
        for ar in self.panels[self.pidx[self.sp[sid]['panel']]]['arrows']:
            members = ar['to'].get('members') or []
            if len(members) != 2 or any(m['sid'] != sid for m in members):
                continue
            ma, mb = members[0]['atom'], members[1]['atom']
            if dist(self.xy[sid][ma], self.xy[sid][mb]) <= FORM_FOLD:
                continue
            def score(xy):
                d = dist(xy[ma], xy[mb])
                crowd = 0.0
                maps = list(xy)
                for i, m in enumerate(maps):
                    for n in maps[i + 1:]:
                        if {m, n} == {ma, mb} or frozenset((mol.idx[m], mol.idx[n])) in bonded:
                            continue
                        crowd += max(0.0, 0.9 - dist(xy[m], xy[n])) * 20
                crowd += 10 * sum(crossed(xy[ma], xy[mb], xy[mol.map[i]], xy[mol.map[j]])
                                  for i, j in map(tuple, mol.order) if not {mol.map[i], mol.map[j]} & {ma, mb})
                # the arrow drawn along the new bond needs its way clear: no other atom near the middle of the line
                (ax, ay), (bx, by) = xy[ma], xy[mb]
                for m in maps:
                    if m in (ma, mb):
                        continue
                    for t in (.25, .5, .75):
                        crowd += max(0.0, 0.5 - dist(xy[m], (ax + t * (bx - ax), ay + t * (by - ay)))) * 10
                return max(0.0, d - FORM_NEAR) + 5 * max(0.0, 1.2 - d) + crowd
            best = None
            for start, goal in ((ma, mb), (mb, ma)):      # the end on the chain moves; a ring end stays
                h, acc = mol.idx[start], mol.idx[goal]
                prev, todo = {h: None}, [h]
                while todo:
                    x = todo.pop(0)
                    for y in mol.adj[x]:
                        if y not in prev:
                            prev[y] = x
                            todo.append(y)
                if acc not in prev:
                    continue
                path = [acc]
                while path[-1] != h:
                    path.append(prev[path[-1]])
                path.reverse()
                xy = self.fold_chain(sid, path, score, rigid_double=True)
                if xy is not None and (best is None or score(xy) < score(best)):
                    best = xy
            if best is not None:
                self.xy[sid] = best
                self.notes.append('%s: folded toward its forming bond %d-%d' % (sid, ma, mb))

    def iupac_hbond_spacing(self):
        """Leave a two-label-height visible dotted span, moving whole species only."""
        bpt = self.style['bond_length_pt']
        height = CAP * self.style['font_size_pt'] / bpt
        margin = self.style['label_margin_pt'] / bpt
        for panel in self.panels:
            if not panel['species']:
                continue
            anchor = panel['id'] + '.' + panel['species'][0]
            original = {sid: next(iter(xy.values())) for sid, xy in self.xy.items() if self.sp[sid]['panel'] == panel['id']}
            for _ in range(24):
                changed = False
                for a, b in panel['hbonds']:
                    if a['sid'] == b['sid']:
                        continue
                    pa, pb = self.xy[a['sid']][a['atom']], self.xy[b['sid']][b['atom']]
                    length = dist(pa, pb)
                    if length < .01:
                        continue
                    u = ((pb[0] - pa[0]) / length, (pb[1] - pa[1]) / length)
                    cuts = []
                    for end, point in ((a, pa), (b, pb)):
                        box = self.label_box(end['sid'], end['atom'], self.xy[end['sid']])
                        if box is None:
                            cuts.append(0)
                        else:
                            # Projection is conservative for a rectangular glyph box.
                            cuts.append((box[2] - box[0]) / 2 * abs(u[0]) + (box[3] - box[1]) / 2 * abs(u[1]) + margin)
                    wanted = 2 * height + sum(cuts) + .05
                    if length >= wanted:
                        continue
                    movable = b if a['sid'] == anchor else a if b['sid'] == anchor else min((a, b), key=lambda e: self.mol[e['sid']].n)
                    sign = 1 if movable is b else -1
                    shift = (sign * u[0] * (wanted - length), sign * u[1] * (wanted - length))
                    self.xy[movable['sid']] = {m: add(p, shift) for m, p in self.xy[movable['sid']].items()}
                    changed = True
                if not changed:
                    break
            moved = [sid for sid, point in original.items() if dist(point, next(iter(self.xy[sid].values()))) > 1e-4]
            if moved:
                self.notes.append('panel %s: IUPAC dotted-bond span moved whole species %s' % (panel['id'], ', '.join(moved)))

    def panel_middle(self, pid, fallback):
        """The middle height of a panel's structures: the middle of the box of the species its curved arrows start or
        end on (all its species when it has no curved arrow)."""
        from layout_repair import _ends
        p = self.panels[self.pidx[pid]]
        mine = {'%s.%s' % (pid, k) for k in p['species']}
        used = {e.get('sid') for ar in p.get('arrows', []) for e in [ar['from']] + list(_ends(ar['to']))} & mine
        sids = sorted(used) if used else ['%s.%s' % (pid, k) for k in p['species']]
        b = self.bbox(sids) if sids else fallback
        return (b[1] + b[3]) / 2.0

    def anchor_midline(self, pid):
        keys = self.panels[self.pidx[pid]]['species']
        if not keys:
            return 0.0
        sid = '%s.%s' % (pid, keys[0])
        chain = [m for m in self.chain.get(sid, []) if m in self.xy[sid]] or list(self.xy[sid])
        ys = [self.xy[sid][m][1] for m in chain]
        return (min(ys) + max(ys)) / 2.0

    def place_texts(self, pid):
        """The panel's texts in the panel frame: first a "+" for each plus pair, in the middle of the gap; "xy" as given
        except for a wide note above the panel that needs more room;
        "near" outward, on the side of its atom away from the middle of the panel's drawing (snapped to 30 degrees),
        TEXT_NEAR_GAP from the atom, when that is free of the panel's atoms, bonds and earlier texts, else at the free
        place nearest to it, a name preferring a place nearer its own molecule than any other (so that it does not read
        as the name of another molecule's atom).  A "near" text wider than TEXT_FOLD goes in two lines only when that
        places it better than one line (freer, then nearer), aligned toward its atom (left when it stands right of the atom, right when left, centered above or below).  The spec's dir and
        dist are not used, except by a text without letters or digits (a "+") and by an "xy" text whose molecule was
        drawn afresh (Layout.align_hand), which keep the place they ask.  Each gets its box; (x, y) is the middle of it."""
        from specutil import plain_text as plain
        bpt = self.style['bond_length_pt']
        p = self.panels[self.pidx[pid]]
        sids = ['%s.%s' % (pid, k) for k in p['species'] if '%s.%s' % (pid, k) in self.xy]
        pts = self.panel_points(pid)
        for a, b in p['hbonds']:
            pa, pb = self.xy[a['sid']][a['atom']], self.xy[b['sid']][b['atom']]
            count = max(2, int(dist(pa, pb) / .15))
            pts += [(add(pa, (pb[0] - pa[0], pb[1] - pa[1]), k / count), False) for k in range(count + 1)]
        for pa, pb in self.arrow_lines(pid):   # a curved arrow between two molecules runs near this line: a text keeps off it
            count = max(2, int(dist(pa, pb) / .15))
            pts += [(add(pa, (pb[0] - pa[0], pb[1] - pa[1]), k / count), False) for k in range(count + 1)]
        for b in p['boxes']:            # the two sides of a transition state's brackets, drawn round its species (arrange)
            if b.get('ts'):
                x1, y1, x2, y2 = self.bbox(['%s.%s' % (pid, k) for k in b['species']])
                x1, y1, x2, y2 = x1 - b['pad'], y1 - b['pad'], x2 + b['pad'], y2 + b['pad']
                count = max(2, int((y2 - y1) / .15))
                pts += [((x, y1 + (y2 - y1) * k / count), False) for x in (x1, x2) for k in range(count + 1)]
        boxes, names = [], []
        for sid in sids:
            ex = self.expanded(sid, self.xy[sid])
            boxes += [self.label_box(sid, m, ex) for m in ex]
            names += self.residue_boxes(sid, ex)
        out = []
        size = self.style['font_size_pt']
        w, h = text_width('+', size, bpt), CAP * size / bpt
        for a, b in self.plus_pairs(p):             # "+" in the middle of the gap, at the middle of the heights both reach
            ba, bb = self.bbox([a]), self.bbox([b])
            lo, hi = max(ba[1], bb[1]), min(ba[3], bb[3])    # the heights both reach, else halfway between them
            x, y = (ba[2] + bb[0]) / 2.0, (lo + hi) / 2.0 if lo <= hi else (ba[1] + ba[3] + bb[1] + bb[3]) / 4.0
            out.append({'text': '+', 'x': x, 'y': y, 'size': size, 'align': 'center', 'box': (x - w / 2.0, y - h / 2.0, x + w / 2.0, y + h / 2.0)})
        centre = self.panel_points(pid)
        centre = (sum(q[0] for q, _ in centre) / len(centre), sum(q[1] for q, _ in centre) / len(centre)) if centre else None
        for ti, t in enumerate(p['texts']):
            if any(k == ti for k, _, _ in self.free_pairs.get(pid, ())):
                continue
            t = self.text_over.get((pid, ti), t)
            # placed by the rule (outward, TEXT_NEAR_GAP, folded, aligned toward the atom): a "near" name
            ruled = 'xy' not in t and not t.get('from_xy') and any(ch.isalnum() for ch in plain(t['text']))
            # two lines (TEXT_FOLD) only when that places it better (freer, then nearer the asked place); else one line
            variants = [t['text']]
            if ruled and fold_text(t['text'], t['size'], bpt) != t['text']:
                variants.append(fold_text(t['text'], t['size'], bpt))
            chosen = None
            for text in variants:
                lines = text.split('\n')
                w = max(text_width(plain(ln), t['size'], bpt) for ln in lines)
                h = (CAP + TEXT_LINE * (len(lines) - 1)) * t['size'] / bpt
                align = t['align']

                def box_at(c, w=w, h=h):          # c: the middle of the box
                    return (c[0] - w / 2.0, c[1] - h / 2.0, c[0] + w / 2.0, c[1] + h / 2.0)
                if 'xy' in t:
                    c = (t['xy'][0] + {'center': 0.0, 'left': w / 2.0, 'right': -w / 2.0}[align], t['xy'][1])
                    # Reserve room for a free annotation above a structure
                    # before fixing the row height. Keep its horizontal anchor.
                    if centre and c[1] < centre[1] and w > TEXT_FOLD and not t.get('near'):
                        span = box_at(c)
                        obstacles = boxes + names + [o['box'] for o in out]
                        tops = [b[1] for b in obstacles if b[2] + TEXT_APART > span[0] and b[0] - TEXT_APART < span[2]]
                        if tops:
                            c = (c[0], min(c[1], min(tops) - TEXT_APART - h / 2))
                else:
                    r = t['near']
                    apt = self.xy[r['sid']][r['atom']]
                    labeled = [q for q, lab in pts if lab and dist(q, apt) > 1e-6]
                    # a name (letters or digits, not a "+") prefers a place nearer its own molecule than any other
                    own_pts = [q for q, _ in self.points_of(r['sid'], self.xy[r['sid']])] \
                        if r['sid'] in self.xy and any(ch.isalnum() for ch in plain(t['text'])) else []
                    other_pts = [q for sid in sids if sid != r['sid'] for q, _ in self.points_of(sid, self.xy[sid])]
                    own_a, other_a, labeled_a, apt_a = (np.array(qs, dtype=float).reshape(-1, 2)
                                                        for qs in (own_pts, other_pts, labeled, [apt]))

                    def gap_to(b, qs):
                        # the nearest of the points qs ((n, 2)) to box b: the few within rounding of the least squared
                        # distance are measured as one point is (math.hypot), so the value is the same
                        if not len(qs):
                            return float('inf')
                        dx = np.maximum(np.maximum(b[0] - qs[:, 0], 0.0), qs[:, 0] - b[2])
                        dy = np.maximum(np.maximum(b[1] - qs[:, 1], 0.0), qs[:, 1] - b[3])
                        d2 = dx * dx + dy * dy
                        return min(math.hypot(float(dx[k]), float(dy[k])) for k in np.nonzero(d2 <= d2.min() * (1 + 1e-9))[0])
                    # the panel's points and boxes as arrays: each place is measured against all of them at once, and
                    # what each one adds is summed in their order
                    px_a = np.array([q[0] for q, _ in pts], dtype=float)
                    py_a = np.array([q[1] for q, _ in pts], dtype=float)
                    need_l = [0.45 if lab else 0.25 for _, lab in pts]
                    need_a = np.array(need_l, dtype=float)
                    ink_a = np.array(boxes + [o['box'] for o in out], dtype=float).reshape(-1, 4)
                    box_a = np.array(boxes, dtype=float).reshape(-1, 4)
                    wide_a = box_a[:, 2] - box_a[:, 0] > 0.3
                    if ruled:
                        d = TEXT_NEAR_GAP
                        v = (apt[0] - centre[0], apt[1] - centre[1]) if centre else (0.0, 0.0)
                        out_dir = round(math.degrees(math.atan2(-v[1], v[0])) / 30.0) * 30.0 % 360.0 \
                            if math.hypot(*v) > 1e-6 else None
                        dirs, dists = near_candidates(out_dir, d)
                        dists = dists[:1] + [TEXT_NEAR_CLOSE] + dists[1:]     # closer in, after the usual distance
                        dirs = [dg for k, d0 in enumerate(dirs) for dg in ((d0,) if k == 0 else (d0, (d0 + (15.0 if (d0 - dirs[0]) % 360.0 < 180.0 else -15.0)) % 360.0))]  # and 15 degrees between
                    else:
                        d = float(t['dist']) if t.get('dist') is not None else TEXT_NEAR_GAP
                        dirs, dists = near_candidates(t.get('dir'), d)
                    best = None
                    for k, dg in enumerate(dirs):
                        for j, dd in enumerate(dists):
                            u = vec(dg)                   # dd is the gap from the atom to the near edge of the text
                            c = add(apt, u, dd + abs(u[0]) * w / 2.0 + abs(u[1]) * h / 2.0)
                            b = box_at(c)
                            coll, near = 0.0, 0.0
                            g = np.maximum(np.maximum(b[0] - px_a, px_a - b[2]), np.maximum(b[1] - py_a, py_a - b[3]))
                            for i in np.nonzero(g < need_a)[0].tolist():
                                coll += (need_l[i] - float(g[i])) ** 2
                            ox = np.minimum(b[2], ink_a[:, 2]) - np.maximum(b[0], ink_a[:, 0])
                            oy = np.minimum(b[3], ink_a[:, 3]) - np.maximum(b[1], ink_a[:, 1])
                            for i in np.nonzero((ox > -0.15) & (oy > -0.15))[0].tolist():
                                coll += (float(ox[i]) + 0.15) * (float(oy[i]) + 0.15) * 4
                            # other names (texts, residue names) TEXT_APART away, and atom labels at its height (read on
                            # as one string with it), wished but not required
                            for b2 in names + [o['box'] for o in out if o['text'] != '+']:
                                near += max(0.0, TEXT_APART - _box_gap(b, b2)) ** 2
                            level = wide_a & (np.minimum(b[3], box_a[:, 3]) - np.maximum(b[1], box_a[:, 1]) > 0)
                            for i in np.nonzero(level)[0].tolist():
                                near += max(0.0, TEXT_APART - _box_gap(b, boxes[i])) ** 2
                            # a free place nearest the asked one, apart from other names if any place is; when every place
                            # touches something, the least touched
                            foreign = bool(own_pts) and gap_to(b, other_a) < gap_to(b, own_a) - 1e-6
                            # a name much nearer another atom's letters than its own atom reads as that atom's name
                            misread = ruled and gap_to(b, labeled_a) + TEXT_MISREAD < gap_to(b, apt_a)
                            key = (coll > 1e-9, round(coll, 6) if coll > 1e-9 else 0.0, foreign, misread, near > 1e-9,
                                   round(near, 6) if near > 1e-9 else 0.0, k + j, k)
                            if best is None or key < best[0]:
                                best = (key, c, dg, dd, k + j)
                    c = best[1]
                    if ruled:                             # read toward the atom: right of it left-aligned, left of it right-aligned
                        ux = vec(best[2])[0]
                        align = 'center' if abs(ux) < 1e-6 else 'left' if ux > 0 else 'right'
                    elif best[4] > 0 and t.get('dir') is not None:
                        self.notes.append('panel %s text %r: the place asked by "near" (%.0f degrees, %.2f) is taken; put at '
                                          '%.0f degrees, %.2f' % (pid, t['text'], float(t['dir']), d, best[2] % 360.0, best[3]))
                score = best[0][:4] + (best[0][6],) if 'xy' not in t else None   # touching, misread, steps from the asked place
                if chosen is None or (chosen[0] is not None and (score[:4] < chosen[0][:4] or (
                        score[:4] == chosen[0][:4] and score[4] < chosen[0][4] - TEXT_FOLD_SLACK))):
                    chosen = (score, text, w, h, c, align, box_at(c))
            _, text, w, h, c, align, box = chosen
            x = c[0] - {'center': 0.0, 'left': w / 2.0, 'right': -w / 2.0}[align]
            out.append({'text': text, 'x': x, 'y': c[1], 'size': t['size'], 'align': align, 'box': box,
                        **({'near': '%s:%s' % (t['near']['sid'], t['near']['atom'])} if 'xy' not in t else {})})
        return out

    def arrow_lines(self, pid):
        """[(start, end)] of the panel's curved arrows between two molecules: from the middle of the atoms it leaves to
        the middle of those it reaches (to the atom that receives a pair making a new bond to the atom it leaves, the
        end specutil.order_forming_ends marks "receiver", as settle reads the arrow; a fishhook's to the middle)."""
        import specutil
        out = []
        for ar in self.panels[self.pidx[pid]]['arrows']:
            ends = specutil.arrow_chord(ar)
            if len({s for s, _ in ends[0] + ends[1]}) < 2 or any(s not in self.xy or m not in self.xy[s] for s, m in ends[0] + ends[1]):
                continue
            pa, pb = ([sum(self.xy[s][m][k] for s, m in e) / len(e) for k in (0, 1)] for e in ends)
            out.append((tuple(pa), tuple(pb)))
        return out

    def residue_boxes(self, sid, ex):
        """Boxes of the residue names a placed species shows (label_box of its residue atoms, as wide as drawn)."""
        import specutil
        mol = self.mol[sid]
        return [self.label_box(sid, m, ex, name=True) for m in ex
                if m in mol.idx and specutil.atom_kind(self.sp[sid], mol.atoms[mol.idx[m]]) == 'residue']

    def residue_names_with_descent(self, sid):
        """The atoms of a placed species whose label has a descender (Asp102, Gly193, Pep, Lys)."""
        import specutil
        mol = self.mol[sid]
        ex = self.expanded(sid, self.xy[sid])
        out = []
        for m in ex:
            if m in mol.idx:
                text = specutil.plain_text(specutil.label_text(self.sp[sid], mol.atoms[mol.idx[m]], ex) or '')
                if re.search('[gjpqy]', text):
                    out.append(m)
        return out

    def name_room(self, p):
        """Residue names of two molecules at one height keep TEXT_APART between them: the right molecule, and every
        molecule whose box starts at or right of it, move right."""
        pid = p['id']
        for _ in range(2 * len(p['species'])):
            names = []
            for key in p['species']:
                sid = '%s.%s' % (pid, key)
                if sid in self.xy:
                    names += [(sid, b) for b in self.residue_boxes(sid, self.expanded(sid, self.xy[sid]))]
            move = None
            for (sa, ba), (sb, bb) in itertools.combinations(names, 2):
                if sa == sb or ba[1] > bb[3] or bb[1] > ba[3]:
                    continue
                if ba[0] > bb[0]:
                    (sa, ba), (sb, bb) = (sb, bb), (sa, ba)
                short = TEXT_APART - (bb[0] - ba[2])
                start = self.bbox([sb])[0]
                if short > 1e-6 and self.bbox([sa])[0] < start - 1e-9:
                    move = (short, start, sa)
                    break
            if move is None:
                return
            short, start, keep = move
            for key in p['species']:
                o = '%s.%s' % (pid, key)
                if o != keep and o in self.xy and self.bbox([o])[0] >= start - 1e-9:
                    self.xy[o] = {m: (x + short, y) for m, (x, y) in self.xy[o].items()}

    def free_plus(self, p):
        """A free "+" text of a panel (xy or near) standing between two of its species becomes a plus pair (left, right
        species keys), so that the layout places the sign and the species as for "plus"."""
        from specutil import plain_text as plain
        out = []
        sids = ['%s.%s' % (p['id'], k) for k in p['species'] if '%s.%s' % (p['id'], k) in self.xy]
        for ti, t in enumerate(p['texts']):
            t = self.text_over.get((p['id'], ti), t)
            if plain(t['text']).strip() != '+':
                continue
            if 'xy' in t:
                x = t['xy'][0]
            elif t.get('near') and t['near'].get('sid') in self.xy:
                apt = self.xy[t['near']['sid']][t['near']['atom']]
                x = add(apt, vec(float(t.get('dir') or 0.0)), float(t['dist']) if t.get('dist') is not None else TEXT_NEAR_GAP)[0]
            else:
                continue
            boxes = {sid: self.bbox([sid]) for sid in sids}
            left = [sid for sid in sids if boxes[sid][2] <= x]
            right = [sid for sid in sids if boxes[sid][0] >= x]
            if left and right:
                a = max(left, key=lambda sid: boxes[sid][2])
                b = min(right, key=lambda sid: boxes[sid][0])
                out.append((ti, a.split('.', 1)[1], b.split('.', 1)[1]))
        return out

    def plus_pairs(self, p):
        """The species pairs of a panel's plus, each as (left, right): as written ("a + b"), or the other way round
        where the second already stands left of the first at a height the first reaches."""
        out = []
        for a, b in list(p.get('plus', [])) + [[a, b] for _, a, b in self.free_pairs.get(p['id'], ())]:
            sa, sb = '%s.%s' % (p['id'], a), '%s.%s' % (p['id'], b)
            ba, bb = self.bbox([sa]), self.bbox([sb])
            level = bb[1] <= ba[3] and bb[3] >= ba[1]
            out.append((sb, sa) if level and bb[0] + bb[2] < ba[0] + ba[2] else (sa, sb))
        return out

    def plus_room(self, p):
        """Room for each "+" of a panel (plus): the right species, and every species whose box starts at or right of
        it, move right until the gap holds the sign with SPECIES_GAP on each side.  A right species at no height the
        left one reaches (a leaving group kept above its old partner) moves alone to the left one's middle height."""
        bpt = self.style['bond_length_pt']
        need = text_width('+', self.style['font_size_pt'], bpt) + 2 * SPECIES_GAP
        for a, b in self.plus_pairs(p):
            ba, bb = self.bbox([a]), self.bbox([b])
            short = need - (bb[0] - ba[2])
            if bb[1] > ba[3] or bb[3] < ba[1]:
                dy = (ba[1] + ba[3] - bb[1] - bb[3]) / 2.0
                self.xy[b] = {m: (x + max(0.0, short), y + dy) for m, (x, y) in self.xy[b].items()}
                continue
            if short > 1e-9:
                for key in p['species']:
                    o = '%s.%s' % (p['id'], key)
                    if o != a and self.bbox([o])[0] >= bb[0] - 1e-9:
                        self.xy[o] = {m: (x + short, y) for m, (x, y) in self.xy[o].items()}
            # the shorter species of the pair stands at the middle height of the taller one (the sign between them)
            ba, bb = self.bbox([a]), self.bbox([b])
            low, high = (b, a) if bb[3] - bb[1] <= ba[3] - ba[1] else (a, b)
            bl, bh = self.bbox([low]), self.bbox([high])
            dy = (bh[1] + bh[3] - bl[1] - bl[3]) / 2.0
            self.xy[low] = {m: (x, y + dy) for m, (x, y) in self.xy[low].items()}

    def wrap_rows(self, order, pboxes, need, title_gap):
        """Keep reading order and avoid single-panel rows when the width allows.
        Among feasible splits, prefer fewer rows, then the narrowest widest row and longer rows first. Widths follow
        arrange(): panel boxes, reaction arrows as long as the longest one of the row, the arrow from a row's last panel
        to the next row's first at the row's right end, any other arrow coming into a row from outside it at its left."""
        arrows = self.spec['reaction_arrows']
        n, limit = len(order), ROW_WIDTH_PT / self.style['bond_length_pt']

        def width(row, before, after):
            """before, after: the last panel of the row above and the first of the row below (None at the ends)."""
            inside = set(row)
            wrap_in = lambda r: r['from'] == before and r['to'] == row[0]
            wrap_out = lambda r: r['from'] == row[-1] and r['to'] == after
            L = max([max([need[(r['from'], r['to'])]] + [title_gap(a, b) - 2 * ARROW_GAP for a, b in zip(row, row[1:])
                                                          if {a, b} == {r['from'], r['to']} and r.get('length') is None])
                      for r in arrows if (r['to'] in inside and not wrap_in(r)) or wrap_out(r)] or [ARROW_MIN])
            x = 2 * ARROW_GAP + L if before is not None and any(r['to'] == row[0] and r['from'] not in inside
                                                                 and not wrap_in(r) for r in arrows) else 0.0
            for prev, pid in zip(row, row[1:]):
                joined = any({r['from'], r['to']} == {prev, pid} for r in arrows)
                x += (pboxes[prev][2] - pboxes[prev][0]) + ((2 * ARROW_GAP + L) if joined else max(PANEL_GAP, title_gap(prev, pid)))
            x += pboxes[row[-1]][2] - pboxes[row[-1]][0]
            return x + (ARROW_GAP + L if after is not None and any(wrap_out(r) for r in arrows) else 0.0)
        if n < 2 or width(order, None, None) <= limit:
            return [list(order)]
        # A panel wider than the column cannot be split. Only the panel
        # itself may exceed the limit, never a row of several panels.
        # A single panel followed by another row uses a vertical arrow
        # (column_arrows in arrange), so there is no outgoing horizontal gap.
        best = [(0, 0, 0., (), [])]
        for stop in range(1, n + 1):
            choices = []
            for start in range(stop):
                row = list(order[start:stop])
                single = len(row) == 1
                w = width(row, order[start - 1] if start else None,
                          order[stop] if stop < n and not single else None)
                if not single and w > limit:
                    continue
                singles, count, peak, lengths, rows = best[start]
                choices.append((singles + single, count + 1, max(peak, round(w, 6)),
                                lengths + (-len(row),), rows + [row]))
            best.append(min(choices))
        return best[-1][-1]

    def polymer_frame(self, b):
        """The SRU brackets of the polymer frame b, (x1, y1, x2, y2) in the panel frame: the bars clear the repeat
        unit's ink, and the outer dummy atom of each continuation bond (with a carbonyl O beside an end turned level)
        moves in self.xy so that the bond crosses its bar.  Fitted before the panel's box is measured, so that the title
        and the other panels keep clear of the brackets and the subscript."""
        bpt = self.style['bond_length_pt']
        size = self.style['font_size_pt']
        import specutil as _su
        poly = b['polymer']
        sid = poly['sid']
        xy_sp = self.xy[sid]
        g = self.sp[sid]['graph']
        m2i = self.sp[sid]['map_to_index']
        lmp, rmp = poly['left'], poly['right']
        def _nbr_map(mp):
            idx = m2i[mp]
            for e in g['bonds']:
                if e['a'] == idx:
                    return g['atoms'][e['b']]['map']
                if e['b'] == idx:
                    return g['atoms'][e['a']]['map']
        la, ra = _nbr_map(lmp), _nbr_map(rmp)

        def cross_single(atom):
            """A repeat unit of one backbone atom with two side groups (Si of a polysilane) is drawn as a cross: the
            continuation bonds level on both sides, the larger side group above and the other below, each turned
            whole about the atom."""
            nbrs = {}
            for e in g['bonds']:
                u, v = g['atoms'][e['a']]['map'], g['atoms'][e['b']]['map']
                if u in xy_sp and v in xy_sp:
                    nbrs.setdefault(u, set()).add(v)
                    nbrs.setdefault(v, set()).add(u)
            sides = [q for q in nbrs.get(atom, ()) if q not in (lmp, rmp)]
            if len(sides) != 2:
                return

            def part(q):
                seen, todo = {q}, [q]
                while todo:
                    x = todo.pop()
                    for y in nbrs.get(x, ()):
                        if y != atom and y not in seen:
                            seen.add(y)
                            todo.append(y)
                return seen
            a = xy_sp[atom]
            sides.sort(key=lambda q: -len(part(q)))
            for q, deg in zip(sides, (90.0, 270.0)):
                turn = deg - ang(xy_sp[q][0] - a[0], xy_sp[q][1] - a[1])
                turned = transform({m: (xy_sp[m][0] - a[0], xy_sp[m][1] - a[1]) for m in part(q)}, turn)
                xy_sp.update({m: (a[0] + x, a[1] + y) for m, (x, y) in turned.items()})
            for end, deg in ((lmp, 180.0), (rmp, 0.0)):
                u = vec(deg)
                xy_sp[end] = (a[0] + u[0], a[1] + u[1])

        def tidy_pendants(left, right):
            """Fold the side groups in over the repeat unit: the part of a side group beyond one of its open-chain single
            bonds is mirrored across that bond (lengths and angles kept) while that brings the ink that stands out past
            the two atoms of the continuation bonds in, and no atom comes nearer than POLY_FOLD_CLEAR to another, so the
            brackets and the continuation bonds stay short."""
            adj = collections.defaultdict(set)
            for e in g['bonds']:
                u, v = g['atoms'][e['a']]['map'], g['atoms'][e['b']]['map']
                if u in xy_sp and v in xy_sp and lmp not in (u, v) and rmp not in (u, v):
                    adj[u].add(v)
                    adj[v].add(u)
            order = {frozenset((g['atoms'][e['a']]['map'], g['atoms'][e['b']]['map'])): e['order'] for e in g['bonds']}
            path = [mol_map for mol_map in (self.mol[sid].map[i] for i in self.mol[sid].polymer_path()) if mol_map in adj]
            on_path = set(path)

            def beyond(u, v):
                seen, todo = {v}, [v]
                while todo:
                    x = todo.pop()
                    for y in adj[x]:
                        if y != u and y not in seen:
                            seen.add(y)
                            todo.append(y)
                return seen

            def overhang(xy):
                xs = []
                for mp in adj:
                    if _su.label_text(self.sp[sid], g['atoms'][m2i[mp]], xy):
                        bx = self.label_box(sid, mp, xy)
                        xs += [bx[0], bx[2]]
                    else:
                        xs.append(xy[mp][0])
                return max(0.0, xy[left][0] - min(xs)) + max(0.0, max(xs) - xy[right][0])

            def crowded(xy):
                return sum(1 for u in adj for v in adj if u < v and v not in adj[u] and dist(xy[u], xy[v]) < POLY_FOLD_CLEAR)

            folds = []
            for u in adj:
                for v in adj[u]:
                    if v in on_path or order.get(frozenset((u, v))) != 1 or self.mol[sid].in_ring[self.mol[sid].idx[v]] \
                            and self.mol[sid].in_ring[self.mol[sid].idx[u]]:
                        continue
                    part = beyond(u, v)
                    if len(part) > 1 and not part & on_path:
                        folds.append((u, v, part))
            for _ in range(len(folds)):
                now, crowd = overhang(xy_sp), crowded(xy_sp)
                best = None
                for u, v, part in folds:
                    p0, p1 = xy_sp[u], xy_sp[v]
                    dx, dy = p1[0] - p0[0], p1[1] - p0[1]
                    d2 = dx * dx + dy * dy or 1.0
                    trial = dict(xy_sp)
                    for m in part:
                        q = xy_sp[m]
                        t = ((q[0] - p0[0]) * dx + (q[1] - p0[1]) * dy) / d2
                        f = (p0[0] + t * dx, p0[1] + t * dy)
                        trial[m] = (2 * f[0] - q[0], 2 * f[1] - q[1])
                    gain = now - overhang(trial)
                    if gain > 0.05 and crowded(trial) <= crowd and (best is None or gain > best[0]):
                        best = (gain, trial)
                if best is None:
                    break
                xy_sp.update(best[1])

        def outward(anchor, end, side):
            """The continuation bond takes the most outward seat of its atom (side -1: left, 1: right): a one-atom group
            there (an F, a methyl, an O) changes seats with it, so the atom's bonds keep their directions."""
            a = xy_sp[anchor]
            nbrs = [g['atoms'][e['b' if e['a'] == m2i[anchor] else 'a']]['map'] for e in g['bonds'] if m2i[anchor] in (e['a'], e['b'])]
            degree = lambda q: sum(1 for e in g['bonds'] if m2i[q] in (e['a'], e['b'])
                                   and g['atoms'][e['b' if e['a'] == m2i[q] else 'a']]['map'] in xy_sp)
            seats = [q for q in nbrs if q in xy_sp and (q == end or (degree(q) == 1 and q not in (lmp, rmp)))]
            unit = lambda q: (lambda d: ((xy_sp[q][0] - a[0]) / d, (xy_sp[q][1] - a[1]) / d))(dist(xy_sp[q], a) or 1.0)
            best = max(seats, key=lambda q: (round(side * unit(q)[0], 6), -abs(unit(q)[1])))
            if best != end and side * unit(best)[0] > side * unit(end)[0] + 1e-6:
                ue, ub = unit(end), unit(best)
                xy_sp[best] = (a[0] + ue[0] * dist(xy_sp[best], a), a[1] + ue[1] * dist(xy_sp[best], a))
                xy_sp[end] = (a[0] + ub[0], a[1] + ub[1])
        if la == ra:
            cross_single(la)
        tidy_pendants(la, ra)
        outward(la, lmp, -1)
        outward(ra, rmp, 1)
        x_l, x_la = xy_sp[lmp][0], xy_sp[la][0]
        x_ra, x_r = xy_sp[ra][0], xy_sp[rmp][0]
        interior = [mp for mp in xy_sp if mp not in (lmp, rmp)]
        min_ix = min(xy_sp[mp][0] for mp in interior)
        max_ix = max(xy_sp[mp][0] for mp in interior)
        min_iy = min(xy_sp[mp][1] for mp in interior)
        max_iy = max(xy_sp[mp][1] for mp in interior)
        # Place left/right bracket bars crossing the continuation bonds while clearing interior atoms/labels.
        def _ink(mp):
            """(left, right) the bars keep clear of at atom mp: its label's box as drawn (H2N reaches left of the N)
            POLY_LABEL_CLEAR apart, or the vertex."""
            if _su.label_text(self.sp[sid], g['atoms'][m2i[mp]], xy_sp):
                bx = self.label_box(sid, mp, xy_sp)
                return bx[0] - POLY_LABEL_CLEAR, bx[2] + POLY_LABEL_CLEAR
            return xy_sp[mp][0] - 0.23, xy_sp[mp][0] + 0.23
        x1 = min([(x_l + x_la) / 2.0] + [_ink(mp)[0] for mp in interior])
        x2 = max([(x_ra + x_r) / 2.0] + [_ink(mp)[1] for mp in interior])
        if x1 > x2:
            x1, x2 = x2, x1
        # Solve bracket crossing + short outside segment s=0.38 ALONG the continuation bond.
        # Only keep sloping continuation bonds when |ux| >= 0.6 (i.e. +-30 deg zig-zag); steep +-60/+-120 deg
        # stubs off horizontal rings (Kevlar NH, PET/PBT/PESU/PPE O, PET/PBT/PTT/Kevlar C=O) snap cleanly horizontal.
        def _vertical_carbonyl(anchor_mp, end_mp):
            a_idx = m2i[anchor_mp]
            e_idx = m2i[end_mp]
            inc = [e for e in g['bonds'] if a_idx in (e['a'], e['b']) and e_idx not in (e['a'], e['b'])]
            if len(inc) == 2:
                for e in inc:
                    if e['order'] == 2:
                        o_idx = e['b'] if e['a'] == a_idx else e['a']
                        o_mp = g['atoms'][o_idx]['map']
                        if sum(o_idx in (x['a'], x['b']) for x in g['bonds']) == 1:
                            sign_y = -1.0 if xy_sp[o_mp][1] <= xy_sp[anchor_mp][1] else 1.0
                            xy_sp[o_mp] = (xy_sp[anchor_mp][0], xy_sp[anchor_mp][1] + sign_y)
    
        def spread(anchor, end, at):
            """Degrees between the continuation bond anchor-end (end at `at`) and the nearest other bond of the anchor."""
            a = xy_sp[anchor]
            others = [xy_sp[q] for q in (g['atoms'][e['b' if e['a'] == m2i[anchor] else 'a']]['map'] for e in g['bonds']
                                          if m2i[anchor] in (e['a'], e['b']) and m2i[end] not in (e['a'], e['b'])) if q in xy_sp]
            return min([adiff(ang(at[0] - a[0], at[1] - a[1]), ang(q[0] - a[0], q[1] - a[1])) for q in others] or [180.0])

        def free_end(anchor, end, bar, side, before):
            """A fitted end on another bond of its atom (a level end over a methyl drawn level) goes back, the carbonyl O
            turned with it too, and takes the direction on the 30-degree lattice, outward, at least POLY_SPREAD from the
            atom's other bonds, that crosses the bar soonest."""
            if spread(anchor, end, xy_sp[end]) >= POLY_SPREAD:
                return
            fitted = dict(xy_sp)
            xy_sp.update(before)
            a = xy_sp[anchor]
            best = None
            for deg in range(0, 360, 30):
                ux, uy = vec(deg)
                if side * ux < 0.5:
                    continue
                t_end = max(1.0, (bar - a[0]) / ux + 0.38)
                at = (a[0] + ux * t_end, a[1] + uy * t_end)
                if spread(anchor, end, at) >= POLY_SPREAD and (best is None or t_end < best[0]):
                    best = (t_end, at)
            if best is None:
                xy_sp.update(fitted)
            else:
                xy_sp[end] = best[1]

        before = dict(xy_sp)
        v_l = (xy_sp[lmp][0] - xy_sp[la][0], xy_sp[lmp][1] - xy_sp[la][1])
        len_l = math.hypot(*v_l) or 1.0
        ux_l, uy_l = v_l[0] / len_l, v_l[1] / len_l
        if x_l > x1 - 0.25 or -ux_l < 0.6 or (-ux_l >= 0.6 and (x_la - x1) / (-ux_l) + 0.38 > len_l):
            t_cross_l = (x_la - x1) / (-ux_l) if -ux_l >= 0.6 else 99.0
            t_end_l = max(1.0, t_cross_l + 0.38)
            if -ux_l >= 0.6 and t_end_l <= 2.1:
                new_l = (xy_sp[la][0] + ux_l * t_end_l, xy_sp[la][1] + uy_l * t_end_l)
            else:
                new_l = (min(x_l, x1 - 0.38), xy_sp[la][1])
                _vertical_carbonyl(la, lmp)
            xy_sp[lmp] = new_l
        free_end(la, lmp, x1, -1, before)
        before = dict(xy_sp)
        v_r = (xy_sp[rmp][0] - xy_sp[ra][0], xy_sp[rmp][1] - xy_sp[ra][1])
        len_r = math.hypot(*v_r) or 1.0
        ux_r, uy_r = v_r[0] / len_r, v_r[1] / len_r
        if x_r < x2 + 0.25 or ux_r < 0.6 or (ux_r >= 0.6 and (x2 - x_ra) / ux_r + 0.38 > len_r):
            t_cross_r = (x2 - x_ra) / ux_r if ux_r >= 0.6 else 99.0
            t_end_r = max(1.0, t_cross_r + 0.38)
            if ux_r >= 0.6 and t_end_r <= 2.2:
                new_r = (xy_sp[ra][0] + ux_r * t_end_r, xy_sp[ra][1] + uy_r * t_end_r)
            else:
                new_r = (max(x_r, x2 + 0.38), xy_sp[ra][1])
                _vertical_carbonyl(ra, rmp)
            xy_sp[rmp] = new_r
        free_end(ra, rmp, x2, 1, before)
        pad_y = max(float(b.get('pad', 0.45)), 0.62)
        rmp_bot = 0.78 if poly.get('end_style') == 'cut' else (0.55 if xy_sp[rmp][1] > xy_sp[ra][1] + 0.05 else 0.35)
        y1 = min(min_iy - pad_y, xy_sp[lmp][1] - 0.35, xy_sp[rmp][1] - 0.35)
        y2 = max(max_iy + pad_y, xy_sp[lmp][1] + 0.35, xy_sp[rmp][1] + rmp_bot)
        return (x1, y1, x2, y2)

    def arrange(self):
        spec = self.spec
        bpt = self.style['bond_length_pt']
        size = self.style['font_size_pt']
        pboxes, ptexts = {}, {}
        for p in self.panels:
            self.free_pairs[p['id']] = self.free_plus(p)     # found anew where the species stand; the input stays as given
            self.plus_room(p)
            self.name_room(p)
            self.poly_frames[p['id']] = {bi: self.polymer_frame(b) for bi, b in enumerate(p['boxes']) if b.get('polymer')}
            sids = ['%s.%s' % (p['id'], k) for k in p['species']]
            box = self.bbox(sids) if sids else (0.0, -0.5, 2.0, 0.5)
            ptexts[p['id']] = self.place_texts(p['id'])
            # an "xy" text wholly below the structures of a titled panel is a note to the title: it goes on a line
            # under the title, centered with it (placed with the titles), so the title stays just under the structures
            for t in ptexts[p['id']]:
                if p.get('title') and sids and not t.get('near') and t['text'] != '+' and t['box'][1] > box[3]:
                    t['under_title'] = True
            for t in ptexts[p['id']]:                 # the panel's box holds its texts too
                if t.get('under_title'):
                    continue
                box = (min(box[0], t['box'][0]), min(box[1], t['box'][1]), max(box[2], t['box'][2]), max(box[3], t['box'][3]))
            # the box reaches down to the descenders (g, j, p, q, y) of its lowest names and texts, so that the
            # title keeps its white under them
            from specutil import plain_text as _plain
            desc = DESCENT * size / bpt
            low = [self.label_box(sid, m, self.expanded(sid, self.xy[sid]), name=True)
                   for sid in sids for m in self.residue_names_with_descent(sid)]
            low += [t['box'] for t in ptexts[p['id']] if not t.get('under_title')
                    and re.search('[gjpqy]', _plain(t['text']).split('\n')[-1])]
            for b in low:
                box = (box[0], box[1], box[2], max(box[3], b[3] + desc))
            pboxes[p['id']] = box
            for fi, frame in enumerate(p['boxes']):
                if frame.get('ts'):
                    bx = self.bbox(['%s.%s' % (p['id'], k) for k in frame['species']])
                    # Reserve room for brackets and the upper-right double dagger.
                    box = (min(box[0], bx[0] - .4), min(box[1], bx[1] - 1.0),
                           max(box[2], bx[2] + 1.0), max(box[3], bx[3] + .4))
                elif frame.get('polymer'):
                    # the brackets, and the subscript to the right of the lower end of the right bar (octet_draw.py: its
                    # capitals' middle 0.05 below that end, at 0.85 of the label size), its descenders included
                    x1, y1, x2, y2 = self.poly_frames[p['id']][fi]
                    sub = _plain(frame['polymer']['subscript'])
                    sub_pt = size * 0.85
                    low = y2 + 0.05 + CAP * sub_pt / bpt / 2.0 + (DESCENT * sub_pt / bpt if re.search('[gjpqy]', sub) else 0.0)
                    box = (min(box[0], x1), min(box[1], y1), max(box[2], x2 + 0.30 + text_width(sub, sub_pt, bpt)), max(box[3], low))
            pboxes[p['id']] = box
        # reaction arrows: length per row = longest label + margins (at least ARROW_MIN)
        arrows = spec['reaction_arrows']
        need = {}
        for r in arrows:
            w = max([text_width(t, size, bpt) for t in (r.get('above'), r.get('below')) if t] or [0.0])
            need[(r['from'], r['to'])] = max(ARROW_MIN, w + 0.8) if r.get('length') is None else float(r['length'])
        # titles (centered under each panel's structures, below) of two neighbors in a row keep TITLE_SEP between
        # them: the gap between the two panels' boxes this needs
        from specutil import plain_text
        title_pt = float(self.style.get('title_size_pt') or size)

        def title_cx(pid):
            """The middle of the panel's structures (all its species), or of its box when it has none."""
            p = self.panels[self.pidx[pid]]
            ab = self.bbox(['%s.%s' % (pid, k) for k in p['species']]) if p['species'] else pboxes[pid]
            return (ab[0] + ab[2]) / 2.0

        def title_span(pid):
            p = self.panels[self.pidx[pid]]
            if not p.get('title'):
                return None
            cx, w = title_cx(pid), text_width(plain_text(p['title']), title_pt, bpt)
            return cx - w / 2.0, cx + w / 2.0

        def title_gap(prev, pid):
            a, b = title_span(prev), title_span(pid)
            return 0.0 if a is None or b is None else TITLE_SEP + (a[1] - pboxes[prev][2]) + (pboxes[pid][0] - b[0])
        rows = spec['rows'] if (spec.get('raw') or {}).get('rows') else self.wrap_rows(spec['rows'][0], pboxes, need, title_gap)
        row_of = {pid: ri for ri, row in enumerate(rows) for pid in row}
        col_of = {pid: ci for row in rows for ci, pid in enumerate(row)}
        # drawing.last_panel_below: a last row of one panel stands under the last panel of the row above it, and the
        # arrow between them runs down (by default it stays at the end of the upper row, as the ACS Style Guide asks)
        below = None
        if spec.get('drawing', {}).get('last_panel_below') and len(rows) > 1 and len(rows[-1]) == 1:
            lp, lq = rows[-1][0], rows[-2][-1]
            if any(r['from'] == lq and r['to'] == lp and 'from_pt' not in r for r in arrows):
                col_of[lp], below = col_of[lq], (lp, lq)
        column_arrows = {(r['from'], r['to']) for r in arrows
                         if abs(row_of[r['from']] - row_of[r['to']]) == 1
                         and col_of[r['from']] == col_of[r['to']]}
        # the arrow from a row's last panel to the next row's first stands at the right end of its row, level with the
        # row's other arrows and as long; the next row starts without one, flush with the rows above
        wrap_arrows = {(r['from'], r['to']) for r in arrows
                       if 'from_pt' not in r and row_of[r['to']] == row_of[r['from']] + 1 and col_of[r['to']] == 0
                       and col_of[r['from']] == len(rows[row_of[r['from']]]) - 1
                       and (r['from'], r['to']) not in column_arrows}
        for r in arrows:                               # a vertical arrow's labels stand beside it: their height, not
            if (r['from'], r['to']) in column_arrows and r.get('length') is None:   # their width, sets its length
                lines = max([len(str(t).split('\n')) for t in (r.get('above'), r.get('below')) if t] or [0])
                need[(r['from'], r['to'])] = max(ARROW_MIN, lines * TEXT_LINE * size / bpt + 0.8)
        for row in rows:                               # an arrow without a given length grows to keep the titles apart
            for prev, pid in zip(row, row[1:]):
                for r in arrows:
                    if {r['from'], r['to']} == {prev, pid} and r.get('length') is None:
                        need[(r['from'], r['to'])] = max(need[(r['from'], r['to'])], title_gap(prev, pid) - 2 * ARROW_GAP)
        row_len = {}                                   # every arrow of a row gets the same length
        for (a, b), L in need.items():
            if (a, b) not in column_arrows:            # (a vertical arrow into the row is not one of them)
                ri = row_of[a] if (a, b) in wrap_arrows else row_of[b]
                row_len[ri] = max(row_len.get(ri, 0.0), L)
        offsets = {}
        y_cursor = 0.0
        row_boxes = []
        for ri, row in enumerate(rows):
            x_cursor = 0.0
            # Panels of a row share the middle height of their structures (the tallest panel's), so the row's
            # arrows run through the middle of every panel
            def smid(q):
                pp = self.panels[self.pidx[q]]
                sb = self.bbox(['%s.%s' % (q, k) for k in pp['species']]) if pp['species'] else pboxes[q]
                return self.panel_middle(q, pboxes[q]), sb[3] - sb[1]
            line = smid(max(row, key=lambda q: smid(q)[1]))[0]
            drop = {}
            # a panel sharing species with panels before it in the row (the same key, atoms of the same maps) is set
            # at the median of the heights those atoms ask for over all those panels, so the compounds that stay put
            # run level along the row and the atoms of a reacting one (which move) do not pull it off
            for ci, q in enumerate(row):
                asks = [drop[prev] + self.xy['%s.%s' % (prev, k)][m][1] - self.xy['%s.%s' % (q, k)][m][1]
                        for prev in row[:ci]
                        for k in self.panels[self.pidx[q]]['species']
                        if '%s.%s' % (prev, k) in self.xy and '%s.%s' % (q, k) in self.xy
                        for m in self.xy['%s.%s' % (q, k)] if m in self.xy['%s.%s' % (prev, k)]]
                if asks:
                    asks.sort()
                    n = len(asks)
                    drop[q] = asks[n // 2] if n % 2 else (asks[n // 2 - 1] + asks[n // 2]) / 2.0
                    continue
                drop[q] = line - smid(q)[0]
            bottom = max(pboxes[p][3] + drop[p] for p in row)
            top = min(pboxes[p][1] + drop[p] for p in row)
            dy = 0.0 if ri == 0 else y_cursor - top
            for ci, pid in enumerate(row):
                box = pboxes[pid]
                incoming = [r for r in arrows if r['to'] == pid]
                left_arrow = None
                if ci == 0:
                    for r in incoming:
                        if row_of[r['from']] != ri and col_of[r['from']] != ci and (r['from'], pid) not in wrap_arrows:
                            left_arrow = r
                if ci > 0:
                    prev = row[ci - 1]
                    joined = [r for r in arrows if {r['from'], r['to']} == {prev, pid}]
                    gap = (2 * ARROW_GAP + row_len.get(ri, ARROW_MIN)) if joined else max(PANEL_GAP, title_gap(prev, pid))
                    x_cursor = offsets[prev][0] + pboxes[prev][2] + gap
                elif left_arrow is not None:
                    x_cursor = 2 * ARROW_GAP + row_len.get(ri, ARROW_MIN)
                offsets[pid] = (x_cursor - box[0], dy + drop[pid])
                if below and pid == below[0]:          # centered under the panel it comes from
                    lq = below[1]
                    cx = offsets[lq][0] + (pboxes[lq][0] + pboxes[lq][2]) / 2.0
                    offsets[pid] = (cx - (box[0] + box[2]) / 2.0, dy + drop[pid])
            row_boxes.append((top + dy, bottom + dy))
            # A vertical arrow needs its full length below the title and above the next panel.
            column_lengths = [need[(a, b)] for a, b in column_arrows if min(row_of[a], row_of[b]) == ri]
            row_gap = max([ROW_GAP] + [L + 0.6 for L in column_lengths])
            notes = [TEXT_LINE * t['size'] / bpt for q in row for t in ptexts[q] if t.get('under_title')]
            y_cursor = bottom + dy + TITLE_GAP + 0.5 + row_gap + max(notes or [0.0])
        # titles: one height per row, centered under each panel's structures
        titles = {}
        for ri, row in enumerate(rows):
            ty = row_boxes[ri][1] + TITLE_GAP
            for pid in row:
                titles[pid] = (title_cx(pid) + offsets[pid][0], ty)
                for t in ptexts[pid]:             # a note to the title: the line under it, centered with it
                    if t.get('under_title'):
                        w = t['box'][2] - t['box'][0]
                        h = t['box'][3] - t['box'][1]
                        cx = title_cx(pid)
                        cy = ty - offsets[pid][1] + TEXT_LINE * max(title_pt, t['size']) / bpt
                        t.update(x=cx, y=cy, align='center', box=(cx - w / 2.0, cy - h / 2.0, cx + w / 2.0, cy + h / 2.0))
        # move everything into the figure frame
        xy_out = {}
        for sid, xy in self.xy.items():
            ox, oy = offsets[self.sp[sid]['panel']]
            xy_out[sid] = {m: (x + ox, y + oy) for m, (x, y) in xy.items()}
        # reaction arrows: the straight arrows of a row (with one leaving it for the next row, and any other coming into
        # it from outside) share one height, the mean of the middle heights of the row's panels (the species of a panel
        # taken as one)
        def mid(pid):
            p = self.panels[self.pidx[pid]]
            return self.panel_middle(pid, pboxes[pid]) + offsets[pid][1]
        row_y = {ri: sum(mid(q) for q in row) / len(row) for ri, row in enumerate(rows)}
        # a row with a compound in more than one of its panels (the same key) puts its arrows at the mean middle height
        # of that compound's boxes instead
        for ri, row in enumerate(rows):
            keys = [k for q in row for k in self.panels[self.pidx[q]]['species']]
            mids = []
            for q in row:
                sids = ['%s.%s' % (q, k) for k in self.panels[self.pidx[q]]['species']
                        if keys.count(k) > 1 and '%s.%s' % (q, k) in self.xy]
                if sids:
                    b = self.bbox(sids)
                    mids.append((b[1] + b[3]) / 2.0 + offsets[q][1])
            if mids:
                row_y[ri] = sum(mids) / len(mids)
        rarrows = []
        for r in arrows:
            a, b = r['from'], r['to']
            (oxa, oya), (oxb, oyb) = offsets[a], offsets[b]
            ba = (pboxes[a][0] + oxa, pboxes[a][1] + oya, pboxes[a][2] + oxa, pboxes[a][3] + oya)
            bb = (pboxes[b][0] + oxb, pboxes[b][1] + oyb, pboxes[b][2] + oxb, pboxes[b][3] + oyb)
            L = row_len.get(row_of[b], ARROW_MIN)
            if (a, b) in column_arrows:
                # Column layout takes precedence over old hand-positioned endpoints. Use the common x range,
                # not one panel's anchor: the anchor can move when the reacting part changes between rows.
                x = (max(ba[0], bb[0]) + min(ba[2], bb[2])) / 2.0
                upper, lower_box = (a, bb) if row_of[a] < row_of[b] else (b, ba)
                # it starts just under the upper panel's title, so it runs beside the title (TITLE_SEP / 2 from its
                # ends) when the common x range has room there, the nearer side first
                span = title_span(upper)
                if span is not None:
                    lo_t, hi_t = span[0] + offsets[upper][0] - TITLE_SEP / 2.0, span[1] + offsets[upper][0] + TITLE_SEP / 2.0
                    lo_c, hi_c = max(ba[0], bb[0]), min(ba[2], bb[2])
                    if lo_t < x < hi_t:
                        sides = sorted([c for c in (lo_t, hi_t) if lo_c <= c <= hi_c], key=lambda c: abs(c - x))
                        if sides:
                            x = sides[0]
                y1, y2 = titles[upper][1] + 0.6, lower_box[1] - 0.5
                if row_of[a] > row_of[b]:
                    y1, y2 = y2, y1
                rarrows.append({'kind': r['kind'], 'x1': x, 'y1': y1, 'x2': x, 'y2': y2,
                                'above': r.get('above'), 'below': r.get('below'), 'column_panels': [a, b]})
            elif 'from_pt' in r and 'to_pt' in r:         # end points given as an atom of the figure plus an offset
                (x1, y1), (x2, y2) = [(xy_out[r[k]['sid']][r[k]['atom']][0] + r[k]['dxy'][0],
                                       xy_out[r[k]['sid']][r[k]['atom']][1] + r[k]['dxy'][1]) for k in ('from_pt', 'to_pt')]
                rarrows.append({'kind': r['kind'], 'x1': x1, 'y1': y1, 'x2': x2, 'y2': y2, 'above': r.get('above'), 'below': r.get('below')})
            elif row_of[a] == row_of[b] and col_of[b] == col_of[a] + 1:
                y = row_y[row_of[b]]
                x1 = ba[2] + ARROW_GAP
                x2 = bb[0] - ARROW_GAP
                rarrows.append({'kind': r['kind'], 'x1': x1, 'y1': y, 'x2': x2, 'y2': y, 'above': r.get('above'), 'below': r.get('below')})
            elif row_of[a] == row_of[b] and col_of[a] == col_of[b] + 1:
                y = row_y[row_of[b]]
                rarrows.append({'kind': r['kind'], 'x1': ba[0] - ARROW_GAP, 'y1': y, 'x2': bb[2] + ARROW_GAP, 'y2': y,
                                'above': r.get('above'), 'below': r.get('below')})
            elif (a, b) in wrap_arrows:
                y, L = row_y[row_of[a]], row_len.get(row_of[a], ARROW_MIN)
                rarrows.append({'kind': r['kind'], 'x1': ba[2] + ARROW_GAP, 'y1': y, 'x2': ba[2] + ARROW_GAP + L, 'y2': y,
                                'above': r.get('above'), 'below': r.get('below')})
            else:
                y = row_y[row_of[b]]
                rarrows.append({'kind': r['kind'], 'x1': bb[0] - ARROW_GAP - L, 'y1': y, 'x2': bb[0] - ARROW_GAP, 'y2': y,
                                'above': r.get('above'), 'below': r.get('below')})
        for ra, r in zip(rarrows, arrows):                # one drawn arrow per asked arrow, in order
            ra['from'], ra['to'] = r['from'], r['to']
            if r.get('summary'):
                ra['summary'] = True
            if r.get('weight') == 'bold':
                ra['weight'] = 'bold'
            if r.get('ratio') is not None:
                ra['ratio'] = float(r['ratio'])
        # texts and boxes per panel
        out_panels = {}
        for p in self.panels:
            pid = p['id']
            ox, oy = offsets[pid]
            texts = [{'text': t['text'], 'x': t['x'] + ox, 'y': t['y'] + oy, 'size': t['size'], 'align': t['align'],
                      **({'near': t['near']} if t.get('near') else {})} for t in ptexts[pid]]
            boxes = []
            for bi, b in enumerate(p['boxes']):
                sids = ['%s.%s' % (pid, k) for k in b['species']]
                if b.get('polymer'):
                    x1, y1, x2, y2 = self.poly_frames[pid][bi]
                    boxes.append({'x1': x1 + ox, 'y1': y1 + oy, 'x2': x2 + ox, 'y2': y2 + oy, 'kind': 'brackets',
                                  'polymer': dict(b['polymer'], atoms=sids)})
                else:
                    bx = self.bbox(sids)
                    boxes.append({'x1': bx[0] + ox - b['pad'], 'y1': bx[1] + oy - b['pad'], 'x2': bx[2] + ox + b['pad'], 'y2': bx[3] + oy + b['pad'], 'kind': b.get('kind', 'box'),
                                  **({'ts': b['ts'], 'ts_species': sids} if b.get('ts') else {})})
            out_panels[pid] = {'title': titles.get(pid), 'texts': texts, 'boxes': boxes,
                               'bbox': (pboxes[pid][0] + ox, pboxes[pid][1] + oy, pboxes[pid][2] + ox, pboxes[pid][3] + oy),
                               'offset': offsets[pid]}
        return {'xy': xy_out, 'panels': out_panels, 'reaction_arrows': rarrows, 'notes': self.notes,
                'bond_style': self.bond_styles(xy_out), 'move': self.move_hints(xy_out)}

    # ---- bond styles (wedges from the SMILES chirality, or given) and which end moves when a bond is lengthened
    def bond_styles(self, xy_out):
        out = {}
        for sid, sp in self.sp.items():
            mol = self.mol[sid]
            styles = {}
            if any(a.get('chiral') for a in mol.atoms):
                try:
                    Chem, _ = _rdkit()
                    m = _rd_mol(mol, sp['smiles_written'])
                    conf = Chem.Conformer(mol.n)
                    for i in range(mol.n):
                        x, y = xy_out[sid][mol.map[i]]
                        conf.SetAtomPosition(i, (x, -y, 0.0))
                    m.AddConformer(conf, assignId=True)
                    Chem.WedgeMolBonds(m, m.GetConformer())
                    for b in m.GetBonds():
                        d = b.GetBondDir()
                        if d in (Chem.BondDir.BEGINWEDGE, Chem.BondDir.BEGINDASH):
                            a1, a2 = mol.map[b.GetBeginAtomIdx()], mol.map[b.GetEndAtomIdx()]
                            styles[frozenset((a1, a2))] = ('wedge' if d == Chem.BondDir.BEGINWEDGE else 'hash', (a1, a2))
                    styles = iupac_stereobonds(mol, xy_out[sid], styles)
                except LayoutError:
                    self.notes.append('%s: chirality given but RDKit is missing: no wedges drawn' % sid)
            for (a, b), st in sp['bond_style'].items():
                styles[frozenset((a, b))] = (st, (a, b))
            # An unknown alkene end with two substituents needs both single bonds wavy.
            for (a, b), st in sp['bond_style'].items():
                if st != 'wavy':
                    continue
                for end in (a, b):
                    i = mol.idx[end]
                    if any(mol.order[frozenset((i, j))] == 2 for j in mol.adj[i]):
                        singles = [j for j in mol.adj[i] if mol.order[frozenset((i, j))] == 1]
                        for j in singles:
                            if j not in mol.stereogenic:
                                styles[frozenset((end, mol.map[j]))] = ('wavy', (end, mol.map[j]))
            out[sid] = styles
        return out

    def move_hints(self, xy_out):
        return {(sid, e): v[0] for sid, moves in self.moves.items() for e, v in moves.items()}


def compute(spec):
    """Layout of a loaded format-2 spec (specutil.load_spec): see Layout.arrange for the result."""
    return Layout(spec).run()
