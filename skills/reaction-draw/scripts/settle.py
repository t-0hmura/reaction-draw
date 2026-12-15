"""Places of the molecules of each panel chosen by one score, as in map label placement.

Layout.run calls settle last, before arrange.  In each panel of two or more molecules, a local search starts from
where the molecules stand and, each round, prices every move at once with numpy: a rigid shift of a molecule after
the first, the shortest shift that clears it of the others, a seat fitted to its hydrogen bonds, the seats of two
molecules whose dotted lines cross, and a terminal group holding a hydrogen bond turned over its single bond, or over a
double bond to an end whose two other atoms are alike (alone or with its partners re-seated).  The few best moves are
priced with the whole score and the best is taken while it lowers it.  When it stops with a dotted line still crossing
or touching, a group at an end of that line is turned, its partners re-seated in turn and the search run again (_kick),
kept when the score drops.  Where the molecules stood before is only the start: a move is never penalized for its size.

The score: 100 per predicted crossing or contact of a dotted line (with a bond, another dotted line, another atom's
label, or a curved arrow's chord, or a bond of its own end atom it leaves within HB_ANGLE of, twice that for a double or 1.5 bond) and per third molecule's
bond or label a curved arrow cannot keep off on any of the arcs the router tries first (ARC_BENDS); 2000 per bond the white
between two molecules falls short of SPECIES_GAP (the species_gap check's measure); 100 per bond a dotted span falls
short of the IUPAC span; 100 per bond reacting atoms stand beyond reach of each other; 10 x weight per bond
hydrogen-bonded atoms stand beyond their contact distance; and, for the moves priced, the letters' collisions
(layout_repair.panel_cost) and the texts placed after settle (_text_cost).

A panel with a requested rank also gets its other settled layouts (_candidates), which draw_figure.first_layout scores when
the drawing of the best one fails.
"""

import collections
import math

import numpy as np

import molecule_layout as layout
import layout_repair as lr
import spec_data as specutil

ROUNDS = 8              # moves taken per panel at most
SEATS = 8               # seats per molecule tried (the best by the seat step's own ranking)
SHIFTS = (0.3, 0.7)     # rigid shifts (bonds) in 8 directions
PRICED = 5              # moves of each round priced with the whole panel score (the letters' collisions too)
CHUNK = 256             # rows scored per numpy pass
GAP = 2000              # score per bond the white between two molecules falls short of SPECIES_GAP
ARROW_BAND = 0.25       # a dotted line, or a third molecule's bond or label, this near (bonds) the chord of a curved
                        # arrow meets the arrow's bulge
HEAD_BOND_FROM = 0.15   # the other bonds of an atom an arrow between molecules reaches block it from this far out (bonds)
HEAD_BAND = 0.1         # ... when its arc runs this near (bonds): a head that comes in along one of them covers it
# a charge on a labelled atom (a metal's 2+ or a radical's +), written as text where Octet's signSpot puts it: up
# right of the symbol, else up left, when 30 degrees or more off every bond, else out in the widest gap between them;
# its size and offsets against the cap height (measured on metal_1: 8.1 x 5.0 pt beside a 6.95 pt Zn)
SIGN_W, SIGN_H = 1.17, 0.72   # the sign's box (cap heights)
SIGN_IN = 0.07                # how far it reaches back over the atom (cap heights)
SIGN_OUT = 1.3                # from the atom to its middle in a gap (cap heights)
REACH = 2.0             # reacting atoms farther apart than their contact distance plus this (bonds) leave their arrow
REACH_W = 100           # no clear route: score per bond beyond it
LABEL_CLEAR = 0.1       # a dotted line's drawn part closer than this to another atom's label: a contact (bonds);
                        # the label's white cuts its dots
ARC_BENDS = (0.1, -0.1, 0.18, -0.18, 0.3, -0.3, 0.45, -0.45)
                        # the bends the arrow router tries first (adapter.ts BENDS, and 0.1 when it repairs): a curved
                        # arrow is blocked by the ink near the least blocked of these arcs, not only by its chord
ARC_STEPS = 6           # segments an arc is priced in
HB_ANGLE = 30.0         # a dotted line leaving an atom closer than this (degrees) to a bond of that atom runs along
                        # the bond: a contact (its dots merge with the bond's line); twice this to a bond drawn with a
                        # second line beside it (double, 1.5), whose line or dashes stand on one side of the axis
QUICK_ROUNDS = 4            # rounds of the quick search that settles each other candidate
REGROUPED = 7               # other candidates regrouped (_kick) before they are listed: those draw_figure.first_layout
                            # scores (draw_figure.FIRST_RANKS)
KICKS = 2                   # compound moves (_kick) taken per panel at most, each followed by the descent's rounds
SEATS_TRIED = 3             # seats a hydrogen-bonded molecule starts from for other candidates, in a panel without reacting pairs
ORBIT = range(60, 360, 60)  # turns (degrees) of a reacting molecule about its partner's end tried for other candidates
CIRCLE_HALF = 0.26          # half the size (bonds) of a charge circle (7.4 pt across)
CIRCLE_OFF = 0.3            # the circle's middle this far (bonds) outside the label box
ORIENT_W = 4.0          # score of a molecule drawn mirrored against the same molecule in the nearest earlier panel,
                        # or turned half round (a smaller turn in proportion): far under a crossing (100) or a bond
                        # short of white (GAP), so it only chooses among places that are otherwise about as good
SEAT_BOND_DEG = 35.0        # a seat this near (degrees) the direction of one of the atom's bonds is taken by the bond
CORRIDOR_DEG = 75.0         # ... and this near the direction of a curved arrow's other end, by the arrow (adapter.ts)
SEAT_LEAST_DEG = 26.0       # with no open seat, the drawing still keeps a circle this far from the atom's bonds
PAIR_OFF = 0.14             # a reacting lone pair's two dots (adapter.ts placeLonePairs): their middle this far (bonds)
                            # outside the label box,
PAIR_DEPTH = 0.06           # ... their half extent (bonds) along the seat's direction (a dot's 0.9 pt radius),
PAIR_SPAN = 0.19            # ... and across it (dots 3.8 pt apart)
AXIAL = np.array([(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)])
PAIR_SEAT_TIE_DEG = 15.0    # a reacting pair's seat on the narrow side of the bond its hook comes back onto counts this many
                            # degrees farther from what it attacks (adapter.ts narrowSide)
                            # the seats a circle can own: on a diagonal it stands too far from its letter (adapter.ts)
_SETTLED = collections.OrderedDict()
_FOUND = collections.OrderedDict()     # settle's distinct layouts per panel input, for the ranks draw_figure.first_layout asks     # the result per panel input: retries lay out the same panels again


# ---------------------------------------------------------------- geometry in arrays

def _seg_seg(a, b, c, d):
    """Distance between segments a-b and c-d (arrays [..., 2] that broadcast); 0 when they cross."""
    def cross(u, v):
        return u[..., 0] * v[..., 1] - u[..., 1] * v[..., 0]
    def pt_seg(p, s, e):
        se = e - s
        n = np.maximum((se ** 2).sum(-1), 1e-18)
        t = np.clip(((p - s) * se).sum(-1) / n, 0.0, 1.0)
        q = s + t[..., None] * se
        return np.hypot(p[..., 0] - q[..., 0], p[..., 1] - q[..., 1])
    d1, d2 = cross(b - a, c - a), cross(b - a, d - a)
    d3, d4 = cross(d - c, a - c), cross(d - c, b - c)
    hit = (d1 * d2 < 0) & (d3 * d4 < 0)
    near = np.minimum(np.minimum(pt_seg(a, c, d), pt_seg(b, c, d)), np.minimum(pt_seg(c, a, b), pt_seg(d, a, b)))
    return np.where(hit, 0.0, near)


def _seg_box(a, b, box):
    """Distance between segment a-b and box (x1, y1, x2, y2) (arrays that broadcast); 0 when they meet."""
    x1, y1, x2, y2 = box[..., 0], box[..., 1], box[..., 2], box[..., 3]
    inside = ((x1 <= a[..., 0]) & (a[..., 0] <= x2) & (y1 <= a[..., 1]) & (a[..., 1] <= y2)) | \
             ((x1 <= b[..., 0]) & (b[..., 0] <= x2) & (y1 <= b[..., 1]) & (b[..., 1] <= y2))
    # the four sides at once, on a last axis
    c0 = np.stack([np.stack(c, -1) for c in ((x1, y1), (x2, y1), (x2, y2), (x1, y2))], -2)
    d = _seg_seg(a[..., None, :], b[..., None, :], c0, np.roll(c0, -1, axis=-2)).min(axis=-1)
    return np.where(inside, 0.0, d)


def _arc(a, b, bend, steps=ARC_STEPS):
    """Points (..., steps + 1, 2) along the arc from a to b whose middle stands bend x the chord off it, as
    Octet's arrowPath draws a bent arrow (a parabola through the same middle; the arcs the router uses are shallow)."""
    t = np.linspace(0.0, 1.0, steps + 1)
    d = b - a
    n = np.stack((-d[..., 1], d[..., 0]), -1)
    return (a[..., None, :] + t[:, None] * d[..., None, :]
            + (4.0 * bend * t * (1.0 - t))[:, None] * n[..., None, :])


def _arc_blocked(a, b, P, Q, B, W=None, WB=None):
    """For each row, the fewest bonds (P-Q, (R, E, 2)) and label boxes (B, (R, J, 4)) within ARROW_BAND of one arc
    a -> b ((R, 2)) of ARC_BENDS: the ink a curved arrow between these ends cannot keep off. W (E,): each bond's own
    band in place of ARROW_BAND; WB (J,): each box's."""
    # every arc lies in its chord's box grown by its bend x the chord: a bond or box farther than ARROW_BAND from the box
    # of all the rows' arcs counts in no row, and a row at 0 stays there (the same counts, fewer distances)
    grow = max(abs(x) for x in ARC_BENDS) * float(np.hypot(*(b - a).T).max()) + ARROW_BAND + 1e-6
    lo, hi = np.minimum(a, b).min(axis=0) - grow, np.maximum(a, b).max(axis=0) + grow
    if P is not None:
        out = (((P[..., 0] < lo[0]) & (Q[..., 0] < lo[0])) | ((P[..., 0] > hi[0]) & (Q[..., 0] > hi[0]))
               | ((P[..., 1] < lo[1]) & (Q[..., 1] < lo[1])) | ((P[..., 1] > hi[1]) & (Q[..., 1] > hi[1]))).all(axis=0)
        W = np.full(P.shape[1], ARROW_BAND) if W is None else np.asarray(W, dtype=float)
        P, Q, W = (P[:, ~out], Q[:, ~out], W[~out]) if (~out).any() else (None, None, None)
    if B is not None:
        out = ((B[..., 2] < lo[0]) | (B[..., 0] > hi[0]) | (B[..., 3] < lo[1]) | (B[..., 1] > hi[1])).all(axis=0)
        WB = np.full(B.shape[1], ARROW_BAND) if WB is None else np.asarray(WB, dtype=float)
        B, WB = (B[:, ~out], WB[~out]) if (~out).any() else (None, None)
    best = np.full(len(a), np.inf)
    if P is None and B is None:
        return np.zeros(len(a))
    for bend in ARC_BENDS:
        rows = np.nonzero(best > 0)[0]
        if not len(rows):
            break
        arc = _arc(a[rows], b[rows], bend)
        count = np.zeros(len(rows))
        s0, s1 = arc[:, :-1, None], arc[:, 1:, None]          # every segment of the arc at once: (rows, steps, 1, 2)
        if P is not None:
            d = _seg_seg(s0, s1, P[rows][:, None], Q[rows][:, None]).min(axis=1)
            count += (d < W).sum(axis=1)
        if B is not None:
            d = _seg_box(s0, s1, B[rows][:, None]).min(axis=1)
            count += (d < WB).sum(axis=1)
        best[rows] = np.minimum(best[rows], count)
    return best


def _exit(p, q, box):
    """How far along p -> q (a fraction) the segment leaves box, which holds p (0 when it does not)."""
    x1, y1, x2, y2 = box[..., 0], box[..., 1], box[..., 2], box[..., 3]
    inside = (x1 <= p[..., 0]) & (p[..., 0] <= x2) & (y1 <= p[..., 1]) & (p[..., 1] <= y2)
    t = np.ones(p.shape[:-1])
    for k, lo, hi in ((0, x1, x2), (1, y1, y2)):
        d = q[..., k] - p[..., k]
        with np.errstate(divide='ignore', invalid='ignore'):
            t = np.where(d > 1e-12, np.minimum(t, (hi - p[..., k]) / d), t)
            t = np.where(d < -1e-12, np.minimum(t, (lo - p[..., k]) / d), t)
    return np.where(inside, np.maximum(0.0, t), 0.0)


def _seat_pick(p, t, ok, pj=None, pk=None):
    """Index (R,) of the axial seat (AXIAL) a reacting pair at p (R, 2) takes among ok (R, S): the nearest in angle to t
    (R, 2), as adapter.ts placeLonePairs takes it.  For a hook back onto the pair's own bond p-pj, a seat on the side of
    that bond where the hook has less room (the angle at pj from pj->p to pj's next bond there; pk (R, K, 2) the other
    atoms bonded to pj) counts PAIR_SEAT_TIE_DEG farther (adapter.ts narrowSide)."""
    v = t - p
    cos = (v @ AXIAL.T) / np.maximum(np.hypot(v[:, 0], v[:, 1]), 1e-9)[:, None]
    ang = np.degrees(np.arccos(np.clip(cos, -1.0, 1.0)))                                  # (R, S)
    if pj is not None and pk is not None and pk.shape[1]:
        e, back, w = pj - p, p - pj, pk - pj[:, None]
        side = np.sign(e[:, None, 0] * AXIAL[None, :, 1] - e[:, None, 1] * AXIAL[None, :, 0])   # (R, S)
        # a bond of pj on a seat's side of p-pj turns from pj->p the other way than the seat turns from p->pj
        turn = np.sign(back[:, None, 0] * w[..., 1] - back[:, None, 1] * w[..., 0])            # (R, K)
        cw = (back[:, None] * w).sum(axis=-1) / np.maximum(
            np.hypot(back[:, 0], back[:, 1])[:, None] * np.hypot(w[..., 0], w[..., 1]), 1e-9)
        a = np.degrees(np.arccos(np.clip(cw, -1.0, 1.0)))
        room = {sg: np.where(turn == -sg, a, 180.0).min(axis=1) for sg in (1.0, -1.0)}          # (R,)
        narrow = np.where(side > 0, (room[1.0] < room[-1.0] - 1e-6)[:, None],
                          np.where(side < 0, (room[-1.0] < room[1.0] - 1e-6)[:, None], False))
        ang = ang + PAIR_SEAT_TIE_DEG * narrow
    return np.where(ok, -ang, -np.inf).argmax(axis=1)


# ---------------------------------------------------------------- one panel

class Panel(object):
    """The species of one panel, their candidate places as arrays, and the fixed index lists the score reads."""

    def __init__(self, lay, pid, sids, links, reach=()):
        self.lay, self.pid, self.sids, self.links, self.reach = lay, pid, sids, links, reach
        # Reversing the two ends does not create a second forming bond.
        heads = {}
        for ar in lay.panels[lay.pidx[pid]]['arrows']:
            if ar['electrons'] == 1 and ar['to'].get('members'):
                key = frozenset((r['sid'], r['atom']) for r in ar['to']['members'])
                heads[key] = heads.get(key, 0) + 1
        self.gaps = {}
        for sa, ma, sb, mb in lay.open_gaps(pid):
            key = frozenset(((sa, ma), (sb, mb)))
            # Keep the space reserved by place() for both arcs and their heads.
            self.gaps[key] = (lay.contact_dist(sa, (ma, None), sb, (mb, None)) if heads.get(key, 0) > 1 else 0.0)
        self.margin = lay.style['label_margin_pt'] / lay.style['bond_length_pt']
        self.height = layout.CAP * lay.style['font_size_pt'] / lay.style['bond_length_pt']
        self.info = {}
        for sid in sids:
            mol = lay.mol[sid]
            maps = [mol.map[i] for i in range(mol.n)]
            labeled = [i for i in range(mol.n) if mol.labeled(i)]
            pairs = [sorted(e) for e in mol.order]
            bonds = np.array(pairs, dtype=int).reshape(-1, 2)
            styles = lay.sp[sid].get('bond_style') or {}
            # a bond drawn with a second line beside it (double, triple, aromatic, a 1.5 bond's dashes): a dotted line
            # meets that line double_spacing off the bond's axis
            side = [lay.style['double_spacing'] if mol.order[frozenset(e)] != 1 or '1.5' in (
                styles.get((maps[e[0]], maps[e[1]])), styles.get((maps[e[1]], maps[e[0]]))) else 0.0 for e in pairs]
            self.info[sid] = {'maps': maps, 'pos': {m: k for k, m in enumerate(maps)}, 'labeled': labeled,
                              'plain': [i for i in range(mol.n) if not mol.labeled(i)], 'bonds': bonds,
                              'side': np.array(side, dtype=float),
                              'cuts': [(i, mol.adj[i][0]) for i in range(mol.n) if mol.adj[i] and
                                       specutil.atom_kind(lay.sp[sid], mol.atoms[i]) == 'cut']}
        # charge circles, which the drawing seats after settle (adapter.ts placeCharges) on an open seat (half a bond from
        # the other molecules, clear of the atom's bonds and hydrogen bonds and of where its curved arrows go), else on
        # the seat with the most of that white; the species_gap check measures them: (sid, map, half, off, refs of the
        # other ends of the atom's curved arrows)
        panel_spec = lay.panels[lay.pidx[pid]]
        aims = {}
        for ar in panel_spec['arrows']:
            f = ar['from']
            if f.get('atom2') is None and f['sid'] in sids:
                aims[(f['sid'], f['atom'])] = [(r['sid'], m) for r in lr._ends(ar['to']) for m in (r['atom'], r.get('atom2'))
                                               if m is not None and r['sid'] in sids]
        for ar in panel_spec['arrows']:
            t = ar['to']
            if t.get('atom2') is None and t['sid'] in sids:
                aims.setdefault((t['sid'], t['atom']), []).extend(
                    (r['sid'], m) for r in lr._ends(ar['from']) for m in (r['atom'], r.get('atom2')) if m is not None and r['sid'] in sids)
        # an atom whose lone pair a curved arrow starts from: the drawing seats those dots first, on the axial seat
        # facing the arrow's other end, which the circle cannot take then
        self.pair_aims = {(f['sid'], f['atom']): aims[(f['sid'], f['atom'])] for ar in panel_spec['arrows']
                          for f in (ar['from'],) if f.get('atom2') is None and (f['sid'], f['atom']) in aims
                          and ar.get('electrons', 2) == 2
                          and any((r['sid'], r['atom']) == (f['sid'], f['atom']) for r in panel_spec['lone_pairs'])}
        # the same atoms with the arrow's own far end only (adapter.ts pairSeat aims the dots at it): {(sid, map): refs}
        self.pair_ends = {(f['sid'], f['atom']): [(r['sid'], m) for r in lr._ends(ar['to']) for m in (r['atom'], r.get('atom2'))
                                                  if m is not None and r['sid'] in sids]
                          for ar in panel_spec['arrows'] for f in (ar['from'],) if (f['sid'], f['atom']) in self.pair_aims}
        self.extra_gap = lay.spec.get('_extra', {})
        self.extras, self.signs = [], []
        for sid in sids:
            mol = lay.mol[sid]
            for i, a in enumerate(mol.atoms):
                if not a['charge'] or not mol.labeled(i):
                    continue
                circled, text = specutil.charge_display(lay.spec, lay.sp[sid], a)
                if circled:
                    self.extras.append((sid, mol.map[i], CIRCLE_HALF, CIRCLE_OFF, aims.get((sid, mol.map[i])) or None))
                elif text and mol.adj[i]:
                    width = SIGN_W * self.height
                    if abs(a['charge']) == 1:
                        width = 0.75 * layout.text_width('+' if a['charge'] > 0 else '-', lay.style['font_size_pt'],
                                                         lay.style['bond_length_pt'])
                    self.signs.append((sid, mol.map[i], [mol.map[j] for j in mol.adj[i]], width))
        self.hb = [(a['sid'], a['atom'], b['sid'], b['atom']) for a, b in lay.panels[lay.pidx[pid]]['hbonds']]
        self.hb_pairs = {frozenset(((sa, ma), (sb, mb))) for sa, ma, sb, mb in self.hb if sa != sb}
        # curved arrows as the chords between their ends: a dotted line across one is a crossing
        self.chords = [specutil.arrow_chord(ar) for ar in panel_spec['arrows']]
        # molecules placed by the layout (not by hand) that stand in an earlier panel: (sid, maps of the atoms a reaction
        # step left as they were, those atoms there centred (n, 2), whether the atoms lie almost on one line)
        self.orient = []
        self.use_orient = lay.orient and pid not in lay.orient_off
        for sid in sids if self.use_orient else ():
            ref = lay.earlier(sid)
            if lay.sp[sid]['xy'] or ref is None:
                continue
            maps = [m for m in layout.skeleton_maps(lay.mol[sid], lay.mol[ref]) if m in lay.xy[ref]]
            if len(maps) < 3:
                continue
            Q = np.array([lay.xy[ref][m] for m in maps], dtype=float)
            Q -= Q.mean(axis=0)
            sv = np.linalg.svd(Q, compute_uv=False)
            self.orient.append((sid, maps, Q, sv[1] < 0.2 * sv[0]))
        if self.orient:
            lay.orient_used = True
        self._item_cache = {}
        self._fixed_geometry = {}
        self.blocked = set()        # molecules joined by a curved arrow that every arc meets ink, where they stood last priced alone

    def blocked_now(self):
        """The molecules at the ends of the curved arrows between two molecules that no arc keeps clear of ink, where
        the molecules stand."""
        self.blocked = set()
        self.score(self.sids, {s: self.geometry(s, [self.lay.xy[s]]) for s in self.sids}, np.zeros((1, len(self.sids)), dtype=int))
        return set(self.blocked)

    def geometry(self, sid, places):
        """(atoms (C, n, 2), label boxes (C, l, 4)) of species sid at each of places, as the drawing page draws them
        (Layout.expanded: two-label bonds it lengthens are lengthened)."""
        # Within this panel the style, graph, label choices and number assignments are fixed.
        # Retain only the last unchanged pose of each species between local search steps.
        key = specutil.frozen(places[0]) if len(places) == 1 else None
        if key is not None and sid in self._fixed_geometry and self._fixed_geometry[sid][0] == key:
            return self._fixed_geometry[sid][1]
        inf = self.info[sid]
        places = [self.lay.expanded(sid, xy) for xy in places]
        P = np.array([[xy[m] for m in inf['maps']] for xy in places], dtype=float)
        B = np.array([[self.lay.label_box(sid, inf['maps'][i], xy) for i in inf['labeled']] for xy in places],
                     dtype=float).reshape(len(places), len(inf['labeled']), 4)
        # Residue numbers are full-size captions, not formula subscripts.
        names = [self.lay.residue_boxes(sid, xy) for xy in places] if self.lay.sp[sid]['residue'] else []
        result = P, B, np.asarray(names) if names else None
        if key is not None:
            self._fixed_geometry[sid] = key, result
        return result

    def score(self, present, geo, rows):
        """The pair part of the score for each row of rows (R, len(present)): row r puts species present[k] at its
        candidate rows[r, k] (geo[sid] = (atoms, boxes, names) over its candidates)."""
        out = np.zeros(len(rows))
        for start in range(0, len(rows), CHUNK):
            out[start:start + CHUNK] = self._score(present, geo, rows[start:start + CHUNK])
        return out

    def _sign_boxes(self, pts, refs):
        """[(atom index, (R, 4) box)]: where each text sign of self.signs falls in each row (SIGN_W ...)."""
        h, out = self.height, []
        t = SIGN_H * h
        for sid, m, nbrs, w in self.signs:
            if (sid, m) not in refs:
                continue
            X = pts[:, refs[(sid, m)]]
            ang = np.stack([np.arctan2(*(pts[:, refs[(sid, n)]] - X)[:, ::-1].T) for n in nbrs if (sid, n) in refs], axis=1)
            def clear(c):
                v = np.arctan2(c[:, 1] - X[:, 1], c[:, 0] - X[:, 0])
                d = np.abs((ang - v[:, None] + np.pi) % (2 * np.pi) - np.pi)
                return (d >= np.radians(30)).all(axis=1)
            up = X[:, 1] - 0.5 * h - t / 2
            ur = np.stack([X[:, 0] - SIGN_IN * h + w / 2, up], axis=1)
            ul = np.stack([X[:, 0] + SIGN_IN * h - w / 2, up], axis=1)
            # the middle of the widest gap between the bonds (up right on a tie, as signSpot)
            srt = np.sort(ang % (2 * np.pi), axis=1)
            span = np.diff(np.concatenate([srt, srt[:, :1] + 2 * np.pi], axis=1), axis=1)
            k = np.argmax(span - 1e-6 * np.abs(((srt + span / 2) + np.pi / 4 + np.pi) % (2 * np.pi) - np.pi), axis=1)
            mid = srt[np.arange(len(X)), k] + span[np.arange(len(X)), k] / 2
            gap = X + SIGN_OUT * h * np.stack([np.cos(mid), np.sin(mid)], axis=1)
            c = np.where(clear(ur)[:, None], ur, np.where(clear(ul)[:, None], ul, gap))
            out.append((refs[(sid, m)], np.concatenate([c - [w / 2, t / 2], c + [w / 2, t / 2]], axis=1)))
        return out

    def _score(self, present, geo, rows):
        R = len(rows)
        off, aoff, refs, lab_ref, lab_atom, bonds, sp_atom, side = {}, {}, {}, [], [], [], [], []
        pts, boxes, names = [], [], []
        n_at = n_lab = 0
        for k, sid in enumerate(present):
            inf = self.info[sid]
            P, B, N = geo[sid]
            if N is not None and N.size:
                names.append(N[rows[:, k]])
            pts.append(P[rows[:, k]])
            boxes.append(B[rows[:, k]])
            off[sid], aoff[sid] = n_at, n_lab
            for j, m in enumerate(inf['maps']):
                refs[(sid, m)] = n_at + j
            sp_atom += [k] * len(inf['maps'])
            for j, i in enumerate(inf['labeled']):
                lab_ref.append((sid, inf['maps'][i]))
                lab_atom.append(n_at + i)
            bonds.append(inf['bonds'] + n_at)
            side.append(inf['side'])
            n_at += len(inf['maps'])
            n_lab += len(inf['labeled'])
        pts = np.concatenate(pts, axis=1)
        boxes = np.concatenate(boxes, axis=1) if n_lab else np.zeros((R, 0, 4))
        bonds = np.concatenate(bonds) if bonds else np.zeros((0, 2), dtype=int)
        side = np.concatenate(side) if side else np.zeros(0)
        lab_atom = np.array(lab_atom, dtype=int)
        box_of = {a: j for j, a in enumerate(lab_atom.tolist())}
        lines = [(refs[(sa, ma)], refs[(sb, mb)], sa != sb) for sa, ma, sb, mb in self.hb
                 if (sa, ma) in refs and (sb, mb) in refs]
        total = np.zeros(R)
        short_sum = np.zeros(R)
        sp_atom = np.array(sp_atom, dtype=int)
        signs = self._sign_boxes(pts, refs)
        for ends_from, ends_to in self.chords:
            if not all(r in refs for r in ends_from + ends_to):
                continue
            own = [present.index(sid) for sid in {r[0] for r in ends_from + ends_to}]
            a = pts[:, [refs[r] for r in ends_from]].mean(axis=1)
            b = pts[:, [refs[r] for r in ends_to]].mean(axis=1)
            if len(own) > 1:
                # an arrow between two molecules is blocked by their own ink too (the rest of the molecule its head
                # reaches into, the partner's chain), all but its end atoms' letters and the bonds at its end atoms
                mine = [refs[r] for r in ends_from + ends_to]
                e = np.nonzero(~(np.isin(bonds[:, 0], mine) | np.isin(bonds[:, 1], mine)))[0] if len(bonds) else []
                j = np.nonzero(~np.isin(lab_atom, mine))[0] if n_lab else []
            else:
                e = np.nonzero(~np.isin(sp_atom[bonds[:, 0]], own))[0] if len(bonds) else []
                j = np.nonzero(~np.isin(sp_atom[lab_atom], own))[0] if n_lab else []
            P = pts[:, bonds[e, 0]] if len(e) else None
            Q = pts[:, bonds[e, 1]] if len(e) else None
            W = np.full(len(e), ARROW_BAND) if len(e) else None
            if len(own) > 1 and len(bonds):
                # the other bonds of an atom the head reaches, from where its label stops hiding them (HEAD_BOND_FROM)
                to = [refs[r] for r in ends_to]
                mine = set(refs[r] for r in ends_from + ends_to)
                near = [k for k in range(len(bonds)) if (bonds[k, 0] in to) != (bonds[k, 1] in to)
                        and not (bonds[k, 0] in mine and bonds[k, 1] in mine)]
                if near:
                    o = np.where(np.isin(bonds[near, 0], to), bonds[near, 0], bonds[near, 1])
                    f = np.where(np.isin(bonds[near, 0], to), bonds[near, 1], bonds[near, 0])
                    po, pf = pts[:, o], pts[:, f]
                    P2, Q2 = po + HEAD_BOND_FROM * (pf - po), pf
                    P = P2 if P is None else np.concatenate([P, P2], axis=1)
                    Q = Q2 if Q is None else np.concatenate([Q, Q2], axis=1)
                    W2 = np.full(len(near), HEAD_BAND)
                    W = W2 if W is None else np.concatenate([W, W2])
            B = boxes[:, j] if len(j) else None
            WB = np.full(len(j), ARROW_BAND) if len(j) else None
            # the text sign of the atom the head reaches: the head comes in clear of it as of the atom's bonds
            mine_s = [sb for r, sb in signs if r in [refs[x] for x in ends_to]]
            if mine_s:
                S = np.stack(mine_s, axis=1)
                B = S if B is None else np.concatenate([B, S], axis=1)
                WB = np.full(S.shape[1], HEAD_BAND) if WB is None else np.concatenate([WB, np.full(S.shape[1], HEAD_BAND)])
            if P is not None or B is not None:
                got = _arc_blocked(a, b, P, Q, B, W, WB)
                total += got
                if R == 1 and len(own) > 1 and got[0] > 0:
                    self.blocked |= {r[0] for r in ends_from + ends_to}
        if lines:
            la = np.array([l[0] for l in lines]); lb = np.array([l[1] for l in lines])
            p, q = pts[:, la], pts[:, lb]                                  # (R, H, 2)
            # crossings with bonds that do not share an end
            if len(bonds):
                keep = ~((bonds[None, :, 0] == la[:, None]) | (bonds[None, :, 0] == lb[:, None]) |
                         (bonds[None, :, 1] == la[:, None]) | (bonds[None, :, 1] == lb[:, None]))
                h, e = np.nonzero(keep)
                d = _seg_seg(p[:, h], q[:, h], pts[:, bonds[e, 0]], pts[:, bonds[e, 1]])
                total += (d < lr.HB_CROSS + side[e]).sum(axis=1)
            # a line leaving one of its atoms along a bond of that atom
            if len(bonds):
                cos_min = np.where(side > 0, math.cos(math.radians(2 * HB_ANGLE)), math.cos(math.radians(HB_ANGLE)))
                for end, far in ((la, lb), (lb, la)):
                    for col in (0, 1):
                        h, e = np.nonzero(bonds[None, :, col] == end[:, None])
                        if not len(h):
                            continue
                        o = pts[:, end[h]]
                        u, v = pts[:, far[h]] - o, pts[:, bonds[e, 1 - col]] - o
                        nu, nv = np.hypot(u[..., 0], u[..., 1]), np.hypot(v[..., 0], v[..., 1])
                        with np.errstate(divide='ignore', invalid='ignore'):
                            c = (u * v).sum(-1) / np.maximum(nu * nv, 1e-12)
                        total += (c > cos_min[e]).sum(axis=1)
            # crossings with other dotted lines that do not share an end
            h1, h2 = np.triu_indices(len(lines), 1)
            if len(h1):
                ok = ~((la[h1] == la[h2]) | (la[h1] == lb[h2]) | (lb[h1] == la[h2]) | (lb[h1] == lb[h2]))
                h1, h2 = h1[ok], h2[ok]
                if len(h1):
                    d = _seg_seg(p[:, h1], q[:, h1], p[:, h2], q[:, h2])
                    total += (d < lr.HB_CROSS).sum(axis=1)
            # crossings with the chords of curved arrows whose ends are not the line's ends
            for ends_from, ends_to in self.chords:
                if not all(r in refs for r in ends_from + ends_to):
                    continue
                mine = np.array([refs[r] for r in ends_from + ends_to])
                h = np.nonzero(~(np.isin(la, mine) | np.isin(lb, mine)))[0]
                if len(h):
                    a = pts[:, [refs[r] for r in ends_from]].mean(axis=1)[:, None]
                    b = pts[:, [refs[r] for r in ends_to]].mean(axis=1)[:, None]
                    total += (_seg_seg(a, b, p[:, h], q[:, h]) < ARROW_BAND).sum(axis=1)
            # the drawn part of each line against other atoms' labels
            if n_lab:
                length = np.hypot(q[..., 0] - p[..., 0], q[..., 1] - p[..., 1])
                ba = np.array([box_of.get(a, -1) for a in la]); bb = np.array([box_of.get(b, -1) for b in lb])
                ta = np.where(ba >= 0, _exit(p, q, boxes[:, np.maximum(ba, 0)]), 0.0)
                tb = np.where(bb >= 0, _exit(q, p, boxes[:, np.maximum(bb, 0)]), 0.0)
                with np.errstate(divide='ignore', invalid='ignore'):
                    ta = ta + self.margin / np.maximum(length, 1e-9)
                    tb = tb + self.margin / np.maximum(length, 1e-9)
                drawn = (ta + tb < 1.0) & (length > 1e-9)
                u = p + ta[..., None] * (q - p)
                v = q + tb[..., None] * (p - q)
                h, j = np.nonzero(~((lab_atom[None, :] == la[:, None]) | (lab_atom[None, :] == lb[:, None])))
                d = _seg_box(u[:, h], v[:, h], boxes[:, j])
                total += ((d < LABEL_CLEAR) & drawn[:, h]).sum(axis=1)
                # dotted spans between two molecules short of the IUPAC span
                cross = np.array([l[2] for l in lines])
                if cross.any():
                    ux = np.abs((q[..., 0] - p[..., 0]) / np.maximum(length, 1e-9))
                    uy = np.abs((q[..., 1] - p[..., 1]) / np.maximum(length, 1e-9))
                    want = np.full(length.shape, 2 * self.height)
                    for bx in (ba, bb):
                        has = bx >= 0
                        bxx = boxes[:, np.maximum(bx, 0)]
                        add = (bxx[..., 2] - bxx[..., 0]) / 2 * ux + (bxx[..., 3] - bxx[..., 1]) / 2 * uy + self.margin
                        want = want + np.where(has, add, 0.0)
                    short = np.where(length < .01, 1.0, np.maximum(0.0, want - length))
                    short_sum = (short * cross).sum(axis=1)
            total = 100.0 * total + 100.0 * short_sum
        else:
            total = 100.0 * total
        # white short of half a bond between two molecules
        total += GAP * self._gap(present, pts, boxes)
        # Compare names across molecules while choosing the moves, too.
        for i, a in enumerate(names):
            for b in names[i + 1:]:
                gap = lr._box_gaps(a[:, :, None], b[:, None])
                total += GAP * np.maximum(0.0, layout.TEXT_APART - gap).sum(axis=(1, 2))
        # drawn turned or mirrored against the same molecule in an earlier panel
        if self.use_orient:
            for sid, maps, Q, flat in self.orient:
                if sid not in present:
                    continue
                P = pts[:, [refs[(sid, m)] for m in maps]]
                P = P - P.mean(axis=1)[:, None]
                fits = []
                for f in ((1.0,) if flat else (1.0, -1.0)):
                    a = (P[..., 0] * Q[:, 0] + f * P[..., 1] * Q[:, 1]).sum(axis=1)
                    b = (P[..., 0] * Q[:, 1] - f * P[..., 1] * Q[:, 0]).sum(axis=1)
                    fits.append((np.hypot(a, b), np.abs(np.arctan2(b, a)) / math.pi, f < 0))
                if len(fits) == 1:
                    total += ORIENT_W * fits[0][1]
                else:
                    mirrored = fits[1][0] > fits[0][0] + 1e-9
                    total += ORIENT_W * np.where(mirrored, 1.0, fits[0][1])
        # reacting atoms out of reach of each other
        for sa, ea, sb, eb, lim in self.reach:
            if sa in present and sb in present:
                pa = pts[:, refs[(sa, ea[0])]] if ea[1] is None else (pts[:, refs[(sa, ea[0])]] + pts[:, refs[(sa, ea[1])]]) / 2
                pb = pts[:, refs[(sb, eb[0])]] if eb[1] is None else (pts[:, refs[(sb, eb[0])]] + pts[:, refs[(sb, eb[1])]]) / 2
                total += REACH_W * np.maximum(0.0, np.hypot(pa[:, 0] - pb[:, 0], pa[:, 1] - pb[:, 1]) - lim)
        # Keep the middle of a forming bond clear of every molecule in
        # the panel. A spectator can occupy it even when the arc is clear.
        for ((sa, ma), (sb, mb)), room in self.gaps.items():
            if sa in present and sb in present:
                pa, pb = pts[:, refs[(sa, ma)]], pts[:, refs[(sb, mb)]]
                mid = (pa + pb) / 2
                own = np.hypot(pa[:, 0] - pb[:, 0], pa[:, 1] - pb[:, 1]) / 2
                if room:
                    total += REACH_W * np.maximum(0.0, room - 2 * own)
                rest = [i for atom, i in refs.items() if atom not in ((sa, ma), (sb, mb))]
                if rest:
                    near = np.hypot(pts[:, rest, 0] - mid[:, None, 0], pts[:, rest, 1] - mid[:, None, 1]).min(axis=1)
                    total += REACH_W * np.maximum(0.0, own - near)
        # joined atoms beyond their contact distance
        for sa, ea, sb, eb, w, want in self.links:
            if sa in present and sb in present:
                pa = pts[:, refs[(sa, ea[0])]] if ea[1] is None else (pts[:, refs[(sa, ea[0])]] + pts[:, refs[(sa, ea[1])]]) / 2
                pb = pts[:, refs[(sb, eb[0])]] if eb[1] is None else (pts[:, refs[(sb, eb[0])]] + pts[:, refs[(sb, eb[1])]]) / 2
                got = np.hypot(pa[:, 0] - pb[:, 0], pa[:, 1] - pb[:, 1])
                total += 10.0 * w * np.maximum(0.0, got - want)
        return total

    def _items(self, present):
        """Per molecule of present, the ink the gap reads: (kind, a, b, t, atom) rows, kind 0 a bare atom (point a),
        1 a point at t along bond a-b, 2 the label box a, 3 a point t across bond a-b from cut atom a (its wavy mark,
        layout.cut_waves); atom names the (sid, map) for the exempt hydrogen-bond pairs."""
        key = tuple(present)
        if key not in self._item_cache:
            refs, n_at, lab = {}, 0, 0
            for sid in present:
                for j, m in enumerate(self.info[sid]['maps']):
                    refs[(sid, m)] = n_at + j
                n_at += len(self.info[sid]['maps'])
            out = []
            for sid in present:
                inf, rows = self.info[sid], []
                for i in inf['plain']:
                    rows.append((0, refs[(sid, inf['maps'][i])], 0, 0.0, (sid, inf['maps'][i])))
                for a, b in inf['bonds']:
                    for t in (0.25, 0.5, 0.75):
                        rows.append((1, refs[(sid, inf['maps'][a])], refs[(sid, inf['maps'][b])], t, None))
                for i in inf['labeled']:
                    rows.append((2, lab, 0, 0.0, (sid, inf['maps'][i])))
                    lab += 1
                for i, j in inf['cuts']:
                    for t in (-layout.CUT_WAVE, -layout.CUT_WAVE / 2, layout.CUT_WAVE / 2, layout.CUT_WAVE):
                        rows.append((3, refs[(sid, inf['maps'][i])], refs[(sid, inf['maps'][j])], t, None))
                out.append(rows)
            self._item_cache[key] = out
        return self._item_cache[key]

    def _gap_arrays(self, present):
        """Per molecule of present, (kind, a, b, t) arrays of _items; per pair of molecules, the mask of their
        hydrogen-bonded atom pairs (None when they have none)."""
        key = ('arrays',) + tuple(present)
        if key not in self._item_cache:
            items = self._items(present)
            arrays = [tuple(np.array([r[k] for r in rows]) for k in range(4)) for rows in items]
            atoms = [[r[4] for r in rows] for rows in items]
            exempts = {}
            for x in range(len(items)):
                for y in range(x + 1, len(items)):
                    m = np.array([[u is not None and v is not None and frozenset((u, v)) in self.hb_pairs
                                   for v in atoms[y]] for u in atoms[x]], dtype=bool)
                    exempts[(x, y)] = m if m.any() else None
            self._item_cache[key] = (arrays, exempts, atoms)
        return self._item_cache[key]

    def _indexes(self, present):
        key = ('indexes', *present)
        if key not in self._item_cache:
            refs, labs, n_at, n_lab = {}, {}, 0, 0
            for sid in present:
                inf = self.info[sid]
                for j, m in enumerate(inf['maps']):
                    refs[(sid, m)] = n_at + j
                for j, i in enumerate(inf['labeled']):
                    labs[(sid, inf['maps'][i])] = n_lab + j
                n_at += len(inf['maps'])
                n_lab += len(inf['labeled'])
            self._item_cache[key] = refs, labs
        return self._item_cache[key]

    def _extra_index(self, present):
        """Per extra of present's molecules: (molecule k, atom index, label index or -1, neighbor indices, target
        indices or None, half, off, sid, map), with the indices into the score's pts and boxes."""
        key = ('extras',) + tuple(present)
        if key not in self._item_cache:
            refs, labs = self._indexes(present)
            out = []
            for sid, m, half, off, target in self.extras:
                if sid not in present:
                    continue
                mol = self.lay.mol[sid]
                nb = [refs[(sid, mol.map[j])] for j in mol.adj[mol.idx[m]]]
                tg = [refs[t] for t in target if t in refs and t != (sid, m)] if target else None
                # a hydrogen bond's dotted line takes its side like a bond, and more firmly: the drawing may straighten it
                hbl = [refs[(o, mo)] for sa, ma, o, mo in self.hb if (sa, ma) == (sid, m) and (o, mo) in refs] \
                    + [refs[(sa, ma)] for sa, ma, o, mo in self.hb if (o, mo) == (sid, m) and (sa, ma) in refs]
                nb = [(j, SEAT_LEAST_DEG) for j in nb] + [(j, SEAT_BOND_DEG) for j in hbl]
                pair = [refs[t] for t in self.pair_aims.get((sid, m), ()) if t in refs and t != (sid, m)]
                out.append((present.index(sid), refs[(sid, m)], labs.get((sid, m), -1), nb, tg or None, half, off, sid, m,
                            pair or None) + self._hook_atoms(sid, m, refs))
            self._item_cache[key] = out
        return self._item_cache[key]

    def _extras_short(self, present, pts, boxes, obstacles):
        """For each charge circle, how far its best open seat falls short of SPECIES_GAP from the other molecules' ink
        (bonds), summed: the drawing takes a seat that keeps that white when one is open (adapter.ts placeCharges), so
        only an atom with none costs.  A seat within SEAT_BOND_DEG of one of the atom's bonds or CORRIDOR_DEG of a curved
        arrow's other end is not open.  The ends of a hydrogen bond are exempt as in _gap."""
        R, g = len(pts), layout.SPECIES_GAP
        out = np.zeros(R)
        for k, atom, lab, nb, tg, half, off, sid, m, pair, hj, hk in self._extra_index(present):
            O = obstacles(k, sid, m)
            if O is None:
                continue
            dirs = AXIAL                                                                   # (S, 2)
            p = pts[:, atom]
            ok = np.ones((R, len(dirs)), dtype=bool)
            least = np.ones((R, len(dirs)), dtype=bool)
            for j, least_deg in nb:                                                        # own bonds block their side
                v = pts[:, j] - p
                v = v / np.maximum(np.hypot(v[:, 0], v[:, 1]), 1e-9)[:, None]
                ok &= (v @ dirs.T) < math.cos(math.radians(SEAT_BOND_DEG))
                least &= (v @ dirs.T) < math.cos(math.radians(least_deg))
            if pair:                                                                       # the reacting pair's seat
                taken = np.zeros_like(ok)
                taken[np.arange(R), _seat_pick(p, pts[:, pair].mean(axis=1), ok,
                                               *((pts[:, hj], pts[:, hk]) if hj is not None else ()))] = True
                ok &= ~taken
                least &= ~taken
            for j in (tg or ()):                                                           # an arrow's way
                v = pts[:, j] - p
                v = v / np.maximum(np.hypot(v[:, 0], v[:, 1]), 1e-9)[:, None]
                ok &= (v @ dirs.T) < math.cos(math.radians(CORRIDOR_DEG))
            if lab >= 0:
                b = boxes[:, lab]
                c = (b[:, :2] + b[:, 2:]) / 2
                hw, hh = (b[:, 2] - b[:, 0]) / 2, (b[:, 3] - b[:, 1]) / 2
                with np.errstate(divide='ignore'):
                    edge = np.minimum(np.where(np.abs(dirs[:, 0]) > 1e-9, hw[:, None] / np.abs(dirs[:, 0]), np.inf),
                                      np.where(np.abs(dirs[:, 1]) > 1e-9, hh[:, None] / np.abs(dirs[:, 1]), np.inf))
            else:
                c, edge = p, np.zeros((R, len(dirs)))
            mid = c[:, None] + dirs[None] * (edge + off + half)[..., None]                 # (R, S, 2)
            seat = np.concatenate((mid - half, mid + half), axis=2)
            d = lr._box_gaps(seat[:, :, None], O[:, None]).min(axis=2)                     # (R, S)
            short = np.maximum(0.0, g - d)
            open_ = (ok & (short <= 1e-9)).any(axis=1)
            fallback = np.where(least, short, np.inf).min(axis=1)
            out += np.where(open_ | ~np.isfinite(fallback), 0.0, fallback)
        return out

    def _hook_atoms(self, sid, m, refs):
        """(index of j, indices of j's other bonded atoms) when the arrow from the reacting pair of (sid, m) hooks back
        onto m's own bond m-j, else (None, None)."""
        ends = self.pair_ends.get((sid, m)) or []
        if len(ends) != 2 or (sid, m) not in ends:
            return None, None
        o = next(t for t in ends if t != (sid, m))
        if o not in refs or o[0] != sid:
            return None, None
        mol = self.lay.mol[sid]
        return refs[o], [refs[(sid, mol.map[k])] for k in mol.adj[mol.idx[o[1]]] if mol.map[k] != m and (sid, mol.map[k]) in refs]

    def _pair_index(self, present):
        """Per reacting lone pair of present's molecules: (molecule k, atom index, label index or -1, neighbor indices,
        target indices, sid, map), with the indices into the score's pts and boxes."""
        key = ('pairs',) + tuple(present)
        if key not in self._item_cache:
            refs, labs = self._indexes(present)
            out = []
            for (sid, m), ends in self.pair_ends.items():
                tg = [refs[t] for t in ends if t in refs and t != (sid, m)]
                if sid not in present or not tg:
                    continue
                mol = self.lay.mol[sid]
                nb = [refs[(sid, mol.map[j])] for j in mol.adj[mol.idx[m]]]
                out.append((present.index(sid), refs[(sid, m)], labs.get((sid, m), -1), nb, tg, sid, m)
                           + self._hook_atoms(sid, m, refs))
            self._item_cache[key] = out
        return self._item_cache[key]

    def _pairs_short(self, present, pts, boxes, obstacles):
        """For each reacting lone pair, how far its two dots fall short of SPECIES_GAP from the other molecules' ink
        (bonds), summed.  The drawing seats them (adapter.ts pairSeat) on the axial seat nearest the arrow's far end
        among those SEAT_BOND_DEG or more from the atom's bonds and within 90 degrees of that end (_seat_pick); the dots have no other
        seat, so their shortfall always counts.  The ends of a hydrogen bond are exempt as in _gap."""
        R, g = len(pts), layout.SPECIES_GAP
        out = np.zeros(R)
        for k, atom, lab, nb, tg, sid, m, hj, hk in self._pair_index(present):
            O = obstacles(k, sid, m)
            if O is None:
                continue
            dirs, p = AXIAL, pts[:, atom]
            ok = np.ones((R, len(dirs)), dtype=bool)
            for j in nb:
                v = pts[:, j] - p
                v = v / np.maximum(np.hypot(v[:, 0], v[:, 1]), 1e-9)[:, None]
                ok &= (v @ dirs.T) < math.cos(math.radians(SEAT_BOND_DEG))
            toward = (pts[:, tg].mean(axis=1) - p) @ dirs.T                               # (R, S)
            ok &= toward >= -1e-9
            seated = ok.any(axis=1)
            d = dirs[_seat_pick(p, pts[:, tg].mean(axis=1), ok, *((pts[:, hj], pts[:, hk]) if hj is not None else ()))]  # (R, 2)
            axis_x = np.abs(d[:, 0]) > 0.5
            if lab >= 0:
                # the dots stand on the line from the atom along the seat, past the label (render.ts): across the seat
                # they keep the atom's place (above the N of H2N, not above the middle of the label)
                b = boxes[:, lab]
                c = (b[:, :2] + b[:, 2:]) / 2
                c = np.where(axis_x[:, None], np.stack((c[:, 0], p[:, 1]), axis=1), np.stack((p[:, 0], c[:, 1]), axis=1))
                edge = np.where(axis_x, (b[:, 2] - b[:, 0]) / 2, (b[:, 3] - b[:, 1]) / 2)
            else:
                c, edge = p, np.zeros(R)
            mid = c + d * (edge + PAIR_OFF)[:, None]
            half = np.stack((np.where(axis_x, PAIR_DEPTH, PAIR_SPAN), np.where(axis_x, PAIR_SPAN, PAIR_DEPTH)), axis=1)
            dots = np.concatenate((mid - half, mid + half), axis=1)                       # (R, 4)
            gap = lr._box_gaps(dots[:, None], O).min(axis=1)                              # (R,)
            out += np.where(seated, np.maximum(0.0, g - gap), 0.0)
        return out

    def _gap(self, present, pts, boxes):
        """Sum over pairs of molecules of how far the white between their closest ink falls short of SPECIES_GAP
        (bonds): what check_rules.det_species_gap measures, the two ends of a hydrogen bond between them exempt.  A
        pair of molecules in extra gap asks for that much more."""
        R, g = len(pts), layout.SPECIES_GAP
        shapes = []
        arrays, exempts, atoms = self._gap_arrays(present)
        for rows, (kind, a, b, t) in zip(self._items(present), arrays):
            bx = np.zeros((R, len(rows), 4))
            k = kind == 0
            bx[:, k, 0:2] = bx[:, k, 2:4] = pts[:, a[k]]
            k = kind == 1
            mid = pts[:, a[k]] + t[k][None, :, None] * (pts[:, b[k]] - pts[:, a[k]])
            bx[:, k, 0:2] = bx[:, k, 2:4] = mid
            k = kind == 2
            if k.any():
                bx[:, k] = boxes[:, a[k]]
            k = kind == 3
            if k.any():
                d = pts[:, b[k]] - pts[:, a[k]]
                across = np.stack((-d[..., 1], d[..., 0]), axis=-1) / np.maximum(np.linalg.norm(d, axis=-1, keepdims=True), 1e-9)
                bx[:, k, 0:2] = bx[:, k, 2:4] = pts[:, a[k]] + t[k][None, :, None] * across
            shapes.append(bx)
        # Both marks use the same foreign ink and hydrogen-bond exemptions.
        def obstacles(k, sid, m):
            others = [x for x in range(len(present)) if x != k and shapes[x].shape[1]]
            if not others:
                return None
            free = [v is None or frozenset(((sid, m), v)) not in self.hb_pairs
                    for x in others for v in atoms[x]]
            return np.concatenate([shapes[x] for x in others], axis=1)[:, free] if any(free) else None

        out = self._extras_short(present, pts, boxes, obstacles) + self._pairs_short(present, pts, boxes, obstacles)
        need = g
        for x in range(len(shapes)):
            for y in range(x + 1, len(shapes)):
                A, B = shapes[x], shapes[y]
                if not A.shape[1] or not B.shape[1]:
                    continue
                g = need + self.extra_gap.get(frozenset((present[x], present[y])), 0.0)
                lo, hi = A[..., :2].min(1), A[..., 2:].max(1)
                lo2, hi2 = B[..., :2].min(1), B[..., 2:].max(1)
                near = np.nonzero(((lo - g < hi2) & (lo2 - g < hi)).all(axis=1))[0]
                if not len(near):
                    continue
                d = lr._box_gaps(A[near][:, :, None], B[near][:, None])
                exempt = exempts[(x, y)]
                if exempt is not None:
                    d[:, exempt] = np.inf
                out[near] += np.maximum(0.0, g - d.reshape(len(near), -1).min(axis=1))
        return out


def _hb_links(lay, pid, sid):
    """[(my map, other sid, other map)] of sid's hydrogen bonds to other molecules of the panel."""
    return [(b['atom'], a['sid'], a['atom']) if b['sid'] == sid else (a['atom'], b['sid'], b['atom'])
            for a, b in lay.panels[lay.pidx[pid]]['hbonds'] if sid in (a['sid'], b['sid']) and a['sid'] != b['sid']]


def _flip_groups(lay, sid, *, blocked=False):
    """Terminal groups of molecule sid that hold a hydrogen bond to another molecule and may turn over their single
    bond (a carboxylate's two O atoms change places), or over a double bond when only two alike atoms swap.
    A blocked contact can also use either side of an imine with unspecified geometry.
    [(root map, parent map, maps of the group)].  Rings,
    stereocenters, hand coordinates and molecules the input turns or mirrors stay."""
    sp, mol = lay.sp[sid], lay.mol[sid]
    if sp['rotate'] or sp['flip']:
        return []
    own, _ = lay.hbond_ends(sid)
    out, seen = [], set()
    for m in sorted(own):
        i = mol.idx[m]
        for x in [i] + list(mol.adj[i]):
            for y in mol.adj[x]:
                if (x, y) in seen or frozenset((x, y)) in mol.ring_bonds or mol.order.get(frozenset((x, y))) != 1 and not (
                        mol.order.get(frozenset((x, y))) == 2 and
                        (_twins(mol, x, y) or blocked and _free_imine(mol, x, y))):
                    continue
                side = set(mol.subtree(x, y))
                if y in side or i not in side or len([k for k in side if not mol.is_h[k]]) > 6:
                    continue
                if side & mol.stereogenic or any(mol.map[k] in sp['xy'] for k in side):
                    continue
                seen.add((x, y))
                out.append((mol.map[x], mol.map[y], [mol.map[k] for k in side]))
    return out


def _free_imine(mol, x, y):
    """An explicit terminal =N-H whose double bond has no assigned E/Z."""
    rest = [k for k in mol.adj[x] if k != y]
    return (mol.atoms[x]['symbol'] == 'N' and mol.atoms[y]['symbol'] == 'C'
            and len(rest) == 1 and mol.is_h[rest[0]]
            and not any({a, b} == {x, y} for a, _, b, _, _ in layout.ez_specified(mol)))


def _twins(mol, x, y):
    """Whether atom x, double-bonded to y, carries two more atoms of one element that end there (the H of =NH2+, =CH2):
    turning x over the double bond only swaps them, so no E/Z changes."""
    rest = [k for k in mol.adj[x] if k != y]
    kind = lambda k: (mol.atoms[k]['symbol'], mol.atoms[k].get('isotope'), mol.atoms[k].get('charge'))
    return len(rest) == 2 and all(len(mol.adj[k]) == 1 for k in rest) and kind(rest[0]) == kind(rest[1])


def _group_turned(xy, group):
    """xy with the group (root, parent, maps) reflected over the parent-root bond axis."""
    root, parent, maps = group
    p, q = xy[parent], xy[root]
    length = layout.dist(p, q)
    if length < 1e-6:
        return xy
    u = ((q[0] - p[0]) / length, (q[1] - p[1]) / length)
    new = dict(xy)
    for m in maps:
        d = (xy[m][0] - p[0], xy[m][1] - p[1])
        t = d[0] * u[0] + d[1] * u[1]
        new[m] = (p[0] + 2 * t * u[0] - d[0], p[1] + 2 * t * u[1] - d[1])
    return new


# ---------------------------------------------------------------- moves and the search

def _shift(xy, dg, d):
    u = layout.vec(dg)
    return {m: (x + u[0] * d, y + u[1] * d) for m, (x, y) in xy.items()}


def _moves(lay, pid, sids, seats_now):
    """[({species: places}, kind)] tried in one round."""
    moves = []
    for sid in sids[1:]:
        if lay.sp[sid]['xy']:
            # a molecule placed by hand keeps its shape and place, but shifts whole when it was drawn too close to
            # another (extra gap) or stands short of half a bond of white to the rest of the panel
            clear = lay.clear_of_panel(sid, lay.xy[sid], hbond_ends=True)
            if any(sid in pair for pair in lay.spec.get('_extra', {})) or clear is not lay.xy[sid]:
                moves.extend(({sid: _shift(lay.xy[sid], dg, d)}, 'shift') for dg in range(0, 360, 45) for d in SHIFTS)
                if clear is not lay.xy[sid]:
                    moves.append(({sid: clear}, 'clear'))
            continue
        xy = lay.xy[sid]
        moves.extend(({sid: _shift(xy, dg, d)}, 'shift') for dg in range(0, 360, 45) for d in SHIFTS)
        # the shortest shift that leaves half a bond of white to the rest of the panel, for a molecule deep in another
        clear = lay.clear_of_panel(sid, xy, hbond_ends=True)
        if clear is not xy:
            moves.append(({sid: clear}, 'clear'))
        moves.extend(({sid: place}, 'seat') for place in seats_now(sid))
    pairs = []
    for kind, one, two in lr.hbond_trouble(lay, pid):
        if kind == 'hbond':
            s1, s2 = (next((r[0] for r in line if r[0] != sids[0]), None) for line in (one, two))
            if s1 and s2 and s1 != s2 and {s1, s2} not in pairs:
                pairs.append({s1, s2})
    for pair in pairs:
        s1, s2 = sorted(pair)
        a, b = seats_now(s1), seats_now(s2)
        if a and b:
            moves.extend(({s1: x, s2: y}, 'pair') for x in [lay.xy[s1]] + a for y in [lay.xy[s2]] + b)
    for sid in sids:
        if lay.sp[sid]['xy'] and sid != sids[0]:
            continue
        groups = _flip_groups(lay, sid)
        # one group turned, or two at once (a residue whose two hydrogen bonds both point the wrong way)
        turned = [_group_turned(lay.xy[sid], g) for g in groups]
        turned += [_group_turned(_group_turned(lay.xy[sid], g), h) for k, g in enumerate(groups) for h in groups[k + 1:]
                   if not set(g[2]) & set(h[2])]
        for place in turned:
            moves.append(({sid: place}, 'flip'))
            if sid != sids[0]:
                # the molecule re-seated for its turned groups: its hydrogens now point elsewhere
                was = lay.xy[sid]
                lay.xy[sid] = place
                moves.extend(({sid: seat}, 'flip+seat') for seat in seats_now(sid)[:2])
                lay.xy[sid] = was
        for group in groups:
            place = _group_turned(lay.xy[sid], group)
            partners = sorted({o for _, o, _ in _hb_links(lay, pid, sid) if o != sids[0] and not lay.sp[o]['xy']})
            if partners:
                was = lay.xy[sid]
                lay.xy[sid] = place
                change = {sid: place}
                for o in partners:
                    best = seats_now(o)
                    if best:
                        change[o] = best[0]
                lay.xy[sid] = was
                if len(change) > 1:
                    moves.append((change, 'flip+seats'))
    return moves


def _sig(xy):
    return tuple(sorted((m, round(x, 4), round(y, 4)) for m, (x, y) in xy.items()))


def settle(lay):
    keep = {k: lay.__dict__[k] for k in ('arrow_chords', 'hbond_panels', 'number_sizes') if k in lay.__dict__}
    try:
        for p in lay.panels:
            _settle_panel(lay, p, keep)
    finally:
        for k in ('arrow_chords', 'hbond_panels', 'number_sizes'):
            lay.__dict__.pop(k, None)
        lay.__dict__.update(keep)


def _text_cost(lay, pid):
    """GAP per bond a text of the panel, where place_texts puts it after settle, stands short of TEXT_APART from
    another molecule's residue name or another text, or short of 0.05 from an atom label."""
    p = lay.panels[lay.pidx[pid]]
    if not p['texts']:
        return 0.0
    notes = len(lay.notes)
    texts = [t for t in lay.place_texts(pid) if t['text'] != '+']
    del lay.notes[notes:]
    names, labels = [], []
    for key in p['species']:
        sid = '%s.%s' % (pid, key)
        if sid in lay.xy:
            ex = lay.expanded(sid, lay.xy[sid])
            names += [(sid, b) for b in lay.residue_boxes(sid, ex)]
            labels += [b for b in (lay.label_box(sid, m, ex) for m in ex) if b[2] - b[0] > 0.3]
    cost = 0.0
    for i, t in enumerate(texts):
        own = t.get('near', '').rsplit(':', 1)[0]
        for b in [b for sid, b in names if sid != own] + [o['box'] for j, o in enumerate(texts) if j != i]:
            cost += max(0.0, layout.TEXT_APART - layout._box_gap(t['box'], b))
        cost += sum(max(0.0, 0.05 - layout._box_gap(t['box'], b)) for b in labels)
    return GAP * cost


def _whole(lay, panel, orient=True, *, pair=None):
    """The whole panel score where the molecules stand: the pair part, the letters' collisions (panel_cost) and the
    texts placed after settle (_text_cost); without the orientation term when not orient."""
    if pair is None or not orient:
        geo = {s: panel.geometry(s, [lay.xy[s]]) for s in panel.sids}
        was, panel.use_orient = panel.use_orient, panel.use_orient and orient
        try:
            pair = float(panel.score(panel.sids, geo, np.zeros((1, len(panel.sids)), dtype=int))[0])
        finally:
            panel.use_orient = was
    return pair + lr.panel_cost(lay, panel.pid) + _text_cost(lay, panel.pid)


def _pairs(lay, pid, sids):
    """[(fixed sid, fixed end, moving sid, moving end)] of molecules joined by a curved arrow or a forming bond: of the
    two, the later one in the panel moves, unless it is the first, placed by hand, or turned or mirrored by the input."""
    hb = {(a['sid'], a['atom'], b['sid'], b['atom']) for a, b in lay.panels[lay.pidx[pid]]['hbonds']}
    free = lambda sid: sid != sids[0] and not lay.sp[sid]['xy'] and not lay.sp[sid]['rotate'] and not lay.sp[sid]['flip']
    out = {}
    for sa, ea, sb, eb, w in lay.contacts(pid):
        if (sa, ea[0], sb, eb[0]) in hb or (sb, eb[0], sa, ea[0]) in hb or sa not in sids or sb not in sids:
            continue
        if sids.index(sa) > sids.index(sb):
            sa, ea, sb, eb = sb, eb, sa, ea
        if not free(sb):
            if not free(sa):
                continue
            sa, ea, sb, eb = sb, eb, sa, ea
        out.setdefault(sb, (sa, ea, sb, eb))
    return list(out.values())


def _turn(xy, c, deg, mirror_through=None):
    """xy turned by deg about c; with mirror_through, then mirrored over the line from c through that point."""
    a = math.radians(deg)
    ca, sa = math.cos(a), math.sin(a)
    out = {m: (c[0] + (x - c[0]) * ca - (y - c[1]) * sa, c[1] + (x - c[0]) * sa + (y - c[1]) * ca) for m, (x, y) in xy.items()}
    if mirror_through is not None:
        q = mirror_through(out)
        n = math.hypot(q[0] - c[0], q[1] - c[1]) or 1.0
        u = ((q[0] - c[0]) / n, (q[1] - c[1]) / n)
        out = {m: (c[0] + 2 * ((x - c[0]) * u[0] + (y - c[1]) * u[1]) * u[0] - (x - c[0]),
                   c[1] + 2 * ((x - c[0]) * u[0] + (y - c[1]) * u[1]) * u[1] - (y - c[1])) for m, (x, y) in out.items()}
    return out


def _handed(xy):
    """+1 or -1: the turning sense of the molecule's first three atoms that are not on one line (its mirror image flips it)."""
    pts = list(xy.values())
    for i in range(2, len(pts)):
        a, b, c = pts[0], pts[1], pts[i]
        cr = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
        if abs(cr) > 1e-6:
            return 1 if cr > 0 else -1
    return 1


def _signature(lay, pairs, start):
    """Which candidate this is: for each reacting pair, the direction (60 degree sector) from the fixed end to the
    moving end and whether the moving molecule is mirrored against where it started."""
    out = []
    for fs, fe, ms, me in pairs:
        p, q = lay.end_point(fs, fe, lay.xy[fs]), lay.end_point(ms, me, lay.xy[ms])
        sector = int(round(math.degrees(math.atan2(q[1] - p[1], q[0] - p[0])) / 60.0)) % 6
        out.append((ms, sector, _handed(lay.xy[ms]) * _handed(start[ms])))
    return tuple(out)


def _move_scores(lay, sids, panel, moves):
    """Measure each distinct position once. Row order is the proposal order for stable ties."""
    columns = {sid: i for i, sid in enumerate(sids)}
    places = {s: [lay.xy[s]] for s in sids}
    indexes = {s: {specutil.frozen(lay.xy[s]): 0} for s in sids}
    rows = np.zeros((len(moves), len(sids)), dtype=int)
    for r, (change, _) in enumerate(moves):
        for sid, xy in change.items():
            index = indexes[sid].setdefault(specutil.frozen(xy), len(places[sid]))
            if index == len(places[sid]):
                places[sid].append(xy)
            rows[r, columns[sid]] = index
    return panel.score(sids, {s: panel.geometry(s, places[s]) for s in sids}, rows)


def _descend(lay, pid, sids, panel, seats_now, quick=False, held=None):
    """Settle's local search from where the molecules stand: (score, the moves taken).  quick (other candidates, which
    the drawing judges): each round takes the move with the lowest pair part, without pricing the letters, and the whole
    score is taken once at the end."""
    if quick:
        part = lambda: float(panel.score(sids, {s: panel.geometry(s, [lay.xy[s]]) for s in sids},
                                         np.zeros((1, len(sids)), dtype=int))[0])
        score, moved = part(), []
        for _ in range(QUICK_ROUNDS):
            moves = _moves(lay, pid, sids, seats_now)
            if held is not None:
                # Let the partners settle before any move can undo the turn.
                moves = [move for move in moves if held not in move[0]]
            if not moves:
                break
            got = _move_scores(lay, sids, panel, moves)
            r = int(np.argmin(got))
            if got[r] >= score - 1e-6:
                break
            score = float(got[r])
            lay.xy.update(moves[r][0])
            moved.append(moves[r][1])
        return _whole(lay, panel), moved
    score = _whole(lay, panel)
    moved = []
    for _ in range(ROUNDS):
        moves = _moves(lay, pid, sids, seats_now)
        if not moves:
            break
        part = _move_scores(lay, sids, panel, moves)
        best = None
        for r in np.argsort(part, kind='stable')[:PRICED]:
            # The remaining collision and text penalties are nonnegative. Never prune ties.
            if part[r] > (best[0] if best else score) + 1e-6:
                break
            change, kind = moves[int(r)]
            was = {s: lay.xy[s] for s in change}
            lay.xy.update(change)
            try:
                sc = _whole(lay, panel, pair=float(part[r]))
            finally:
                lay.xy.update(was)
            if sc < score - 1e-6 and (best is None or sc < best[0]):
                best = (sc, change, kind)
        if best is None:
            break
        score, change, kind = best
        lay.xy.update(change)
        moved.append('%s (%s)' % ('+'.join(sorted(change)), kind))
    return score, moved


def _kick(lay, pid, sids, panel, seats_now, score):
    """When the descent stops with a dotted line still crossing or touching (hbond_trouble): each group holding an end
    of such a line turned over its bond, the molecules hydrogen-bonded to the group re-seated one after another (each
    to where the others now stand), or, when no such turn lowers the score, each molecule holding such an end put on
    each of its seats; then the quick search.  The best of these when it lowers the whole score (taken, and returned),
    else None with nothing moved.  Such a change moves several molecules at once: no single move of the descent lowers
    the score through the layouts between (a seat clear of the crossing that stands too near a third molecule until that
    one shifts)."""
    trouble = lr.hbond_trouble(lay, pid)
    if not trouble:
        return None
    ends = set()
    for kind, line, other in trouble:
        ends |= set(line) | (set(other) if kind == 'hbond' else set())
    here = {s: dict(lay.xy[s]) for s in sids}
    best = None
    for sid in sids:
        if lay.sp[sid]['xy'] and sid != sids[0]:
            continue
        for group in _flip_groups(lay, sid, blocked=True):
            if not any((sid, m) in ends for m in group[2]):
                continue
            place = _group_turned(here[sid], group)
            if all(layout.dist(place[m], here[sid][m]) < 1e-6 for m in group[2]):
                continue
            lay.xy[sid] = place
            for o in sorted({o for my, o, _ in _hb_links(lay, pid, sid) if my in group[2]}):
                if o != sids[0] and not lay.sp[o]['xy']:
                    seats = seats_now(o)
                    if seats:
                        lay.xy[o] = seats[0]
            sc, _ = _descend(lay, pid, sids, panel, seats_now, quick=True, held=sid)
            if sc < score - 1e-6 and (best is None or sc < best[0]):
                best = (sc, {s: dict(lay.xy[s]) for s in sids})
            lay.xy.update({s: dict(xy) for s, xy in here.items()})
    for sid in sorted({s for s, _ in ends if s != sids[0]}) if best is None else ():
        for seat in seats_now(sid):
            lay.xy[sid] = seat
            sc, _ = _descend(lay, pid, sids, panel, seats_now, quick=True)
            if sc < score - 1e-6 and (best is None or sc < best[0]):
                best = (sc, {s: dict(lay.xy[s]) for s in sids})
            lay.xy.update({s: dict(xy) for s, xy in here.items()})
    if best is None:
        return None
    lay.xy.update(best[1])
    return best[0]


def _chord_crosses(lay, fs, fe, ms, me):
    """Whether the straight line between the two ends of a reacting pair crosses a bond of either molecule that does
    not hold an end atom."""
    a, b = lay.end_point(fs, fe, lay.xy[fs]), lay.end_point(ms, me, lay.xy[ms])
    ends = {(fs, m) for m in fe if m is not None} | {(ms, m) for m in me if m is not None}
    def side(o, p, q):
        return (p[0] - o[0]) * (q[1] - o[1]) - (p[1] - o[1]) * (q[0] - o[0])
    for sid in (fs, ms):
        mol, xy = lay.mol[sid], lay.xy[sid]
        for i, j in map(tuple, mol.order):
            u, v = mol.map[i], mol.map[j]
            if (sid, u) in ends or (sid, v) in ends:
                continue
            p, q = xy[u], xy[v]
            if side(a, b, p) * side(a, b, q) < 0 and side(p, q, a) * side(p, q, b) < 0:
                return True
    return False


def _orbit(lay, pid, sids, panel, seats_now, score):
    """When the descent stops with a curved arrow between two molecules that no arc keeps clear of ink, or whose
    straight chord crosses a bond of the two (_chord_crosses; its arc goes the long way round): the moving
    molecule of that reacting pair turned about its partner's end by ORBIT, each followed by the quick search.  The
    best when it lowers the whole score (taken, and returned), else None with nothing moved."""
    blocked = panel.blocked_now()
    here = {s: dict(lay.xy[s]) for s in sids}
    best = None
    for fs, fe, ms, me in _pairs(lay, pid, sids):
        if (ms not in blocked or fs not in blocked) and not _chord_crosses(lay, fs, fe, ms, me) \
                and not lay.pair_misread(ms, here[ms]):
            continue
        c = lay.end_point(fs, fe, here[fs])
        for deg in ORBIT:
            lay.xy[ms] = _turn(here[ms], c, deg)
            sc, _ = _descend(lay, pid, sids, panel, seats_now, quick=True)
            if sc < score - 1e-6 and (best is None or sc < best[0]):
                best = (sc, {s: dict(lay.xy[s]) for s in sids})
            lay.xy.update({s: dict(xy) for s, xy in here.items()})
    if best is None:
        return None
    lay.xy.update(best[1])
    return best[0]


def _candidates(lay, pid, sids, panel, seats_now, start, first):
    """The settled layouts of the panel, distinct by _signature, best first after the one settle keeps (first): each
    reacting molecule turned about its partner's end by ORBIT, and mirrored when it has no stereocenter, then settled;
    the REGROUPED best of them also regrouped (_kick) as settle's own layout is."""
    pairs = _pairs(lay, pid, sids)
    keep = {s: dict(lay.xy[s]) for s in sids}
    found = {_signature(lay, pairs, start): (first[0], keep)}
    for fs, fe, ms, me in pairs:
        c = lay.end_point(fs, fe, start[fs])
        mirrors = (False, True) if not lay.mol[ms].stereogenic else (False,)
        for deg in [0] + list(ORBIT):
            for mirror in mirrors:
                if not deg and not mirror:
                    continue
                lay.xy.update({s: dict(xy) for s, xy in start.items()})
                lay.xy[ms] = _turn(start[ms], c, deg, (lambda xy: lay.end_point(ms, me, xy)) if mirror else None)
                sc, _ = _descend(lay, pid, sids, panel, seats_now, quick=True)
                sig = _signature(lay, pairs, start)
                if sig not in found or sc < found[sig][0] - 1e-6:
                    found[sig] = (sc, {s: dict(lay.xy[s]) for s in sids})
    if not pairs:
        # no reacting pair to turn: the hydrogen-bonded molecules started from their other seats instead, told apart by
        # where each ends (half-bond cells of its middle)
        def cells():
            return tuple((s, round(sum(x for x, _ in lay.xy[s].values()) / len(lay.xy[s]) * 2),
                          round(sum(y for _, y in lay.xy[s].values()) / len(lay.xy[s]) * 2)) for s in sids[1:])
        lay.xy.update(keep)
        found = {cells(): (first[0], keep)}
        for ms in sids[1:]:
            lay.xy.update({s: dict(xy) for s, xy in start.items()})
            for place in seats_now(ms)[1:SEATS_TRIED]:
                lay.xy.update({s: dict(xy) for s, xy in start.items()})
                lay.xy[ms] = place
                sc, _ = _descend(lay, pid, sids, panel, seats_now, quick=True)
                sig = cells()
                if sig not in found or sc < found[sig][0] - 1e-6:
                    found[sig] = (sc, {s: dict(lay.xy[s]) for s in sids})
    first_sig = next(iter(found))
    rest = sorted((v for k, v in found.items() if k != first_sig), key=lambda v: v[0])
    # the ones drawn first regrouped as settle's own layout is (_kick) while a dotted line still crosses or touches
    drawn, seen = [], {tuple(_sig(keep[s]) for s in sids)}
    for sc, places in rest[:REGROUPED]:
        lay.xy.update({s: dict(xy) for s, xy in places.items()})
        for _ in range(KICKS):
            got = _kick(lay, pid, sids, panel, seats_now, sc)
            if got is None:
                break
            sc = got
        here = tuple(_sig(lay.xy[s]) for s in sids)
        if here not in seen:
            seen.add(here)
            drawn.append((sc, {s: dict(lay.xy[s]) for s in sids}))
    lay.xy.update(keep)
    return [found[first_sig]] + sorted(drawn, key=lambda v: v[0]) + rest[REGROUPED:]


def _settle_panel(lay, p, ctx):
    pid = p['id']
    sids = [s for s in ('%s.%s' % (pid, k) for k in p['species']) if s in lay.xy]
    if len(sids) < 2:
        if sids:        # the estimate Layout.run compares: one molecule's letters and its texts
            lay.panel_est[pid] = lr.panel_cost(lay, pid) + _text_cost(lay, pid)
        return
    extra = lay.spec.get('_extra', {})
    choice = lay.spec.get('_choice', {})
    base = (lr._seat_key(lay, pid, {}),) + (tuple(sorted((tuple(sorted(k)), v) for k, v in extra.items() if set(k) <= set(sids))),)
    # the orientation term reads the earlier panels' places
    base += ((lay.orient and pid not in lay.orient_off),
             tuple((r, tuple(lay.xy[r].items())) for r in (lay.earlier(s) for s in sids) if r) if lay.orient else ())
    key = (base, choice.get(pid))
    if key in _SETTLED and (pid not in choice or base in _FOUND):
        if pid in choice:
            lay.__dict__.setdefault('settle_found', {})[pid] = _FOUND[base]
        places, note, est, used = _SETTLED[key]
        lay.xy.update({s: dict(xy) for s, xy in places.items()})
        lay.panel_est[pid] = est
        lay.orient_used = lay.orient_used or used
        if note:
            lay.notes.append(note)
        return
    lay.arrow_chords, lay.hbond_panels, lay.number_sizes = {pid: lr._chords(lay, pid)}, {pid}, ctx.get('number_sizes', {})
    # how far hydrogen-bonded atoms stand beyond their contact distance; reacting pairs stand where place() put them
    # for their arrows, which this score does not see
    links = [(a['sid'], (a['atom'], None), b['sid'], (b['atom'], None), layout.HBOND_WEIGHT,
              lay.contact_dist(a['sid'], (a['atom'], None), b['sid'], (b['atom'], None)))
             for a, b in p['hbonds'] if a['sid'] != b['sid']]
    # reacting pairs (arrows and forming bonds between two molecules) within reach of each other
    hb = {(a['sid'], a['atom'], b['sid'], b['atom']) for a, b in p['hbonds']}
    reach = list({(sa, ea, sb, eb): (sa, ea, sb, eb, lay.contact_dist(sa, ea, sb, eb) + REACH)
                  for sa, ea, sb, eb, w in lay.contacts(pid)
                  if (sa, ea[0], sb, eb[0]) not in hb and (sb, eb[0], sa, ea[0]) not in hb}.values())
    panel = Panel(lay, pid, sids, links, reach)
    seat_cache = {}
    def seats_now(sid):
        sp, hb = lay.sp[sid], _hb_links(lay, pid, sid)
        if not hb or sp['xy'] or sp['rotate'] or sp['flip']:
            return []
        # seats are fitted to where the partners stand: a shift of the molecule itself does not change them
        xy = lay.xy[sid]
        x0, y0 = next(iter(xy.values()))
        shape = tuple((m, x - x0, y - y0) for m, (x, y) in xy.items())
        k = (sid, shape, tuple(tuple(lay.xy[o].items()) for o in sorted({o for _, o, _ in hb})))
        if k not in seat_cache:
            seat_cache[k] = [place for _, place, i in lr._seat_options(lay, pid, sid, hb)[:SEATS] if i]
        return seat_cache[k]
    score0 = _whole(lay, panel)
    start = {s: dict(lay.xy[s]) for s in sids}
    score, moved = _descend(lay, pid, sids, panel, seats_now)
    cached = dict(seat_cache)
    for _ in range(KICKS):
        got = _kick(lay, pid, sids, panel, seats_now, score)
        if got is None:
            break
        score, more = _descend(lay, pid, sids, panel, seats_now)
        moved += ['regrouped'] + more
    # an arrow between two molecules still blocked on every arc: the moving molecule tried on the other sides of its
    # partner's end
    if _orbit(lay, pid, sids, panel, seats_now, score) is not None:
        score, more = _descend(lay, pid, sids, panel, seats_now)
        moved += ['orbit'] + more
    # the seats cached while regrouping were fitted with other molecules elsewhere: the other candidates search as
    # they would without it
    seat_cache.clear()
    seat_cache.update(cached)
    if pid in choice:
        if base not in _FOUND:
            _FOUND[base] = _candidates(lay, pid, sids, panel, seats_now, start, (score, None))
            while len(_FOUND) > 50:
                _FOUND.popitem(last=False)
        found = _FOUND[base]
        lay.__dict__.setdefault('settle_found', {})[pid] = found
        rank = min(int(choice[pid]), len(found) - 1)
        if rank:
            score, places = found[rank]
            lay.xy.update({s: dict(xy) for s, xy in places.items()})
            moved.append('candidate %d of %d' % (rank, len(found)))
    note = ('panel %s: settled %s (score %.0f -> %.0f)' % (pid, ', '.join(dict.fromkeys(moved)), score0, score)
            if moved else None)
    if note:
        lay.notes.append(note)
    lay.panel_est[pid] = _whole(lay, panel, orient=False)
    _SETTLED[key] = ({s: dict(lay.xy[s]) for s in sids}, note, lay.panel_est[pid], bool(panel.orient))
    while len(_SETTLED) > 200:
        _SETTLED.popitem(last=False)
