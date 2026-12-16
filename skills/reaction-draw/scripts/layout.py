#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Automatic 2D layout of a format-2 spec: atom positions of every species, panels in rows, titles, reaction arrows,
texts and boxes.  Used by specutil.resolve(); needs RDKit for stereo and for species with rings.

Units are bond lengths (1.0 = 14.4 pt in ACS style); x grows to the right and y DOWN.  Angles are as seen on the page:
degrees counterclockwise from the right (90 = up).  The rules applied are listed under "Layout" in the repository's docs/backend.md.
"""
import collections
import copy
import itertools
import math
import re

import numpy as np
from rules import row_limit_pt
from molecule_layout import (
    ARROW_GAP, ARROW_MIN, CAP, CONTACT_BASE, CUT_WAVE, DESCENT, EZ_LINE, FISHHOOK_ROOM, FORM_FOLD, FORM_NEAR,
    HAND_COLLAPSE_DEG, HAND_LENGTH_FAR, HAND_REPAIR_ELEMENTS, HAND_SAME_POINT, HAND_STEP, HBOND_WEIGHT,
    HEAD_LANE, HEAD_ROOM, LABEL_CUT, LABEL_GAP, LINE_CLEAR, LINE_DOT, LINE_SHOW, LayoutError, METAL_LINE, Mol,
    NEAR_DIST, ORIENT_DEG, ORIENT_GAIN, ORIENT_SLACK, ORIENT_TRIES, ORIENT_TURN, ORIENT_WHOLE_GAIN, PAIR_PAD,
    PANEL_GAP, POLY_FOLD_CLEAR, POLY_LABEL_CLEAR, POLY_SPREAD, REGULAR_SPARE, RESETTLE_MOVE, ROW_GAP,
    RULES, SHAPE_CHAIN_DEG, SHAPE_OVERLAP_DEG, SHAPE_RING_DEG, SHAPE_STRAIGHT_DEG, SIGN_ROOM,
    SNAP_CLEAR, SPECIES_GAP, SUBSCRIPT_DROP, TEXT_APART, TEXT_FOLD, TEXT_FOLD_SLACK, TEXT_LINE, TEXT_MISREAD,
    TEXT_NEAR_CLOSE, TEXT_NEAR_GAP, TITLE_GAP, TITLE_SEP, _box_gap, _grow, _label_metrics,
    _octet, _rd_mol, _rdkit, _seg_dist, _text_sign, add, adiff, ang,
    crossed, depict, dist, ez_specified, ez_wrong, fold_path, fold_text, gaps,
    iupac_positions, iupac_stereobonds, label_width, lattice_turn, near_candidates, orientation,
    rigid_fit, shape_defects, sign_seat, six_rings, skeleton_maps, slot_dirs, small_rings, straighten,
    text_width, transform, vec, wedge_pairs, zigzag
)


_ORIENT_CHOICE = collections.OrderedDict()     # input -> the ways the search chose (Layout.run)


def _spec_key(spec):
    """The input as the search reads it: its panels and molecules (hand coordinates and all), and the layout settings
    the drawing's retries change are left out on purpose (they keep the chosen ways)."""
    from spec_data import frozen
    return frozen((spec.get('name'), spec.get('drawing'), spec.get('style'), spec.get('number_of'),
                   spec['panels'], spec['species_by_id']))


class Layout(object):
    def __init__(self, spec, orient=True, orient_off=(), whole=(), parent=None):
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
        # Orientation trials share the input graph and completed panel folds only.
        self.mol = parent.mol if parent else {sid: Mol(s) for sid, s in self.sp.items()}
        self._folds = parent._folds if parent else {}
        same = ['%s: atoms %d and %d are bonded but their "xy" are one point; give them places about one bond apart'
                % (sid, mol.map[i], mol.map[j]) for sid, mol in self.mol.items() for i, j in sorted(map(sorted, mol.order))
                if mol.map[i] in self.sp[sid]['xy'] and mol.map[j] in self.sp[sid]['xy']
                and dist(self.sp[sid]['xy'][mol.map[i]], self.sp[sid]['xy'][mol.map[j]]) < HAND_SAME_POINT]
        if same:                        # no bond direction to start from: an input error, before any is measured
            from spec_data import SpecError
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
        import spec_data as specutil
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
        import spec_data as specutil
        mol = self.mol[sid]
        a = mol.atoms[mol.idx[m]]
        text = specutil.label_text(self.sp[sid], a, xy, mol)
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
        from layout_repair import _letter_shortfall
        had, was = sid in self.xy, self.xy.get(sid)
        self.xy[sid] = xy
        try:
            return _letter_shortfall(self, sid, RULES['LETTER_CLEAR_PT'] / self.style['bond_length_pt'])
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
        HEAD_BESIDE_DEG = RULES['HEAD_BESIDE_DEG']
        mol = self.mol[sid]
        import spec_data as specutil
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
        def reflections(both):
            for tail, head in blocked:
                ends = {mol.idx[m] for m in tail} | {mol.idx[head]}
                for c in range(mol.n):
                    for r in mol.adj[c]:
                        side = mol.subtree(c, r)
                        touches = ends.intersection(side)
                        if not touches or (touches == ends) != both or r in side or hand.intersection(side) \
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
                        yield turned

        for turned in reflections(True):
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
        for turned in reflections(False):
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
        # A perspective template has its own frame. Turning it to match a
        # planar neighbour invalidates the points checked on reload.
        if any(self.sp[sid].get('projection') for sid in sids):
            return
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
        if sp.get('independent'):
            return None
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
        if sp['near'] is not None or sp.get('independent'):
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
        want = ez_specified(mol)
        if not want or any(m not in pos for m in mol.idx):
            return pos
        at = {mol.idx[m]: p for m, p in pos.items() if m in mol.idx}
        hand = {mol.idx[m] for m in self.sp[sid]['xy'] if m in mol.idx}
        for _ in range(len(want)):
            wrong = sorted(ez_wrong(mol, at) - mol.ring_bonds, key=sorted)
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
        if not hand and not mol.ring_bonds and ez_wrong(mol, at):
            return self.refit(sid, pos)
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
        want = ez_specified(mol)
        if not want:
            return None
        turned = []
        for _ in range(len(want) + 1):
            wrong = sorted(ez_wrong(mol, pos), key=sorted)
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

    def open_gaps(self, pid, *, internal=False):
        """Forming bonds targeted at the gap, between molecules by default or within one molecule."""
        import spec_data as specutil
        out = []
        for ar in self.panels[self.pidx[pid]]['arrows']:
            if not ar['to'].get('members'):
                continue
            _, ends = specutil.arrow_chord(ar)
            if len(ends) != 2 or (ends[0][0] == ends[1][0]) != internal:
                continue
            g = (*ends[0], *ends[1])
            if g not in out:
                out.append(g)
        return out

    def pair_misread(self, sid, xy, *, internal=False):
        """True when a third atom of the panel would occupy the middle of a forming bond."""
        pid = self.sp[sid]['panel']
        for sa, ma, sb, mb in self.open_gaps(pid, internal=internal):
            if sid not in (sa, sb):
                continue
            positions = {**self.xy, sid: xy}
            if ma not in positions.get(sa, {}) or mb not in positions.get(sb, {}):
                continue
            p, q = positions[sa][ma], positions[sb][mb]
            mid = ((p[0] + q[0]) / 2.0, (p[1] + q[1]) / 2.0)
            own = dist(p, q) / 2.0
            ends = {(sa, ma), (sb, mb)}
            if any(dist(mid, v) < own for s, pos in positions.items() if self.sp[s]['panel'] == pid
                   for k, v in pos.items() if (s, k) not in ends):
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
            final = Layout(self.spec, parent=self, orient_off=off, whole=whole)
            out = final._run()
            self.__dict__.update(final.__dict__)
            self.notes.extend(notes)
            return out
        base = Layout(self.spec, orient=False, parent=self)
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
                lay = Layout(self.spec, parent=self, orient_off=set(ids) - set(trial), whole={q for q, w in trial.items() if w == 'whole'})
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
        self.clear_anchored_gaps()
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

    def clear_anchored_gaps(self):
        """A single specified point fixes position but leaves orientation free."""
        from settle import _turn

        for panel in self.panels:
            pid = panel['id']
            for a, m, b, n in self.open_gaps(pid):
                if not self.pair_misread(a, self.xy[a]):
                    continue
                ends = {a: m, b: n}
                p, q = self.xy[a][m], self.xy[b][n]
                mid = ((p[0] + q[0]) / 2, (p[1] + q[1]) / 2)
                radius = dist(p, q) / 2
                for sid, xy in self.xy.items():
                    sp = self.sp[sid]
                    if sp['panel'] != pid or len(sp['xy']) != 1 or any(
                            sp.get(k) for k in ('rotate', 'flip', 'ts', 'projection', 'geometry')):
                        continue
                    root = next(iter(sp['xy']))
                    if sid in ends and root != ends[sid]:
                        continue
                    pivot = xy[root]
                    if sid in ends:
                        dirs = self.open_dirs(sid, (root, None), xy)
                        if not dirs:
                            continue
                        target = ang(mid[0] - pivot[0], mid[1] - pivot[1])
                        turn = min(range(0, 360, 30), key=lambda t: min(adiff(d - t, target) for d in dirs))
                    else:
                        turn = 180
                    if turn:
                        candidate = _turn(xy, pivot, turn)
                        nearest = min(dist(mid, v) for v in xy.values())
                        if nearest < radius and min(dist(mid, v) for v in candidate.values()) > nearest:
                            self.xy[sid] = candidate

    def face_partners(self):
        """An explicit H at an end of a curved arrow whose other end is on another molecule (an H a base takes) and
        whose bond points more than 90 degrees away from that end: the arrow comes round the H's atom and its head
        lands beside the bond, where a hook of that bond's electrons onto the atom also needs room.  The H is turned
        about its atom into the open gap (100 degrees or more between the atom's other bonds, not inside a ring) that
        faces the other end, as layout_repair._h_turns turns it after a drawing, and kept there only when it stands as
        far from every other atom of its panel as SNAP_CLEAR (or as it stood), its bond crosses no other bond and the
        panel's estimate does not grow."""
        import layout_repair as lr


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
                    if any(crossed(c, new[m], self.xy[o][a], self.xy[o][b], 1e-9) for o, a, b in bonds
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
                if any(crossed(new[a], new[b], place(o, x, new), place(o, y, new), 1e-9) for a, b in mine for o, x, y in rest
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
        changed = False
        for panel in self.panels:
            affected = {a['sid'] for a, b in panel['hbonds'] if a['sid'] == b['sid']}
            if not affected:
                continue
            pid = panel['id']
            key = (pid, regularize, tuple((sid, tuple(xy.items()), tuple(self.sp[sid]['xy']))
                                          for sid, xy in self.xy.items() if self.sp[sid]['panel'] == pid))
            if key not in self._folds:
                start = len(self.notes)
                fitted = self._fit_panel_hbonds(panel, regularize)
                self._folds[key] = (fitted, {s: dict(self.xy[s]) for s in affected}, self.notes[start:])
            else:
                fitted, coords, notes = self._folds[key]
                self.xy.update({s: dict(xy) for s, xy in coords.items()})
                self.notes.extend(notes)
            changed |= fitted
        return changed

    def _fit_panel_hbonds(self, panel, regularize):
        bpt = self.style['bond_length_pt']
        height = CAP * self.style['font_size_pt'] / bpt
        margin = self.style['label_margin_pt'] / bpt
        regular, changed = set(), False
        for a, b in panel['hbonds']:
            if a['sid'] != b['sid']:
                continue
            sid, mol = a['sid'], self.mol[a['sid']]
            hand = set(self.sp[sid]['xy'])
            h, acc = mol.idx[a['atom']], mol.idx[b['atom']]
            path = mol.path(h, acc)
            if not path:
                continue
            others = [q for s2 in self.xy if s2 != sid and self.sp[s2]['panel'] == panel['id'] for q in self.xy[s2].values()]
            others_a = np.array(others, dtype=float).reshape(-1, 2)
            bonded = set(mol.order)
            edges = [(mol.map[i], mol.map[j]) for i, j in map(tuple, mol.order)
                     if not {mol.map[i], mol.map[j]} & {a['atom'], b['atom']}]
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
                crowd += 10 * sum(crossed(*ends, xy[i], xy[j]) for i, j in edges)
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
                path = mol.path(h, acc)
                if not path:
                    continue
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
        from spec_data import plain_text as plain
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
        import spec_data as specutil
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
        import spec_data as specutil
        mol = self.mol[sid]
        return [self.label_box(sid, m, ex, name=True) for m in ex
                if m in mol.idx and specutil.atom_kind(self.sp[sid], mol.atoms[mol.idx[m]]) == 'residue']

    def residue_names_with_descent(self, sid):
        """The atoms of a placed species whose label has a descender (Asp102, Gly193, Pep, Lys)."""
        import spec_data as specutil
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
        from spec_data import plain_text as plain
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

    def wrap_rows(self, order, pboxes, need, title_gap, title_span):
        """Keep the sequence on one readable line when possible.
        Prefer fewer rows, then fewer singletons and a balanced width. Widths follow
        arrange(): panel boxes, reaction arrows as long as the longest one of the row, the arrow from a row's last panel
        to the next row's first at the row's right end, any other arrow coming into a row from outside it at its left."""
        arrows = self.spec['reaction_arrows']
        bpt = self.style['bond_length_pt']
        # The SVG has 6 pt of margin plus 14 adapter pixels on each side.
        limit = (row_limit_pt(self.style) - 2 * (6 + 14 * bpt / 58)) / bpt
        n = len(order)

        def bounds(row, before, after):
            """before, after: the last panel of the row above and the first of the row below (None at the ends)."""
            inside = set(row)
            wrap_in = lambda r: r['from'] == before and r['to'] == row[0]
            wrap_out = lambda r: r['from'] == row[-1] and r['to'] == after
            L = max([max([need[(r['from'], r['to'])]] + [title_gap(a, b) - 2 * ARROW_GAP for a, b in zip(row, row[1:])
                                                          if {a, b} == {r['from'], r['to']} and r.get('length') is None])
                      for r in arrows if (r['to'] in inside and not wrap_in(r)) or wrap_out(r)] or [ARROW_MIN])
            x = 2 * ARROW_GAP + L if before is not None and any(r['to'] == row[0] and r['from'] not in inside
                                                                 and not wrap_in(r) for r in arrows) else 0.0
            first = title_span(row[0])
            left = min(0., x + first[0] - pboxes[row[0]][0]) if first else 0.
            for prev, pid in zip(row, row[1:]):
                joined = any({r['from'], r['to']} == {prev, pid} for r in arrows)
                x += (pboxes[prev][2] - pboxes[prev][0]) + ((2 * ARROW_GAP + L) if joined else max(PANEL_GAP, title_gap(prev, pid)))
            x += pboxes[row[-1]][2] - pboxes[row[-1]][0]
            last = title_span(row[-1])
            right = last[1] - pboxes[row[-1]][2] if last else 0.
            tail = ARROW_GAP + L if after is not None and any(wrap_out(r) for r in arrows) else 0.
            return left, x + max(right, tail)
        left, right = bounds(order, None, None)
        if n < 2 or right - left <= limit:
            return [list(order)], {}
        # Even a single-panel row needs room for its outgoing arrow. A panel
        # that cannot fit by itself is indivisible, so keep it at readable size.
        best = [(0, 0, 0., (), [])]
        for stop in range(1, n + 1):
            choices = []
            for start in range(stop):
                row = list(order[start:stop])
                single = len(row) == 1
                left, right = bounds(row, order[start - 1] if start else None, order[stop] if stop < n else None)
                w = right - left
                if not single and w > limit:
                    continue
                count, singles, peak, lengths, rows = best[start]
                choices.append((count + 1, singles + single, max(peak, round(w, 6)),
                                lengths + (-len(row),), rows + [(row, left, right)]))
            best.append(min(choices))
        # A title protruding left on one row and an arrow at the right of
        # another can jointly exceed the budget. Leave fitting rows in place.
        chosen = best[-1][-1]
        spare = max(0., limit - max(right for _, _, right in chosen))
        shifts = {row[0]: -left for row, left, _ in chosen if left < -spare}
        return [row for row, _, _ in chosen], shifts

    def polymer_frame(self, b):
        """The SRU brackets of the polymer frame b, (x1, y1, x2, y2) in the panel frame: the bars clear the repeat
        unit's ink, and the outer dummy atom of each continuation bond (with a carbonyl O beside an end turned level)
        moves in self.xy so that the bond crosses its bar.  Fitted before the panel's box is measured, so that the title
        and the other panels keep clear of the brackets and the subscript."""
        import spec_data as _su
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

    def arrange(self, *, panel_cache=None):
        # The caller shares a cache only between ranks of this one Layout.
        # Species, style, numbers, text and arrow definitions are immutable
        # here. Recompute panel offsets, row widths and inter-panel arrows.
        from spec_data import frozen
        spec = self.spec
        bpt = self.style['bond_length_pt']
        size = self.style['font_size_pt']
        pboxes, ptexts = {}, {}
        for p in self.panels:
            pid = p['id']
            sids = ['%s.%s' % (pid, k) for k in p['species']]
            if panel_cache is not None:
                key = pid, frozen([self.xy[sid] for sid in sids])
                if key in panel_cache:
                    xy, self.free_pairs[pid], self.poly_frames[pid], ptexts[pid], pboxes[pid], notes = copy.deepcopy(panel_cache[key])
                    self.xy.update(xy)
                    self.notes.extend(notes)
                    continue
                note_start = len(self.notes)
            self.free_pairs[p['id']] = self.free_plus(p)     # found anew where the species stand; the input stays as given
            self.plus_room(p)
            self.name_room(p)
            self.poly_frames[p['id']] = {bi: self.polymer_frame(b) for bi, b in enumerate(p['boxes']) if b.get('polymer')}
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
            from spec_data import plain_text as _plain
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
            pboxes[pid] = box
            if panel_cache is not None:
                panel_cache[key] = copy.deepcopy(({sid: self.xy[sid] for sid in sids}, self.free_pairs[pid],
                                                  self.poly_frames[pid], ptexts[pid], box, self.notes[note_start:]))
        # reaction arrows: length per row = longest label + margins (at least ARROW_MIN)
        arrows = spec['reaction_arrows']
        need = {}
        for r in arrows:
            w = max([text_width(t, size, bpt) for t in (r.get('above'), r.get('below')) if t] or [0.0])
            need[(r['from'], r['to'])] = max(ARROW_MIN, w + 0.8) if r.get('length') is None else float(r['length'])
        # titles (centered under each panel's structures, below) of two neighbors in a row keep TITLE_SEP between
        # them: the gap between the two panels' boxes this needs
        from spec_data import plain_text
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
        explicit = (spec.get('raw') or {}).get('rows')
        rows, shifts = spec['rows'], {}
        if not explicit:
            rows, shifts = self.wrap_rows(rows[0], pboxes, need, title_gap, title_span)
        row_of = {pid: ri for ri, row in enumerate(rows) for pid in row}
        col_of = {pid: ci for row in rows for ci, pid in enumerate(row)}
        # drawing.last_panel_below: a last row of one panel stands under the last panel of the row above it, and the
        # arrow between them runs down (by default it stays at the end of the upper row, as the ACS Style Guide asks)
        below = None
        if spec.get('drawing', {}).get('last_panel_below') and len(rows) > 1 and len(rows[-1]) == 1:
            lp, lq = rows[-1][0], rows[-2][-1]
            if any(r['from'] == lq and r['to'] == lp and 'from_pt' not in r for r in arrows):
                col_of[lp], below = col_of[lq], (lp, lq)
        # the arrow from a row's last panel to the next row's first stands at the right end of its row, level with the
        # row's other arrows and as long; the next row starts without one, flush with the rows above
        wrap_arrows = {(r['from'], r['to']) for r in arrows
                       if 'from_pt' not in r and row_of[r['to']] == row_of[r['from']] + 1 and col_of[r['to']] == 0
                       and col_of[r['from']] == len(rows[row_of[r['from']]]) - 1
                       and (not explicit or len(rows[row_of[r['from']]]) > 1)
                       and below != (r['to'], r['from'])}
        column_arrows = {(r['from'], r['to']) for r in arrows
                         if abs(row_of[r['from']] - row_of[r['to']]) == 1
                         and col_of[r['from']] == col_of[r['to']]
                         and (r['from'], r['to']) not in wrap_arrows}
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
        titles, last_line = {}, {}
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
                x_cursor += shifts.get(pid, 0.)
                offsets[pid] = (x_cursor - box[0], dy + drop[pid])
                if below and pid == below[0]:          # centered under the panel it comes from
                    lq = below[1]
                    cx = offsets[lq][0] + (pboxes[lq][0] + pboxes[lq][2]) / 2.0
                    offsets[pid] = (cx - (box[0] + box[2]) / 2.0, dy + drop[pid])
            # Titles share a baseline. Stack their notes in input order and reserve
            # the same space when placing the next row and its vertical arrow.
            ty = bottom + dy + TITLE_GAP
            for pid in row:
                cx = title_cx(pid)
                titles[pid] = (cx + offsets[pid][0], ty)
                last_line[pid], prev_size = ty, title_pt
                for t in ptexts[pid]:
                    if t.get('under_title'):
                        w = t['box'][2] - t['box'][0]
                        h = t['box'][3] - t['box'][1]
                        first = last_line[pid] + TEXT_LINE * max(prev_size, t['size']) / bpt
                        prev_size = t['size']
                        last_line[pid] = first + TEXT_LINE * prev_size * t['text'].count('\n') / bpt
                        cy = (first + last_line[pid]) / 2 - offsets[pid][1]
                        t.update(x=cx, y=cy, align='center', box=(cx - w / 2.0, cy - h / 2.0, cx + w / 2.0, cy + h / 2.0))
            column_lengths = [need[(a, b)] for a, b in column_arrows if min(row_of[a], row_of[b]) == ri]
            row_gap = max([ROW_GAP] + [L + 0.6 for L in column_lengths])
            y_cursor = max(last_line[q] for q in row) + 0.5 + row_gap
        # move everything into the figure frame
        xy_out = {}
        for sid, xy in self.xy.items():
            ox, oy = offsets[self.sp[sid]['panel']]
            xy_out[sid] = {m: (x + ox, y + oy) for m, (x, y) in xy.items()}
        # reaction arrows: the straight arrows of a row (with one leaving it for the next row, and any other coming into
        # it from outside) share one height, the mean of the middle heights of the row's panels (the species of a panel
        # taken as one)
        def mid(pid):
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
                y1, y2 = last_line[upper] + 0.6, lower_box[1] - 0.5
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
                'auto_rows': not explicit and len(self.panels) > 1,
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
                    # A chair or boat shows the configuration of its ring atoms by the drawn positions.
                    seated = {int(a.rsplit(':', 1)[1]) for a, _, _ in (sp.get('projection') or {}).get('slots', {}).values()}
                    styles = {e: v for e, v in styles.items() if not (v[0] in ('wedge', 'hash') and v[1][0] in seated)}
                except LayoutError:
                    self.notes.append('%s: chirality given but RDKit is missing: no wedges drawn' % sid)
            # a wedge or hash given at a center replaces one of the same type chosen here at that center (a wedge given
            # where the pair chosen here has its hash would otherwise stand beside the pair's own wedge)
            given, asked = {}, {frozenset(k) for k in sp['bond_style']}
            for (a, b), st in sp['bond_style'].items():
                if st in ('wedge', 'hash'):
                    given.setdefault(a, set()).add(st)
            styles = {e: v for e, v in styles.items() if e in asked or v[0] not in given.get(v[1][0], ())}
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
