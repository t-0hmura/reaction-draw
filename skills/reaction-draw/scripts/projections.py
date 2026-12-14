# SPDX-License-Identifier: Apache-2.0
"""Explicit perspective views. Atom order comes from the author, never from the layout."""
import math
from iupac_features import fail


# Coordinates in bond lengths, y down. The first and fourth atoms are the
# ends of the chair or boat. The near edge of a Haworth ring is drawn bold.
RINGS = {
    'chair': [(0, 0), (.92, .39), (1.905, .216), (2.164, 1.182), (1.244, .792), (.259, .966)],
    'boat': [(-1.35, -.53), (-.5, 0), (.5, 0), (1.35, -.53), (.5, .57), (-.5, .57)],
    'haworth': [(-1.25, 0), (-.5, -.66), (.5, -.66), (1.25, 0), (.5, .66), (-.5, .66)],
}


def prepare(sp, view):
    sid = sp['id']
    if not isinstance(view, dict) or set(view) - {'kind', 'atoms', 'up', 'down'}:
        fail('%s.conformation: use kind, atoms and optional up/down substituents' % sid)
    kind, ids = view.get('kind'), view.get('atoms')
    if not isinstance(kind, str) or kind not in (*RINGS, 'sawhorse', 'newman'):
        fail('%s.conformation: use chair, boat, haworth, sawhorse or newman' % sid)
    if sp['xy'] or sp['flip'] or sp['rotate'] or sp.get('geometry'):
        fail('%s.conformation: omit xy, flip, rotate and geometry' % sid)
    atoms = sp['graph']['atoms']
    edges = {frozenset((atoms[b['a']]['map'], atoms[b['b']]['map'])) for b in sp['graph']['bonds']}
    def valid(ms):
        return isinstance(ms, list) and all(type(m) is int and m in sp['map_to_index'] for m in ms)
    if not valid(ids) or len(ids) != (6 if kind in RINGS else 8) or len(set(ids)) != len(ids):
        fail('%s.conformation: give distinct mapped atoms in projection order' % sid)
    if kind not in RINGS:
        if 'up' in view or 'down' in view:
            fail('%s.%s: give the six substituents in projection order' % (sid, kind))
        required = [(ids[0], ids[1])] + [(ids[i // 3], m) for i, m in enumerate(ids[2:])]
        points = [(0, 0), (.866, -.5)]
        for (x, y), angles in zip(points[:], [(90, 190, 245), (270, 10, 65)]):
            for a in angles:
                points.append((x + math.cos(math.radians(a)), y + math.sin(math.radians(a))))
    else:
        required = list(zip(ids, ids[1:] + ids[:1]))
        points = RINGS[kind]
    if not all(frozenset(pair) in edges for pair in required):
        fail('%s.conformation: atoms must follow the bonds of the requested projection' % sid)
    xy = dict(zip(ids, points))
    for name, sign in [('up', -1), ('down', 1)]:
        substituents = view.get(name, [])
        if not valid(substituents):
            fail('%s.conformation.%s: list substituent atom maps' % (sid, name))
        for m in substituents:
            anchors = [a for a in ids if frozenset((a, m)) in edges]
            if len(anchors) != 1 or m in xy:
                fail('%s.conformation: map %s needs one ring attachment and one direction' % (sid, m))
            x, y = xy[anchors[0]]
            if (x, y + sign) in xy.values():
                fail('%s.conformation: two substituents occupy the same position' % sid)
            xy[m] = (x, y + sign)
    if kind == 'haworth' and not any(set(pair) == set(ids[4:]) for pair in sp['bond_style']):
        sp['bond_style'][tuple(ids[4:])] = 'bold'
    if kind == 'newman':
        for m in ids[2:]:
            a = atoms[sp['map_to_index'][m]]
            if sum(m in e for e in edges) != 1 or a['charge'] or a.get('radical') or a.get('isotope'):
                fail('%s.newman: use explicit H, neutral terminal groups or abbreviations for substituents' % sid)
            if a['symbol'] == 'H' and not a.get('keep_h'):
                fail('%s.newman: include hydrogen %s in keep_h' % (sid, m))
    sp['xy'] = xy
    sp['projection'] = {'kind': kind, 'points': {'%s:%s' % (sid, m): p for m, p in xy.items()}}


def place(sp, pos):
    """Restore the requested view by translation, moving attached branches with their anchors."""
    fixed = sp['xy']
    dx, dy = (sum(pos[m][i] - p[i] for m, p in fixed.items()) / len(fixed) for i in (0, 1))
    target = {m: (x + dx, y + dy) for m, (x, y) in fixed.items()}
    graph = sp['graph']
    adj = {m: [] for m in pos}
    for b in graph['bonds']:
        a, c = (graph['atoms'][b[k]]['map'] for k in ('a', 'b'))
        adj[a].append(c)
        adj[c].append(a)
    todo = list(target)
    for m in todo:
        for j in adj[m]:
            if j not in target:
                target[j] = tuple(target[m][k] + pos[j][k] - pos[m][k] for k in (0, 1))
                todo.append(j)
    return {**pos, **target}


def reserve_ink(sp, pos, style):
    """A common scale for a clipped TS view keeps all bond angles and relative depths."""
    from rules import RULES
    from octet_draw import NUMBERED
    atoms = {a['map']: a for a in sp['graph']['atoms']}
    named = {m for m, a in atoms.items() if m in sp['show'] or m in sp['label'] or a['symbol'] != 'C'}
    marked = [pair for pair, st in sp['bond_style'].items() if st == '1.5']
    ratio = 1.
    # Reserve space for the two symbol halves, margins, and a 0.4-bond
    # solid stroke. A clipped inner stroke also needs a clear ring corner.
    for a, b in marked:
        labelled = int(a in named) + int(b in named)
        if not labelled:
            continue
        length = math.dist(pos[a], pos[b])
        if not length:
            continue
        minimum = .4 + labelled * (.39 * style['font_size_pt'] + style['label_margin_pt']) / style['bond_length_pt']
        if labelled == 2:
            # Folded H labels may switch sides while the complex settles.
            minimum = max(minimum, RULES['STRETCH_CAP'])
        if labelled == 1:
            end = a if b in named else b
            p = pos[end]
            q = pos[b if end == a else a]
            for pair in marked:
                if end not in pair or pair == (a, b):
                    continue
                r = pos[next(m for m in pair if m != end)]
                if math.dist(p, r) and math.dist(q, r) < max(length, math.dist(p, r)):
                    minimum = max(minimum, RULES['STRETCH_MAX'])
        ratio = max(ratio, minimum / length)
    # An in-line atom number needs a free sector on its right. A rigid
    # rotation preserves the supplied conformation even in a fused ring.
    labels = [m for m, text in sp['label'].items() if NUMBERED.fullmatch(text)]
    def room(angle):
        c, s = math.cos(angle), math.sin(angle)
        return min((math.hypot(x + .5*c - u, y + .5*s - v)
                    for m in labels for x, y in [pos[m]] for j, (u, v) in pos.items() if m != j), default=2.)
    if labels and room(0) < .65:
        from svg_geometry import transform
        angle = max(range(0, 360, 30), key=lambda d: room(math.radians(d)))
        pos = transform(pos, angle)
        ratio = max(ratio, RULES['STRETCH_CAP'])
    ratio = min(ratio, RULES['STRETCH_CAP'])
    if ratio <= 1.0001:
        return pos
    x0, y0 = (sum(p[i] for p in pos.values()) / len(pos) for i in (0, 1))
    return {m: (x0 + ratio*(x-x0), y0 + ratio*(y-y0)) for m, (x, y) in pos.items()}


def check(view, reload):
    """A projection can translate, but cannot silently flatten, flip or lose a substituent."""
    points = view['points']
    for label, saved in [('drawing', reload), ('CDXML', reload.get('cdxml'))]:
        if not saved:
            continue
        if view['kind'] == 'newman':
            count = sum(c['role'] == 'newman' for c in saved['captions'])
            if count < 6 or not any(b['kind'] == 'oval' for b in saved['boxes']):
                yield '%s: incomplete Newman view' % label
        atoms = saved['atoms']
        root = next(iter(points))
        if not points.keys() <= atoms.keys():
            yield '%s: missing atoms in %s projection' % (label, view['kind'])
            continue
        for ref, p in points.items():
            offset = [atoms[ref][k] - atoms[root][k] for k in ('x', 'y')]
            expected = [v - u for u, v in zip(points[root], p)]
            if math.dist(offset, expected) > .01:
                yield '%s: %s no longer matches the %s projection' % (label, ref, view['kind'])
                break
