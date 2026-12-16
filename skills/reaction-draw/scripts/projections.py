# SPDX-License-Identifier: Apache-2.0
"""Perspective views retain the supplied cyclic order and substituent directions."""
from itertools import combinations, product
import math
from iupac_features import fail
from rules import RULES
from svg_geometry import crosses, dist_pt_seg, label_width


# Coordinates in bond lengths, y down. The first and fourth atoms are the
# ends of the chair or boat. The near edge of a Haworth ring is drawn bold.
RINGS = {
    'chair': [(0, 0), (.92, .39), (1.905, .216), (2.164, 1.182), (1.244, .792), (.259, .966)],
    'boat': [(-1.35, -.53), (-.5, 0), (.5, 0), (1.35, -.53), (.5, .57), (-.5, .57)],
    'haworth': [(-1.25, 0), (-.5, -.66), (.5, -.66), (1.25, 0), (.5, .66), (-.5, .66)],
}


def conflicts(edges, xy):
    """Unsafe pairs of perspective strokes. A dashed contact may cross a
    single bond. Keep double lines readable and separate nearly coincident rays."""
    def direction(a, b):
        x, y = xy[a]
        u, v = xy[b]
        return math.degrees(math.atan2(v - y, u - x))

    for (a, b, order, style), (c, d, other, kind) in combinations(edges, 2):
        if {a, b} == {c, d}:
            continue
        if {a, b} & {c, d}:
            root = a if a in (c, d) else b
            left, right = (b if a == root else a), (d if c == root else c)
            diff = abs(math.remainder(direction(root, left) - direction(root, right), 360))
            if diff < RULES['ALONG_DEG'] and 'partial' not in (style, kind):
                yield (a, b, c, d), 'leave the same atom at %.1f degrees' % diff
        elif crosses(xy[a], xy[b], xy[c], xy[d]):
            # A perspective crossing between single strokes can be intentional.
            angle = abs(math.remainder(direction(a, b) - direction(c, d), 180))
            if max(order, other) >= 2 or ('partial' not in (style, kind) and angle < RULES['CROSS_DEG']):
                yield (a, b, c, d), 'cross at %.1f degrees' % angle


def _shared_chair(sp, ring, hbonds, style):
    """A five- or six-membered ring shares two bonds with the chair.
    Fit the return path to BOTH anchors before placing the substituents.
    A branch translated from its first anchor alone can tear the other end."""
    atoms = sp['graph']['atoms']
    edges, adj = [], {a['map']: [] for a in atoms}
    for b in sp['graph']['bonds']:
        u, v = (atoms[b[k]]['map'] for k in ('a', 'b'))
        adj[u].append(v)
        adj[v].append(u)
        stroke = sp['bond_style'].get((u, v), sp['bond_style'].get((v, u)))
        edges.append((u, v, b['order'], stroke))
    partial = {frozenset((u, v)) for u, v, _, st in edges if st == 'partial'}
    if len(partial) != 2:
        return None
    # The changing edges may be on either side of the shared arc. Keep
    # the requested chair and its cyclic order in both cases.
    bridges = []
    for i in range(6):
        ids = ring[i:] + ring[:i]
        on_chair = all(frozenset((ids[k], ids[k + 1])) in partial for k in (-1, 2))
        for a, c in product(adj[ids[0]], adj[ids[2]]):
            if a in ring or c in ring or a == c:
                continue
            if not on_chair and {frozenset((ids[0], a)), frozenset((ids[2], c))} != partial:
                continue
            if c in adj[a]:
                bridges.append((ids, (a, c)))
            for b in adj[a]:
                if b not in ring and b in adj[c]:
                    bridges.append((ids, (a, b, c)))
    if len(bridges) != 1:
        return None
    ids, bridge = bridges[0]
    core = set(ids + list(bridge))
    # Only decorate unbranched attachments or a terminal fan. More complex
    # systems keep the author's projection and follow the regular checks.
    branches = []
    for root in (*ids, *bridge):
        outside = [m for m in adj[root] if m not in core]
        if not outside:
            continue
        m = outside[0]
        leaves = [j for j in adj[m] if j != root]
        if len(outside) != 1 or len(leaves) > 2 or any(len(adj[j]) != 1 for j in leaves):
            return None
        branches.append((root, m, leaves))
    if len(core) + sum(1 + len(leaves) for _, _, leaves in branches) != len(atoms):
        return None

    def step(origin, angle, length=1.):
        return (origin[0] + length * math.cos(angle), origin[1] + length * math.sin(angle))

    def direction(a, b):
        return math.atan2(b[1] - a[1], b[0] - a[0])

    def candidate(span, extension, turn=0):
        pos = dict(zip(ids, RINGS['chair']))
        # Translate the opposite half along the sides of the chair.
        for m in ids[3:]:
            pos[m] = tuple(a + (span - 1) * b for a, b in zip(pos[m], RINGS['chair'][-1]))
        start, end = pos[ids[0]], pos[ids[2]]
        # Fit the return path of a regular polygon to the shared chord.
        theta = direction(start, end)
        half_turn = math.pi / (len(bridge) + 3)
        scale = math.dist(start, end) / (2 * math.cos(half_turn))
        for i, m in enumerate(bridge):
            start = pos[m] = step(start, theta + (2*i - len(bridge)) * half_turn, scale)
        for root, m, leaves in branches:
            p = pos[root]
            angles = [direction(p, pos[j]) for j in adj[root] if j in core]
            # The bisector outside the ring, including at a concave corner.
            center = ids if root in ids else [*ids[:3], *bridge]
            mid = tuple(sum(pos[j][k] for j in center) / len(center) for k in (0, 1))
            if len(angles) == 2:
                a = sum(angles) / 2
                if math.cos(a - direction(mid, p)) < 0:
                    a += math.pi
            else:
                a = max((k * math.pi / 6 for k in range(12)),
                        key=lambda v: min(abs(math.remainder(v - t, 2 * math.pi)) for t in angles))
            if root == ids[1]:
                a += math.radians(turn)
            pos[m] = step(p, a, extension if leaves else 1.)
            for j, shift in zip(leaves, (-1, 1)):
                pos[j] = step(pos[m], a + shift * math.pi / 3)
        return pos

    labels = {a['map'] for a in atoms if a['symbol'] != 'C'} | set(sp['label']) | set(sp['show'])

    def rank(pos):
        # Reserve a label width and clearance from non-adjacent strokes.
        crowd = sum(max(0., 1. - math.dist(pos[a], pos[b])) for a, b in combinations(labels, 2))
        crowd += sum(max(0., .5 - dist_pt_seg(*pos[a], *pos[b], *pos[c]))
                     for a in labels for b, c, _, _ in edges if a not in (b, c))
        return sum(1 for _ in conflicts(edges, pos)), round(crowd, 4)
    spans = (RULES['STRETCH_MAX'], RULES['STRETCH_CAP'])
    best = min((candidate(s, l) for s in spans for l in (1., *spans)), key=rank)
    # The exterior bisector of the chair can point into the other ring.
    # Turn only the substituent at the middle of the shared path.
    if rank(best)[0] and any(root == ids[1] for root, _, _ in branches):
        def clearance(pos):
            nearest = min(math.dist(pos[a], pos[b]) for a, b in combinations(pos, 2) if b not in adj[a])
            return (*rank(pos), -round(nearest, 4))
        best = min((candidate(s, l, angle) for s in spans for l in (1., *spans)
                    for angle in range(-165, 181, 15)), key=clearance)
    # Group the contact atoms of each partner. A terminal pair can face
    # either way without changing the attachment or the chair itself.
    contacts = {}
    for a, b in hbonds:
        if b['sid'] == sp['id']:
            a, b = b, a
        if a['sid'] == sp['id'] and b['sid'] != sp['id']:
            contacts.setdefault(b['sid'], set()).add(a['atom'])
    pairs = [pair for group in contacts.values() for pair in combinations(sorted(group), 2)]
    if pairs:
        def span(pos):
            return rank(pos), sum(math.dist(pos[a], pos[b]) for a, b in pairs)
        for _, m, leaves in branches:
            if len(leaves) == 2 and not atoms[sp['map_to_index'][m]].get('chiral'):
                a, b = leaves
                other = {**best, a: best[b], b: best[a]}
                if span(other) < span(best):
                    best = other
    # A displayed CH2 can extend well beyond the width of its carbon.
    # Make room along the free branch without displacing the bridge or
    # changing the angles of the terminal group.
    size, bond = style['font_size_pt'], style['bond_length_pt']
    wide = {a['map']: label_width(a['symbol'], size, bond) / 2 + label_width('H' + str(a['h']), size, bond)
            for a in atoms if a['map'] in core & labels and a['map'] not in sp['label'] and a['h'] >= 2}
    if not wide:
        return best

    def cost(pos, leaves):
        points = reserve_ink(sp, pos, style, allow_turn=False)
        short = 0.
        for i, reach in wide.items():
            x, y = points[i]
            for j in leaves:
                if j in labels and abs(points[j][1] - y) < size / bond:
                    other = atoms[sp['map_to_index'][j]]['symbol']
                    need = reach + label_width(other, size, bond) / 2 + RULES['LETTER_CLEAR_PT'] / bond
                    short += max(0., need - abs(points[j][0] - x))
        return rank(pos), short

    for root, m, leaves in branches:
        if len(leaves) != 2 or not cost(best, leaves)[1]:
            continue
        axis = direction(best[root], best[m])
        for length, radius in product(spans, (1., RULES['STRETCH_MAX'])):
            if length < math.dist(best[root], best[m]) - 1e-6:
                continue
            trial = {**best, m: step(best[root], axis, length)}
            for j in leaves:
                trial[j] = step(trial[m], direction(best[m], best[j]), radius)
            if cost(trial, leaves) < cost(best, leaves):
                best = trial
    return best


def prepare(sp, view, style, hbonds=()):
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
    if kind == 'chair' and sp.get('ts') and not (view.get('up') or view.get('down')):
        xy = _shared_chair(sp, ids, hbonds, style) or xy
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
    # Leave room for labels before fixing the reference shape. Stretching a
    # single bond later would change the requested conformation.
    if sp.get('ts') and kind in RINGS and '1.5' in sp['bond_style'].values():
        xy = reserve_ink(sp, xy, style, allow_turn=False)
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


def reserve_ink(sp, pos, style, *, allow_turn=True):
    """A common scale for a clipped TS view keeps all bond angles and relative depths."""
    from rules import NUMBERED
    atoms = {a['map']: a for a in sp['graph']['atoms']}
    named = {m for m, a in atoms.items() if m in sp['show'] or m in sp['label'] or a['symbol'] != 'C'}
    marked = [pair for pair, st in sp['bond_style'].items() if st == '1.5' and pos.keys() >= set(pair)]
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
    if allow_turn and labels and room(0) < .65:
        from svg_geometry import transform
        angle = max(range(0, 360, 30), key=lambda d: room(math.radians(d)))
        pos = transform(pos, angle)
        ratio = max(ratio, RULES['STRETCH_CAP'])
    ratio = min(ratio, RULES['STRETCH_CAP'])
    if ratio <= 1.0001:
        return pos
    x0, y0 = (sum(p[i] for p in pos.values()) / len(pos) for i in (0, 1))
    return {m: (x0 + ratio*(x-x0), y0 + ratio*(y-y0)) for m, (x, y) in pos.items()}


def _newman(refs, saved):
    """Check the end-on drawing independently of its editable sawhorse."""
    group = next((g for g in saved.get('newman', ()) if len(g) == 6 and all(g)
                  and [line['ref'] for line in g] == refs), None)
    if not group:
        return 'missing Newman bonds or incorrect substituent order'
    x, y = group[0]['from']
    radius = math.dist((x, y), group[3]['from'])
    if radius <= 0 or not any(b['kind'] == 'oval' and
            math.dist((x, y), ((b['x1'] + b['x2']) / 2, (b['y1'] + b['y2']) / 2)) < .01 and
            all(abs(abs(b[k+'2'] - b[k+'1']) / 2 - radius) < .01 for k in ('x', 'y'))
            for b in saved['boxes']):
        return 'missing or displaced Newman circle'
    captions = [c for c in saved['captions'] if c['role'] == 'newman']
    for i, line in enumerate(group):
        # The first front substituent points down. Rear bonds are anti to their partners.
        angle = math.radians(90 + 120 * i + (180 if i >= 3 else 0))
        dx, dy = math.cos(angle), math.sin(angle)
        r = 0. if i < 3 else radius
        length = math.dist((x, y), line['to'])
        if (length <= radius or line.get('head') not in (None, 'none') or line.get('tail') not in (None, 'none')
                or math.dist(line['from'], (x + r * dx, y + r * dy)) > .01
                or math.dist(line['to'], (x + length * dx, y + length * dy)) > .01):
            return '%s: wrong front/rear origin or Newman angle' % refs[i]
        atom = saved['atoms'][refs[i]]
        h = atom.get('h') or 0
        text = atom.get('label') or atom['el'] + ('H' if h else '') + (str(h) if h > 1 else '')
        if not captions:
            return 'missing Newman labels'
        nearest = min(captions, key=lambda c: math.dist(line['to'], (c['x'], c['y'])))
        if nearest['text'] != text or math.dist(line['to'], (nearest['x'], nearest['y'])) > radius * 2:
            return '%s: wrong substituent at the end of the Newman bond' % refs[i]
        captions.remove(nearest)


def check(view, reload):
    """A projection can translate, but cannot silently flatten, flip or lose a substituent."""
    points = view['points']
    for label, saved in [('drawing', reload), ('CDXML', reload.get('cdxml'))]:
        if not saved:
            continue
        atoms = saved['atoms']
        root = next(iter(points))
        if not points.keys() <= atoms.keys():
            yield '%s: missing atoms in %s projection' % (label, view['kind'])
            continue
        if view['kind'] == 'newman':
            issue = _newman(list(points)[2:], saved)
            if issue:
                yield '%s: %s' % (label, issue)
        if view['kind'] in ('chair', 'boat'):
            # The tips are on opposite sides in a chair and on the same side
            # in a boat. Check this even if the reference template is wrong.
            y = [atoms[r]['y'] for r in list(points)[:6]]
            a, b = (y[i] - (y[i - 1] + y[i + 1]) / 2 for i in (0, 3))
            if a >= 0 or (b <= 0 if view['kind'] == 'chair' else b >= 0):
                yield '%s: incorrect tip directions for %s' % (label, view['kind'])
        for ref, p in points.items():
            offset = [atoms[ref][k] - atoms[root][k] for k in ('x', 'y')]
            expected = [v - u for u, v in zip(points[root], p)]
            if math.dist(offset, expected) > .01:
                yield '%s: %s no longer matches the %s projection' % (label, ref, view['kind'])
                break
