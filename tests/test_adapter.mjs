// Test the adapter as shipped, without rebuilding Octet Draw or changing the page's public API.
// Usage: node tests/test_adapter.mjs
import assert from 'node:assert/strict';
import fs from 'node:fs';

const scripts = new URL('../skills/reaction-draw/scripts/', import.meta.url);
const html = fs.readFileSync(new URL('octet/dist/octet-adapter.html', scripts), 'utf8');
const source = html.match(/<script type="module">([\s\S]+)<\/script>/)[1];
const exportsForTest = `
export {L, Field, inkRows, piecesOf2 as piecesOf, nearerBox, beyond, arrowClearance, betterRoute, routeLimit, routeChecks, restorePlacement, terminalLigands, pairDots, pairInRange, frameBottom, gapFraction, unpairedTarget, frameInk, partnerGap, polysMeet, crowdingHeads, tailMargin, drawnShapes, stretchArrowBonds, arrowShapes, arrowPath, frameStyle, DEFAULT_STYLE};
export const setRules = (r) => { R = r; };
`;
globalThis.window = globalThis;
const A = await import('data:text/javascript;base64,' + Buffer.from(source + exportsForTest).toString('base64'));
const CAP = Number(/'STRETCH_CAP':\s*([\d.]+)/.exec(fs.readFileSync(new URL('rules.py', scripts), 'utf8'))[1]);
A.setRules({STRETCH_CAP: CAP});

// Geometry supplied by the independent Python checks in test_pipeline.
if (process.argv[2] === '--route-cases') {
  const {rules, probes} = JSON.parse(fs.readFileSync(0, 'utf8'));
  A.setRules(rules);
  const results = probes.map(({axes, hulls, points, refs, polys, end}) => {
    const check = A.routeChecks(axes, hulls, points, points.map(() => ({})), refs, () => null);
    return check({src: {kind: 'atom', atoms: [0]}, snk: {kind: 'gap', atoms: [1, 2]}},
                 polys, undefined, end, false);
  });
  console.log(JSON.stringify(results));
  process.exit(0);
}
if (process.argv[2] === '--tail-cases') {
  const {rules, probes} = JSON.parse(fs.readFileSync(0, 'utf8'));
  console.log(JSON.stringify(probes.map(({p, own, others}) => A.tailMargin(p, own, others) < rules.TAIL_MARGIN_PT)));
  process.exit(0);
}
if (process.argv[2] === '--head-cases') {
  const {rules, probes} = JSON.parse(fs.readFileSync(0, 'utf8'));
  A.setRules(rules);
  const limit = rules.HEADS_APART_BONDS * A.L + 0.01;
  const results = probes.map(({a, head_a, tip_a, chord_a, b, head_b, chord_b}) => {
    const done = [{req: a, arrow: {to: [tip_a[0] / A.L, -tip_a[1] / A.L]}, polys: [head_a], info: {chord_bonds: chord_a / A.L}}];
    const heads = A.crowdingHeads(b, done);
    const gap = Math.min(heads.any.length ? A.partnerGap(heads.any, limit)([head_b]) : limit,
      heads.short.length && chord_b < rules.SHORT_ARC_BONDS * A.L ? A.partnerGap(heads.short, limit)([head_b]) : limit);
    return gap < limit;
  });
  console.log(JSON.stringify(results));
  process.exit(0);
}

const cases = [];
const test = (name, fn) => cases.push([name, fn]);
const near = (a, b, msg) => assert.ok(Math.abs(a - b) < 1e-9, `${msg}: ${a} != ${b}`);

test('a hidden hydrogen cannot own the visible label at the same position', () => {
  const oxygen = {location: [0, 0], label: 'O'};
  const hydrogen = {location: [0, 0], label: 'H', hidden: true};
  const d = {labelAt: [[0, 0]], labels: [{text: 'O', x: 0, y: 7, size: 10}]};
  const ctx = {f: {size: 10}, measure: () => ({outline: [], width: 7, ascent: 7})};
  for (const atoms of [[oxygen, hydrogen], [hydrogen, oxygen]]) {
    const pieces = A.piecesOf({atoms}, d, ctx);
    assert.equal(pieces[atoms.indexOf(oxygen)][0].text, 'O');
    assert.equal(pieces[atoms.indexOf(hydrogen)].length, 0);
  }
});

test('pixel distances: arbitrary row order against every ink pixel', () => {
  const w = 17, h = 13;
  for (const mask of [() => 0, () => 255, (x, y) => x === 0 && y === h - 1 ? 128 : 127,
                      (x, y) => x === 4 || y === 10 ? 255 : 0, (x, y) => (x * 19 + y * 37) % 143]) {
    const data = new Uint8ClampedArray(w * h * 4), ink = [];
    for (let y = 0; y < h; y++) for (let x = 0; x < w; x++) {
      data[4 * (x + y * w)] = mask(x, y);
      if (mask(x, y) > 127) ink.push([x, y]);
    }
    const compute = A.inkRows(data, w, h);
    let calls = 0;
    const f = Object.assign(Object.create(A.Field.prototype), {
      w, h, x0: -11, y0: 3, rows: [], computeRow(y) { calls++; return compute(y); },
    });
    assert.equal(f.atXY(-11.1, 3), 1000);
    assert.equal(f.atXY(-11, 3 + h), 1000);
    assert.equal(calls, 0);
    for (let step = 0; step < h; step++) {
      const y = (step * 5 + 6) % h;
      for (let x = 0; x < w; x++) {
        const d2 = Math.min(1e12, ...ink.map(([u, v]) => (x - u) ** 2 + (y - v) ** 2));
        assert.equal(f.atXY(x - 10.75, y + 3.9), Math.fround(Math.sqrt(d2)));
      }
      assert.equal(calls, step + 1);
    }
  }
});

test('distance bounds: exact gaps even on ties and touching edges', () => {
  const a = [-2, 1, 5, 8];
  for (const [b, gap] of [[[0, 1, 2, 4], 0], [[5, 6, 8, 9], 0], [[-6, 4, -3, 6], 1], [[8, 12, 9, 13], 5]]) {
    for (const best of [0, 0.5, 1, 4, 5, 10, Infinity]) {
      assert.equal(A.nearerBox(best, a, b), Math.min(best, gap));
      assert.equal(A.nearerBox(best, b, a), Math.min(best, gap));
    }
  }
  assert.ok(!A.beyond([8, 12], a, 4));
  assert.ok(A.beyond([8, 12], a, 3.99));
  assert.ok(!A.beyond([-2, 8], a, 0));
});

test('arrow obstacles: indexed lookup against exhaustive minimum, including the partner exception', () => {
  const field = (x0, w, value) => ({x0, y0: -10, w, h: 20,
    atXY(x, y) { return x < x0 || x >= x0 + w || y < -10 || y >= 10 ? 1000 : value; }});
  const base = field(-500, 1000, 80);
  const parts = [field(-2 * A.L, A.L, 4), field(-A.L, 2 * A.L, 3), field(-7, 17, 2), field(A.L, 2, 0)];
  for (const prior of [[], parts, [...parts].reverse()]) {
    const clearance = A.arrowClearance(prior);
    for (const omit of [undefined, ...prior]) {
      for (const y of [-10.1, -10, 0, 9.9, 10]) for (let x = -3 * A.L; x <= 3 * A.L; x += 0.5) {
        const all = [base, ...prior].filter(f => f !== omit);
        assert.equal(clearance(base, x, y, omit), Math.min(1000, ...all.map(f => f.atXY(x, y))));
      }
    }
  }
  assert.equal(A.arrowClearance([])({atXY: () => 1e6}, 0, 0), 1000);
});

test('route priority and bounds: a clear route wins on either side', () => {
  const clear = {broken: [], cost: 1e6, seat: 100};
  const blocked = {broken: ['touches ink'], cost: 0, seat: 0};
  for (const seats of [false, true]) {
    assert.ok(A.betterRoute(clear, blocked, seats));
    assert.ok(!A.betterRoute(blocked, clear, seats));
    assert.equal(A.routeLimit(0, blocked, seats), Infinity);
    assert.equal(A.routeLimit(1, clear, seats), -Infinity);
    assert.equal(A.routeLimit(0, clear, seats), clear.cost + (seats ? 100 : 0));
    assert.ok(!A.betterRoute(clear, clear, seats));
    assert.equal(A.betterRoute({...clear, cost: clear.cost + 1, seat: 0}, clear, seats), seats);
  }
});

test('export: derived metrics follow the selected style only for a matching job', () => {
  const style = {...A.DEFAULT_STYLE, hash: 0.8};
  const snapshot = {signature: 'A', data: JSON.stringify({mol: {style}})};
  assert.equal(A.restorePlacement(snapshot, 'B'), null);
  globalThis.document = {createElement: () => ({getContext: () => ({})})};
  try {
    const {ctx} = A.restorePlacement(snapshot, 'A');
    near(ctx.f.hash, 0.8 * ctx.pt, 'short hashed wedge pitch');
    ctx.style.hash = 3;
    assert.equal(A.restorePlacement(snapshot, 'A').ctx.style.hash, 0.8);
  } finally {
    delete globalThis.document;
  }
});

test('frames: attached labels after bond growth, including a bare root', () => {
  const pieces = [[], [{box: [1, 2, 4, 5]}], []];
  const labels = [{atom: 0, box: [-12, 3, -2, 6]}, {atom: 2, box: [-40, 2, -30, 8]}];
  const centers = [[0, 4], [2, 3], [-30, 6]];
  assert.deepEqual(A.frameInk([0, 1], pieces, labels, centers), [-12, 2, 4, 6]);
  assert.deepEqual(A.frameInk([0], pieces, labels, centers), [-12, 3, 0, 6]);
  assert.deepEqual(A.frameInk([1], pieces, labels, []), [1, 2, 4, 5]);
});

test('single fishhook: orientation toward the partner without changing the endpoint', () => {
  const src = {kind: 'atom', atoms: [4]}, snk = {kind: 'gap', atoms: [0, 4]};
  const req = {src, snk, electrons: 1};
  assert.equal(A.unpairedTarget(req, false), 0);
  near(A.gapFraction(snk, A.unpairedTarget(req, false)), 0.3, 'partner first');
  near(A.gapFraction({kind: 'gap', atoms: [4, 0]}, 0), 0.7, 'partner last');
  near(A.gapFraction(snk, A.unpairedTarget(req, true)), 0.5, 'paired heads');
  assert.equal(A.unpairedTarget({...req, snk: {...snk, atoms: [4, 0]}}, false), 0);
  assert.equal(A.unpairedTarget(req, true), undefined);
  assert.equal(A.unpairedTarget({...req, electrons: 2}, false), undefined);
  assert.equal(A.unpairedTarget({...req, src: {kind: 'bond', atoms: [4, 5]}}, false), undefined);
  assert.deepEqual(snk.atoms, [0, 4]);
});

test('title clearance follows the final bracket of the same panel', () => {
  const mol = {shapes: [{from: [1, 2], to: [4, -3]}, {from: [1, -7], to: [2, -4]}]};
  const frames = [{shape: 0, atoms: [0, 1]}, {shape: 1, atoms: [2]}];
  assert.equal(A.frameBottom(mol, frames, [0, 1]), 3 * A.L);
  assert.equal(A.frameBottom(mol, frames, [2]), 7 * A.L);
  assert.equal(A.frameBottom(mol, frames, [3]), -Infinity);
});

// ---- polysMeet: edges on one line ----
const square = (x, y, s = 10) => [[x, y], [x + s, y], [x + s, y + s], [x, y + s]];
const turned = (poly, deg) => { const c = Math.cos(deg * Math.PI / 180), s = Math.sin(deg * Math.PI / 180); return poly.map(([x, y]) => [x * c - y * s + 3.7, x * s + y * c - 1.3]); };
test('partnerGap: edge-to-edge clearance, independent of which route was placed first', () => {
  const a = [[0, 0], [10, 0], [10, 1], [0, 1]], b = [[3, 2], [4, 3], [3, 4]];
  assert.equal(A.partnerGap([a], 3)([b]), 1, 'shaft to barb');
  assert.equal(A.partnerGap([b], 3)([a]), 1, 'barb to shaft');
  assert.equal(A.partnerGap([b], 3)([b]), 0, 'overlap');
});
test('polysMeet: edges on one line 1 px apart are clear', () => {
  assert.equal(A.polysMeet(square(0, 0), square(11, 0)), false);
  assert.equal(A.polysMeet(turned(square(0, 0), 30), turned(square(11, 0), 30)), false, 'turned off the axes');
  assert.equal(A.polysMeet([[0, 0], [10, 0], [10, 0.5], [0, 0.5]], [[11, 0], [20, 0], [20, -0.5], [11, -0.5]]), false, 'thin strokes on one line');
  assert.equal(A.polysMeet(square(0, 0), square(0, 11)), false, 'stacked 1 px apart');
  assert.equal(A.polysMeet([[0, 0], [10, 0], [10, 1], [0, 1]], [[3, 2], [13, 2], [13, 3], [3, 3]]), false, 'parallel edges 1 px apart');
});
test('polysMeet: touching, overlapping and crossing meet', () => {
  assert.equal(A.polysMeet(square(0, 0), square(10, 0)), true, 'a shared edge');
  assert.equal(A.polysMeet(square(0, 0), square(10, 10)), true, 'a shared corner');
  assert.equal(A.polysMeet(turned(square(0, 0), 30), turned(square(10, 0), 30)), true, 'a shared edge, turned');
  assert.equal(A.polysMeet(square(0, 0), square(5, 5)), true, 'overlapping');
  assert.equal(A.polysMeet([[0, 4], [20, 4], [20, 5], [0, 5]], [[9, -5], [10, -5], [10, 15], [9, 15]]), true, 'crossing strokes');
});

test('lone pair: both CDXML points within one bond length', () => {
  const p = [0, 0], unit = A.L / 14.4;
  const at = r => A.pairDots(p, [0, r * unit], 10 * unit);
  assert.ok(A.pairInRange(p, at(6.13)));
  assert.equal(A.pairInRange(p, at(14.656)), false, 'outside a stacked NH2 label');
  assert.equal(A.pairInRange(p, at(14.3)), false, 'the center alone is in range');
  assert.equal(A.pairInRange(p, [[0, A.L], [0, -A.L]]), false);
  near(at(6.13)[0][0], -1.9 * unit, 'first CDXML point');
});

// ---- one shape function ----
const f = A.frameStyle(A.DEFAULT_STYLE, A.L);
test('arrow shapes: every step takes them from drawnShapes', () => {
  const calls = fs.readFileSync(new URL('octet/adapter.ts', scripts), 'utf8').match(/\barrowShapes\(/g) ?? [];
  assert.equal(calls.length, 1, 'arrowShapes is called only inside drawnShapes');
});
test('drawnShapes: a fishhook head of FISHHOOK_HEAD size, its barb outside the curve as Octet draws it', () => {
  for (const bend of [0.3, -0.3]) {
    const a = {id: 1, kind: 'fishhook', from: [0, 0], to: [1, 0], bend, colour: '#000000', start: 'none'}, tip = [A.L, 0];
    const polys = A.drawnShapes(a, f, A.L), at = (v) => Math.hypot(v[0] - tip[0], v[1] - tip[1]);
    const heads = polys.filter((q) => q.some((v) => at(v) < 0.1));
    assert.equal(heads.length, 1, 'one polygon reaches the tip');
    // Overlapping paths in the same SVG fill must wind the same way.
    const area = (q) => q.reduce((s, [x, y], i) => {
      const [u, v] = q[(i + 1) % q.length];
      return s + x * v - u * y;
    }, 0);
    assert.ok(polys.every((q) => area(q) * area(heads[0]) > 0), `bend ${bend}: solid head and shaft`);
    near(Math.max(...heads[0].map(at)), Math.hypot(6 * f.line, 2 * f.line), 'head length and barb');
    assert.ok(Math.min(...polys.filter((q) => q !== heads[0]).flat().map(at)) > 5 * f.line, 'the shaft stops at the notch');
    // the barb (the corner farthest from the tip) outside the arc's circle, as Octet's own
    const path = A.arrowPath(a, A.L), [p, m, q] = [path[0], path[path.length >> 1], path[path.length - 1]];
    const d = 2 * (p[0] * (m[1] - q[1]) + m[0] * (q[1] - p[1]) + q[0] * (p[1] - m[1])), sq = (v) => v[0] * v[0] + v[1] * v[1];
    const o = [(sq(p) * (m[1] - q[1]) + sq(m) * (q[1] - p[1]) + sq(q) * (p[1] - m[1])) / d, (sq(p) * (q[0] - m[0]) + sq(m) * (p[0] - q[0]) + sq(q) * (m[0] - p[0])) / d];
    const outside = (h) => { const b = h.reduce((x, v) => (at(v) > at(x) ? v : x)); return Math.hypot(b[0] - o[0], b[1] - o[1]) > Math.hypot(p[0] - o[0], p[1] - o[1]); };
    assert.ok(outside(A.arrowShapes(a, f, A.L).find((h) => h.length === 3)), `bend ${bend}: Octet's barb`);
    assert.ok(outside(heads[0]), `bend ${bend}: the drawn barb`);
  }
});

// ---- stretchArrowBonds ----
// a chain 0-1-2-3-4 along x and a ring 5-6-7; refs P.m:1 ... P.m:8
const molecule = () => ({
  atoms: [[0, 0], [1, 0], [2, 0], [3, 0], [4, 0], [0, 3], [1, 3], [0.5, 3.87]].map((location) => ({location})),
  bonds: [[0, 1], [1, 2], [2, 3], [3, 4], [5, 6], [6, 7], [7, 5]].map((atoms) => ({type: 1, atoms})),
});
const refs = Array.from({length: 8}, (_, i) => `P.m:${i + 1}`);
const CURVED = [{id: 'a', src: {kind: 'bond', atoms: [0, 1]}, snk: {kind: 'atom', atoms: [1]}},
  {id: 'b', src: {kind: 'atom', atoms: [4]}, snk: {kind: 'bond', atoms: [3, 4]}},
  {id: 'r', src: {kind: 'bond', atoms: [5, 6]}, snk: {kind: 'atom', atoms: [5]}}];
const stretch = (options, curved = CURVED) => {
  const mol = molecule(), rows = A.stretchArrowBonds(mol, {curved, refs, options});
  const len = (k) => { const [i, j] = mol.bonds[k].atoms, p = mol.atoms[i].location, q = mol.atoms[j].location; return Math.hypot(q[0] - p[0], q[1] - p[1]); };
  return {mol, rows, len, at: (i) => mol.atoms[i].location};
};
test('stretch: the old request shapes keep their meaning', () => {
  const s = stretch({stretchArrows: {ids: ['a'], ratio: 1.2}});
  near(s.len(0), 1.2, 'the arrow bond'); near(s.at(0)[0], -0.2, 'the smaller side moves'); near(s.at(1)[0], 1, 'the larger side stays');
  assert.deepEqual(s.rows, [{bond: 0, arrow: 'a', ratio: 1.2}]);
  const t = stretch({stretchAt: {refs: ['P.m:3'], ratio: 1.1}, stretchBonds: [{a: 'P.m:4', b: 'P.m:5', move: 'P.m:4', ratio: 1.3}]});
  near(t.len(1), 1.1, 'number'); near(t.len(2), 1.1, 'number'); near(t.len(3), 1.3, 'room');
  assert.deepEqual(t.rows.map((r) => [r.bond, r.arrow]), [[1, 'number'], [2, 'number'], [3, 'room']]);
  const m = stretch({stretchBonds: [{a: 'P.m:4', b: 'P.m:5', move: 'P.m:4', ratio: 1.3}]});
  near(m.at(4)[0], 4, 'the other end stays'); near(m.at(0)[0], -0.3, 'the side of move moves');
  const n = stretch({stretchAt: {refs: ['P.m:2'], ratio: 1.1}});
  near(n.at(1)[0], 1, 'the numbered atom stays'); near(n.at(0)[0], -0.1, 'its neighbours move out'); near(n.at(4)[0], 4.1, 'its neighbours move out');
});
test('stretch: each arrow its own ratio, else the shared one', () => {
  for (const r of [1.05, 1.1, 1.15, 1.2]) {
    const s = stretch({stretchArrows: {ids: ['a', 'b'], ratio: 1.2, ratios: {b: r}}});
    near(s.len(0), 1.2, `a beside b at ${r}`); near(s.len(3), r, `b at ${r}`);
  }
  const inherited = stretch({stretchArrows: {ids: ['constructor'], ratio: 1.2, ratios: {b: 1.1}}},
                            [{...CURVED[0], id: 'constructor'}]);
  near(inherited.len(0), 1.2, 'an arrow ID can also be an Object property name');
  near(stretch({stretchArrows: {ratios: {b: 1.15}}}).len(3), 1.15, 'an id in ratios alone is asked');
  near(stretch({stretchAt: {refs: ['P.m:2'], ratio: 1.1, ratios: {'P.m:5': 1.3}}}).len(3), 1.3, 'a number ratio by ref');
});
test('stretch: the longest length asked of a bond wins, in any order', () => {
  const asks = {stretchArrows: {ids: ['a'], ratio: 1.2}, stretchAt: {refs: ['P.m:2'], ratio: 1.3},
    stretchBonds: [{a: 'P.m:1', b: 'P.m:2', move: 'P.m:2', ratio: 1.4}, {a: 'P.m:4', b: 'P.m:5', move: 'P.m:5', ratio: 1.1}]};
  const s = stretch(asks);
  near(s.len(0), 1.4, 'the later room ratio'); near(s.at(0)[0], 0, 'its own moving side'); near(s.len(1), 1.3, 'number');
  assert.deepEqual(s.rows.map((r) => [r.bond, r.arrow, r.ratio]), [[0, 'room', 1.4], [1, 'number', 1.3], [3, 'room', 1.1]]);
  const back = stretch({stretchBonds: [...asks.stretchBonds].reverse(), stretchAt: asks.stretchAt, stretchArrows: asks.stretchArrows}, [...CURVED].reverse());
  assert.deepEqual(back.mol.atoms, s.mol.atoms, 'the same layout from the requests reversed');
  const tie = stretch({stretchArrows: {ids: ['a'], ratio: 1.2}, stretchBonds: [{a: 'P.m:1', b: 'P.m:2', move: 'P.m:2', ratio: 1.2}]});
  assert.equal(tie.rows[0].arrow, 'a', 'an equal length goes to the arrow'); near(tie.at(1)[0], 1, 'with its smaller side moving');
});
test('stretch: ring bonds, bonds already long enough and the cap', () => {
  const s = stretch({stretchArrows: {ids: ['r'], ratio: 1.3}, stretchBonds: [{a: 'P.m:6', b: 'P.m:7', move: 'P.m:6', ratio: 1.3}]});
  assert.deepEqual(s.rows, [], 'a ring bond keeps its length');
  assert.deepEqual(s.mol.atoms, molecule().atoms);
  assert.deepEqual(stretch({stretchArrows: {ids: ['a'], ratio: 1}}).rows, [], 'no longer than it is');
  near(stretch({stretchArrows: {ids: ['a'], ratio: 2}}).len(0), CAP, 'at most STRETCH_CAP');
});

test('terminal ligands: common radius only at crowded centers with multiple free ends', () => {
  const mol = {atoms: Array.from({length: 7}, () => ({})),
    bonds: [1, 2, 3, 4, 5].map(i => ({atoms: [0, i], type: 1}))};
  assert.deepEqual([...A.terminalLigands(mol).keys()], [1, 2, 3, 4, 5]);
  mol.atoms[1].hidden = true;
  assert.equal(A.terminalLigands(mol).size, 0);
  mol.atoms[1].hidden = false;
  mol.bonds.push({atoms: [2, 3], type: 1}, {atoms: [4, 5], type: 1});
  assert.equal(A.terminalLigands(mol).size, 0);
});

let failed = 0;
for (const [name, fn] of cases) {
  try { fn(); } catch (e) { failed++; console.log(`FAIL ${name}\n  ${e.message.split('\n')[0]}`); }
}
console.log(`adapter: ${cases.length - failed}/${cases.length} cases`);
process.exit(failed ? 1 : 0);
