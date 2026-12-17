// Browser side of the Octet backend: a resolved figure, laid out with Octet Draw's own glyph geometry.
//
// Everything drawn comes from an unmodified checkout of Octet Draw, imported through the build alias "octet-src"
// (build.mjs): the structure renderer, arrow shapes, caption placement, the .oct writer and reader and the SVG export.
// This file decides only what needs Octet's real glyph geometry, in this order:
//   1. all bonds keep their resolved standard length, including bonds between labels;
//   2. each circled single charge gets a free side of its own atom (Octet's default circle size is kept); a box grows
//      to hold the letters and marks of the atoms inside it;
//   3. each curved arrow's start, end and bend are searched on a distance field of the drawn ink and text, with a gap
//      at both ends (Octet has no "larger gap" setting: the end points are placed off the label or bond); the ends
//      are chosen first and must read as the atom or bond asked, then the bend that keeps off the numbers' places;
//   4. each atom number goes beside its own atom, after the curved arrows (never on an H drawn as a letter);
//   5. panel titles without a position go under their panel, level along a row.
// The document is then saved with writeOct, read back with readOct, drawn as Octet's editor draws it, exported with
// standaloneSvg (plus a 6 pt margin) and measured.
//
// Page API (results are JSON-able):
//   window.drawFigure(job) -> result (the job is made by octet_draw.py; see build_job there)
//   window.reexport(octText, names) -> {svg, lost, foreign}: the SVG of a saved .oct read in a fresh page
import {parse} from 'octet-src/file.ts';
import {writeOct, readOct} from 'octet-src/oct.ts';
import {toCdxml} from 'octet-src/cdxml.ts';
import {render as nativeRender, arrowShapes, arrowPath, headsOf, placeCaptions, labelTurn, hydrogens, orderOf, fitArrows, shapeInk} from 'octet-src/render.ts';
import {lines as richLines} from 'octet-src/richtext.ts';
import {frameStyle, DEFAULT_STYLE, fontStack} from 'octet-src/docstyle.ts';
import {standaloneSvg, glyphInk, inkOfText, withMargin} from 'octet-src/export.ts';
import {measurer} from 'octet-src/chem.ts';
import {formulaCaption, formulaRuns, ELEMENTS} from 'octet-src/labels.ts';
import {widthOf} from 'octet-src/arial.ts';

type Pt = [number, number];
type Box = [number, number, number, number];
type End = {kind: 'atom' | 'bond' | 'gap'; atoms: number[]; receiver?: number};
type CurvedReq = {id: string; src: End; snk: End; electrons?: number; bend?: number};
type NumberReq = {atom: number; caption: number};
type TitleReq = {caption: number; atoms: number[]; autoX: boolean; autoY: boolean; generated?: boolean};

const L = 58;                    // px per bond length in Octet's drawing frame
// The rules the checks judge (rules.py, handed over as job.rules): the limits below are read from it, each with the
// margin this page keeps on its own side where one is written
let R: any = null;
const PAIR_GAP = 0.13 * L;       // tail just outside the two dots, with the usual ink clearance
const HBOND = 10;
const NS = 'http://www.w3.org/2000/svg';
const GAP_PT = 15;               // ACS: a title's baseline 15 pt below its structure's ink (render.ts GAP_PT)
const now = () => performance.now();
const node = (name: string, attrs: any, parent: Element, text?: string) => {
  const e = document.createElementNS(NS, name);
  for (const [k, v] of Object.entries(attrs)) if (v !== undefined) e.setAttribute(k, String(v));
  if (text !== undefined) e.textContent = text;
  parent.appendChild(e);
  return e;
};
// The editor's polygon-to-path serialization.
const toPath = (polys: number[][][]) => polys.map((poly) => 'M' + poly.map(([x, y]) => `${x.toFixed(2)} ${y.toFixed(2)}`).join('L') + 'Z').join('');
const dist = (a: Pt, b: Pt) => Math.hypot(a[0] - b[0], a[1] - b[1]);
const boxDist = (p: Pt, b: Box) => Math.hypot(Math.max(b[0] - p[0], 0, p[0] - b[2]), Math.max(b[1] - p[1], 0, p[1] - b[3]));
const boxGap = (a: Box, b: Box) => Math.hypot(Math.max(b[0] - a[2], a[0] - b[2], 0), Math.max(b[1] - a[3], a[1] - b[3], 0));
// A separation on either axis is a lower bound on the Euclidean gap.
function nearerBox(best: number, a: Box, b: Box) {
  if (b[0] - a[2] > best || a[0] - b[2] > best || b[1] - a[3] > best || a[1] - b[3] > best) return best;
  return Math.min(best, boxGap(a, b));
}

function beyond(p: Pt, b: Box, limit: number) {
  return p[0] - b[2] > limit || b[0] - p[0] > limit || p[1] - b[3] > limit || b[1] - p[1] > limit;
}

const union = (bs: Box[]): Box | null => (bs.length ? [Math.min(...bs.map((b) => b[0])), Math.min(...bs.map((b) => b[1])), Math.max(...bs.map((b) => b[2])), Math.max(...bs.map((b) => b[3]))] : null);
const pad = (b: Box, m: number): Box => [b[0] - m, b[1] - m, b[2] + m, b[3] + m];
const segDist = (p: Pt, a: Pt, b: Pt) => {
  const dx = b[0] - a[0], dy = b[1] - a[1], l2 = dx * dx + dy * dy;
  const t = l2 === 0 ? 0 : Math.max(0, Math.min(1, ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / l2));
  return Math.hypot(p[0] - (a[0] + t * dx), p[1] - (a[1] + t * dy));
};
// the axis of a long filled stroke (its far corners' direction through its middle), as check_rules.py reads a bond's
// line from its ink (svg_geometry Shape.ends); null for a stroke not 2.5 times as long as it is wide
const axisOf = (pts: Pt[]): [Pt, Pt] | null => {
  let far = 0, a = pts[0], b = pts[0], area = 0;
  for (let i = 0; i < pts.length; i++) for (let j = i + 1; j < pts.length; j++) { const d = dist(pts[i], pts[j]); if (d > far) { far = d; a = pts[i]; b = pts[j]; } }
  for (let i = 0, j = pts.length - 1; i < pts.length; j = i++) area += (pts[j][0] + pts[i][0]) * (pts[j][1] - pts[i][1]);
  area = Math.abs(area) / 2;
  if (pts.length < 3 || far <= 0 || !(area > 0 && far >= 2.5 * (area / far))) return null;
  const u: Pt = [(b[0] - a[0]) / far, (b[1] - a[1]) / far];
  const c: Pt = [pts.reduce((t, v) => t + v[0], 0) / pts.length, pts.reduce((t, v) => t + v[1], 0) / pts.length];
  const ts = pts.map((v) => (v[0] - c[0]) * u[0] + (v[1] - c[1]) * u[1]), t0 = Math.min(...ts), t1 = Math.max(...ts);
  return [[c[0] + u[0] * t0, c[1] + u[1] * t0], [c[0] + u[0] * t1, c[1] + u[1] * t1]];
};
// the convex hull of points (check_rules.py _hash_hulls)
const convexHull = (pts: Pt[]): Pt[] => {
  const s = [...new Map(pts.map((p) => [p[0] + ',' + p[1], p] as [string, Pt])).values()].sort((p, q) => p[0] - q[0] || p[1] - q[1]);
  const half = (seq: Pt[]) => {
    const h: Pt[] = [];
    for (const p of seq) {
      while (h.length >= 2 && (h[h.length - 1][0] - h[h.length - 2][0]) * (p[1] - h[h.length - 2][1]) - (h[h.length - 1][1] - h[h.length - 2][1]) * (p[0] - h[h.length - 2][0]) <= 0) h.pop();
      h.push(p);
    }
    return h;
  };
  return [...half(s).slice(0, -1), ...half([...s].reverse()).slice(0, -1)];
};
const inPoly = (p: Pt, poly: Pt[]) => {
  let c = false;
  for (let i = 0, j = poly.length - 1; i < poly.length; j = i++) {
    const [xi, yi] = poly[i], [xj, yj] = poly[j];
    if ((yi > p[1]) !== (yj > p[1]) && p[0] < (xj - xi) * (p[1] - yi) / (yj - yi) + xi) c = !c;
  }
  return c;
};
const turn = (p: Pt, q: Pt, r: Pt) => (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0]);
// two segments cross or touch; on one line, only where their spans along it overlap (1 px apart is clear)
const segsMeet = (a: Pt, b: Pt, c: Pt, d: Pt) => {
  const [p, q, r, s] = dist(a, b) >= dist(c, d) ? [a, b, c, d] : [c, d, a, b], l = dist(p, q);
  if (l < 1e-9) return dist(p, r) < 1e-9;
  if (Math.abs(turn(p, q, r)) <= 1e-6 * l && Math.abs(turn(p, q, s)) <= 1e-6 * l) {
    const along = (v: Pt) => ((v[0] - p[0]) * (q[0] - p[0]) + (v[1] - p[1]) * (q[1] - p[1])) / l;
    return Math.max(0, Math.min(along(r), along(s))) <= Math.min(l, Math.max(along(r), along(s))) + 1e-9;
  }
  return turn(a, b, c) * turn(a, b, d) <= 0 && turn(c, d, a) * turn(c, d, b) <= 0;
};
// two polygons overlap or touch
const polysMeet = (p: Pt[], q: Pt[]) => p.some((v) => inPoly(v, q)) || q.some((v) => inPoly(v, p))
  || p.some((a, i) => q.some((c, j) => segsMeet(a, p[(i + 1) % p.length], c, q[(j + 1) % q.length])));
// How much nearer a point lies to the ink of its own bond (polygons, px) than to the ink of any other bond: a tail at a
// bond keeps R.TAIL_MARGIN_PT of it, so that it is not left between two lines (check_rules.py _tail_margin)
function tailMargin(p: Pt, own: Pt[][], others: Pt[][]): number {
  const gap = (poly: Pt[]) => (inPoly(p, poly) ? 0 : Math.min(...poly.map((q, k) => segDist(p, q, poly[(k + 1) % poly.length]))));
  return (others.length ? Math.min(...others.map(gap)) : Infinity) - (own.length ? Math.min(...own.map(gap)) : Infinity);
}
// For paired fishhooks the distance field ignores the area around the shared end.
// Compare both outlines up to the clearance checked on the SVG, including edges between sampled vertices.
function partnerGap(partner: Pt[][], limit: number) {
  const bounds = (p: Pt[]): Box => {
    let x0 = Infinity, y0 = Infinity, x1 = -Infinity, y1 = -Infinity;
    for (const [x, y] of p) { x0 = Math.min(x0, x); y0 = Math.min(y0, y); x1 = Math.max(x1, x); y1 = Math.max(y1, y); }
    return [x0, y0, x1, y1];
  };
  const pieces = partner.map((q) => ({q, box: pad(bounds(q), limit)}));
  return (route: Pt[][]) => {
    let gap = limit;
    for (const p of route) {
      const [x0, y0, x1, y1] = bounds(p);
      for (const {q, box} of pieces) {
        if (x1 < box[0] || y1 < box[1] || x0 > box[2] || y0 > box[3]) continue;
        if (polysMeet(p, q)) return 0;
        for (const [a, b] of [[p, q], [q, p]]) for (const pt of a)
          for (let i = 0; i < b.length; i++) gap = Math.min(gap, segDist(pt, b[i], b[(i + 1) % b.length]));
      }
    }
    return gap;
  };
}
// distance along the ray p + s*u (s >= 0) to where it enters box b, or to segment a-b; null when it misses (check_rules.py _ray_box, _ray_seg)
const rayBox = (p: Pt, u: Pt, b: Box): number | null => {
  let lo = 0, hi = Infinity;
  for (const k of [0, 1]) {
    if (Math.abs(u[k]) < 1e-12) { if (p[k] < b[k] || p[k] > b[k + 2]) return null; continue; }
    const t1 = (b[k] - p[k]) / u[k], t2 = (b[k + 2] - p[k]) / u[k];
    lo = Math.max(lo, Math.min(t1, t2)); hi = Math.min(hi, Math.max(t1, t2));
  }
  return lo <= hi ? lo : null;
};
const raySeg = (p: Pt, u: Pt, a: Pt, b: Pt): number | null => {
  const ex = b[0] - a[0], ey = b[1] - a[1], den = u[0] * ey - u[1] * ex;
  if (Math.abs(den) < 1e-12) return null;
  const s = ((a[0] - p[0]) * ey - (a[1] - p[1]) * ex) / den, w = ((a[0] - p[0]) * u[1] - (a[1] - p[1]) * u[0]) / den;
  return s >= 0 && w >= 0 && w <= 1 ? s : null;
};
const PAIR_SEAT_TIE_DEG = 15;   // a reacting pair's seat on the narrow side of the bond its hook comes back onto counts this many degrees farther (narrowSide)
const pageDeg = (from: Pt, to: Pt) => (((Math.atan2(-(to[1] - from[1]), to[0] - from[0]) * 180) / Math.PI) + 360) % 360;   // counterclockwise on the page
const angDiff = (a: number, b: number) => Math.abs(((a - b + 540) % 360) - 180);
const r2 = (v: number, k = 100) => Math.round(v * k) / k;
const isChargeText = (t: string) => /^\d*[+–−-]$/.test(t);

// Keep Octet's clipping, line spacing and colors for partial and delocalized bonds.
function renderPartialBonds(mol: any, f: any, measure: any, scale: number) {
  const d = nativeRender(mol, f, measure, scale), remove = new Set<number>();
  const dashed = (mol.annotations ?? []).some((a: any) => a.keyword === 'figure-drawing' && JSON.parse(a.content).partial_bonds === 'dashed');
  const marks: {poly: Pt[]; color: string | undefined; alpha: number}[] = [];
  type Stroke = {k: number; lo: number; hi: number};
  const lines: {p: Pt; ux: number; uy: number; offset: number; rows: Stroke[]; start: number; end: number}[] = [];
  const corners = new Map<number, {point: Pt; dir: Pt; trim: (amount: number) => void}[]>();
  mol.bonds.forEach((b: any, bi: number) => {
    if (b.display !== 'dashed' || ![1, 2].includes(b.type)) return;
    const p: Pt = [mol.atoms[b.atoms[0]].location[0] * scale, -mol.atoms[b.atoms[0]].location[1] * scale];
    const q: Pt = [mol.atoms[b.atoms[1]].location[0] * scale, -mol.atoms[b.atoms[1]].location[1] * scale];
    const length = dist(p, q), ux = (q[0] - p[0]) / length, uy = (q[1] - p[1]) / length;
    const offset = b.type === 2 ? (d.sides[bi] || 1) * f.spacing : 0;
    const rows: Stroke[] = [];
    d.polygons.forEach((poly: number[][], k: number) => {
      if (poly.length !== 4) return;
      const along = poly.map(([x, y]) => (x - p[0]) * ux + (y - p[1]) * uy);
      const across = poly.map(([x, y]) => -(x - p[0]) * uy + (y - p[1]) * ux);
      const lo = Math.min(...along), hi = Math.max(...along), off = across.reduce((a, v) => a + v, 0) / 4;
      if (lo < -0.1 || hi > length + 0.1 || hi - lo > f.hash * 0.65 || hi - lo < f.line * 1.1
          || Math.abs(Math.max(...across) - Math.min(...across) - f.line) > 0.1 || Math.abs(off - offset) > 0.1) return;
      rows.push({k, lo, hi});
    });
    if (!rows.length) return;
    const start = Math.min(...rows.map((r) => r.lo)), end = Math.max(...rows.map((r) => r.hi));
    const line = {p, ux, uy, offset, rows, start, end};
    // Octet can clip a short second stroke down to one mark. Extend only
    // toward a bare vertex, leaving room at the corner for the next stroke.
    if (rows.length === 1 && b.type === 2) {
      const inset = Math.max(2 * f.line, 2.2 * f.spacing);
      if (!d.label[b.atoms[0]]) line.start = Math.min(start, inset);
      if (!d.label[b.atoms[1]]) line.end = Math.max(end, length - inset);
    }
    lines.push(line);
    // Two inner dashed lines can end at the same corner. Leave one line width
    // between their nearest edges, accounting for the angle and the stroke width.
    if (b.type === 2) b.atoms.forEach((atom: number, i: number) => {
      const a = i ? line.end : line.start;
      const point: Pt = [p[0] + a * ux - offset * uy, p[1] + a * uy + offset * ux];
      const dir: Pt = i ? [-ux, -uy] : [ux, uy];
      const trim = (amount: number) => {
        const room = Math.max(0, line.end - line.start - 3 * f.line);
        if (i) line.end = Math.min(line.end, a - Math.min(amount, room));
        else line.start = Math.max(line.start, a + Math.min(amount, room));
      };
      const other = corners.get(atom) ?? [];
      for (const prev of other) if (dist(point, prev.point) < f.line) {
        const angle = Math.acos(Math.max(-1, Math.min(1, dir[0] * prev.dir[0] + dir[1] * prev.dir[1])));
        if (angle > 0) {
          const inset = f.line / (2 * Math.tan(angle / 4));
          trim(inset); prev.trim(inset);
        }
      }
      other.push({point, dir, trim});
      corners.set(atom, other);
    });
  });
  for (const {p, ux, uy, offset, rows, start, end} of lines) {
    if (dashed && rows.length >= 3 && !rows.some((r) => r.lo < start || r.hi > end)) continue;
    // Fit at least three marks into the clipped span, keeping their gaps visible.
    const n = Math.max(3, rows.length);
    // A short dash must still look longer than a circular dot.
    const span = end - start, maxWidth = (span - (n - 1) * f.line / 2) / n;
    const width = dashed ? Math.min(rows[0].hi - rows[0].lo, maxWidth,
      Math.max(1.5 * f.line, span / (2 * n - 1))) : f.line;
    const lo = start + width / 2, hi = end - width / 2;
    if (width <= 0 || hi < lo) continue;
    rows.forEach((r) => remove.add(r.k));
    const count = dashed ? n : Math.max(3, Math.round((hi - lo) / (f.hash / 2)) + 1);
    for (let k = 0; k < count; k++) {
      const a = lo + (hi - lo) * k / (count - 1), c: Pt = [p[0] + a * ux - offset * uy, p[1] + a * uy + offset * ux];
      const poly: Pt[] = dashed
        ? [[-1, -1], [-1, 1], [1, 1], [1, -1]].map(([u, v]) =>
            [c[0] + (u * width * ux - v * f.line * uy) / 2, c[1] + (u * width * uy + v * f.line * ux) / 2] as Pt)
        : Array.from({length: 20}, (_, j) => [c[0] + f.line / 2 * Math.cos(-2 * Math.PI * j / 20), c[1] + f.line / 2 * Math.sin(-2 * Math.PI * j / 20)] as Pt);
      marks.push({poly, color: d.colours[rows[0].k], alpha: d.alphas[rows[0].k]});
    }
  }
  if (!remove.size) return d;
  return {...d, polygons: [...d.polygons.filter((_, k) => !remove.has(k)), ...marks.map((x) => x.poly)],
    colours: [...d.colours.filter((_, k) => !remove.has(k)), ...marks.map((x) => x.color)],
    alphas: [...d.alphas.filter((_, k) => !remove.has(k)), ...marks.map((x) => x.alpha)]};
}

// ---------------------------------------------------------------- distance field over drawn ink ---------
// exact Euclidean distance transform of a pixel mask (Felzenszwalb and Huttenlocher, 2012)
function dt1d(f: Float64Array, n: number, d: Float64Array, v: Int32Array, z: Float64Array) {
  const INF = 1e12;
  let k = 0; v[0] = 0; z[0] = -INF; z[1] = INF;
  for (let q = 1; q < n; q++) {
    let s = ((f[q] + q * q) - (f[v[k]] + v[k] * v[k])) / (2 * q - 2 * v[k]);
    while (s <= z[k]) { k--; s = ((f[q] + q * q) - (f[v[k]] + v[k] * v[k])) / (2 * q - 2 * v[k]); }
    k++; v[k] = q; z[k] = s; z[k + 1] = INF;
  }
  k = 0;
  for (let q = 0; q < n; q++) { while (z[k + 1] < q) k++; d[q] = (q - v[k]) * (q - v[k]) + f[v[k]]; }
}
// Vertical pass: keep the sorted ink positions, so unqueried rows never
// need a distance transform. The nearest pixel can be in any other row.
function inkRows(rgba: Uint8ClampedArray, w: number, h: number) {
  const columns: number[][] = new Array(w);
  for (let y = 0, i = 0; y < h; y++) {
    for (let x = 0; x < w; x++, i += 4) if (rgba[i] > 127) (columns[x] ??= []).push(y);
  }
  const f = new Float64Array(w).fill(1e12), d = new Float64Array(w);
  const v = new Int32Array(w), z = new Float64Array(w + 1);
  return (y: number) => {
    for (let x = 0; x < w; x++) {
      const ys = columns[x];
      if (!ys) continue;
      let lo = 0, hi = ys.length;
      while (lo < hi) {
        const mid = (lo + hi) >>> 1;
        if (ys[mid] < y) lo = mid + 1; else hi = mid;
      }
      const dy = Math.min(lo ? y - ys[lo - 1] : Infinity, lo < ys.length ? ys[lo] - y : Infinity);
      f[x] = dy * dy;
    }
    dt1d(f, w, d, v, z);
    const row = new Float32Array(w);
    for (let x = 0; x < w; x++) row[x] = Math.sqrt(d[x]);
    return row;
  };
}

// Distance (px) from any point to the nearest drawn polygon or box.
class Field {
  x0: number; y0: number; w: number; h: number;
  private rows: Float32Array[];
  private computeRow: (y: number) => Float32Array;
  constructor(box: Box, ink: {polys?: number[][][]; boxes?: Box[]}) {
    this.x0 = Math.floor(box[0]) - 20; this.y0 = Math.floor(box[1]) - 20;
    this.w = Math.ceil(box[2] - box[0]) + 40; this.h = Math.ceil(box[3] - box[1]) + 40;
    const cv = document.createElement('canvas'); cv.width = this.w; cv.height = this.h;
    const c = cv.getContext('2d', {willReadFrequently: true})!;
    c.fillStyle = '#000'; c.fillRect(0, 0, this.w, this.h);
    c.fillStyle = '#fff'; c.strokeStyle = '#fff'; c.lineWidth = 1;
    const M = 16, X0 = this.x0 - M, X1 = this.x0 + this.w + M, Y0 = this.y0 - M, Y1 = this.y0 + this.h + M;
    for (const poly of ink.polys ?? []) {
      let lx = Infinity, hx = -Infinity, ly = Infinity, hy = -Infinity;
      for (const v of poly) { const x = v[0], y = v[1]; if (x < lx) lx = x; if (x > hx) hx = x; if (y < ly) ly = y; if (y > hy) hy = y; }
      if (hx < X0 || lx > X1 || hy < Y0 || ly > Y1) continue;
      c.beginPath(); poly.forEach(([x, y], i) => (i ? c.lineTo(x - this.x0, y - this.y0) : c.moveTo(x - this.x0, y - this.y0))); c.closePath(); c.fill(); c.stroke(); }
    for (const b of ink.boxes ?? []) c.fillRect(b[0] - this.x0, b[1] - this.y0, b[2] - b[0], b[3] - b[1]);
    this.computeRow = inkRows(c.getImageData(0, 0, this.w, this.h).data, this.w, this.h);
    this.rows = new Array(this.h);
  }
  at(p: Pt): number { return this.atXY(p[0], p[1]); }
  atXY(px: number, py: number): number {
    // the pixel that holds the point (pixel k covers k..k+1 of the canvas)
    const x = Math.floor(px - this.x0), y = Math.floor(py - this.y0);
    if (x < 0 || y < 0 || x >= this.w || y >= this.h) return 1e3;
    const row = this.rows[y] ?? (this.rows[y] = this.computeRow(y));
    return row[x];
  }
  // the smallest distance over a box (sampled every `step` px, edges and corners included)
  overBox(b: Box, step = 3): number {
    let m = 1e9;
    for (let x = b[0]; x <= b[2] + 0.01; x += step) for (let y = b[1]; y <= b[3] + 0.01; y += step) m = Math.min(m, this.at([x, y]));
    for (const p of [[b[0], b[1]], [b[2], b[1]], [b[0], b[3]], [b[2], b[3]], [(b[0] + b[2]) / 2, b[1]], [(b[0] + b[2]) / 2, b[3]], [b[0], (b[1] + b[3]) / 2], [b[2], (b[1] + b[3]) / 2]] as Pt[]) m = Math.min(m, this.at(p));
    return m;
  }
}

// The smallest distance over several fields: one over the whole figure and small ones over single arrows (a field
// returns 1000 outside its own box, which is at least 20 px from its ink).
// Group obstacles by bond-width columns, preserving input order. Include
// both ends of every interval, also for negative coordinates.
function byColumn<T>(items: T[], bounds: (item: T) => Box): (x: number) => T[] {
  const columns: T[][] = [], empty: T[] = [];
  let origin = Infinity;
  const boxes = items.map(bounds);
  for (const b of boxes) origin = Math.min(origin, Math.floor(b[0] / L));
  if (!items.length) return () => empty;
  boxes.forEach((b, j) => {
    const end = Math.floor(b[2] / L) - origin;
    for (let k = Math.floor(b[0] / L) - origin; k <= end; k++) (columns[k] ??= []).push(items[j]);
  });
  return x => columns[Math.floor(x / L) - origin] ?? empty;
}

// Outside a previously placed arrow's field atXY returns the cap (1000).
// Share the same lookup for both base fields and for paired fishhooks.
function arrowClearance(fields: Field[]) {
  const nearby = byColumn(fields, f => [f.x0, f.y0, f.x0 + f.w, f.y0 + f.h]);
  return (base: Field, x: number, y: number, omit?: Field) => {
    let best = Math.min(1e3, base.atXY(x, y));
    for (const f of nearby(x)) if (f !== omit) best = Math.min(best, f.atXY(x, y));
    return best;
  };
}

// ---------------------------------------------------------------- shared context ---------
function makeCtx(mol: any) {
  const style = mol.style, f = frameStyle(style, L), family = fontStack(style.labelFont), pt = (4 / 3) * f.k;
  const measure = (t: string, face?: any) => measurer(face?.font ? fontStack(face.font) : family, f.size, !!face?.bold, !!face?.italic)(t);
  const cctx = document.createElement('canvas').getContext('2d')!;
  const runWidth = (t: string, size: number, bold: boolean | undefined, italic: boolean | undefined, fam: string) => { cctx.font = `${italic ? 'italic ' : ''}${bold ? 'bold ' : ''}${size}px ${fam}`; return cctx.measureText(t).width; };
  // a caption line's width, as the editor measures it: rich text by its runs, conditions on an arrow as a formula
  const capWidth = (t: string, c: any, line = 0) => {
    const px = (c.size ?? style.captionSize) * pt, fam = fontStack(c.font ?? style.captionFont);
    if (c.runs) return (richLines(c.runs)[line] ?? []).reduce((w: number, r: any) => w + runWidth(r.text, (r.size ? r.size * pt : px) * (r.script ? 0.75 : 1), r.bold ?? c.bold, r.italic ?? c.italic, fontStack(r.font ?? c.font ?? style.captionFont)), 0);
    if (formulaCaption(c)) return formulaRuns(t).reduce((w: number, r: any) => w + runWidth(r.text, r.sub ? 0.75 * px : px, c.bold, c.italic, fam), 0);
    return runWidth(t, px, c.bold, c.italic, fam);
  };
  const ratio = (a: any) => (a.size && f.labelPt ? a.size / f.labelPt : 1) * (a.scale ?? 1);
  return {style, f, family, pt, measure, capWidth, ratio};
}
type Ctx = ReturnType<typeof makeCtx>;
// The font the browser draws the labels with, against Arial's own advance widths (Octet's arial.ts): a line of letters
// and digits measured on a canvas.  Without Arial or a font with its widths (Liberation Sans, Arimo) the browser falls
// back to another font, and every label box, gap and visible line is measured in it (the SVG still names Arial).
const FONT_TEST = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789';
const FONT_WIDTH_TOL = 0.01;
function fontCheck(ctx: Ctx) {
  const font = ctx.style.labelFont as string, c = document.createElement('canvas').getContext('2d')!;
  c.font = `100px ${ctx.family}`;
  const measured = c.measureText(FONT_TEST).width, arial = widthOf(FONT_TEST, 100);
  return {font, family: ctx.family, checked: font === 'Arial' || font === 'Helvetica', measured_px: r2(measured, 1000), arial_px: r2(arial, 1000), ratio: r2(measured / arial, 10000)};
}
(window as any).checkEnvironment = () => {
  const font = fontCheck(makeCtx({style: {...DEFAULT_STYLE, labelFont: 'Arial'}}));
  return {...font, ok: font.checked && Math.abs(font.ratio - 1) <= FONT_WIDTH_TOL};
};
const atomPxOf = (mol: any): Pt[] => mol.atoms.map((a: any) => [a.location[0] * L, -a.location[1] * L] as Pt);
// Octet stretches a reaction arrow to the width of its text.  The text of a steep arrow stands beside it, level with its
// middle (Octet's rule: under half its length across), so its width says nothing of the length: the layout sets that.
const steepArrow = (a: any) => Math.abs(a.to[0] - a.from[0]) < 0.5 * Math.hypot(a.to[0] - a.from[0], a.to[1] - a.from[1]);
const fittedArrows = (mol: any, ctx: Ctx) => {
  const steep = new Set((mol.arrows ?? []).filter(steepArrow).map((a: any) => a.id));
  return fitArrows(mol, L, (c: any) => steep.has(c.on?.arrow) ? 0 : Math.max(...c.text.split('\n').map((t: string, j: number) => ctx.capWidth(t, c, j))), ctx.pt);
};
// The drawn shapes of an arrow.  Octet runs the shaft of a half head (a fishhook) on to the tip and lays the barb beside
// it, so the head reads as sitting on the line, and it shrinks the head of a short unbent arrow to its length, so the
// heads of one figure differ in size.  Here every half head has one size (FISHHOOK_HEAD, in line widths, three quarters
// of Octet's curved-arrow head so that a short hook still shows its curve), pointing along the chord of its own length
// as Octet's does, and the shaft stops at its notch: the head takes over there at the full width of the line, narrowing
// to the tip on one side, with the barb on the other (the side Octet puts it).  Routing, a kept route, the gaps in a
// hydrogen bond, the obstacles and the SVG all take an arrow's shapes from here.
const FISHHOOK_HEAD = {length: 6, centre: 5.25, width: 2};
function drawnShapes(a: any, f: any, L: number): number[][][] {
  const shapes = arrowShapes(a, f, L) as number[][][];
  const half = headsOf(a).end;
  if (half !== 'left' && half !== 'right') return shapes;
  const heads = shapes.filter((q) => q.length === 3);
  if (heads.length !== 1) return shapes;
  const path = (arrowPath(a, L) as number[][]).map((p) => [p[0], p[1]] as Pt);
  if (path.length < 2) return shapes;
  const hw = f.line / 2, H = FISHHOOK_HEAD.length * f.line, C = FISHHOOK_HEAD.centre * f.line, W = FISHHOOK_HEAD.width * f.line;
  // the path shortened by `trim` at its end, and the point where it then ends
  const cut = (pts: Pt[], trim: number): Pt[] => {
    const out = [...pts];
    for (let left = trim; left > 0 && out.length > 1; ) {
      const q = out[out.length - 1], p = out[out.length - 2], d = dist(p, q);
      if (d > left) { out[out.length - 1] = [q[0] + (p[0] - q[0]) * left / d, q[1] + (p[1] - q[1]) * left / d]; break; }
      left -= d; out.pop();
    }
    return out;
  };
  const T = path[path.length - 1], back = cut(path, H).pop()!;
  const dl = dist(back, T) || 1, u: Pt = [(T[0] - back[0]) / dl, (T[1] - back[1]) / dl], n: Pt = [-u[1], u[0]];
  // the barb on the side Octet draws it (render.ts: a left half head's barb is at -n, a right one's at +n), which on a
  // tight arc is not always the side Octet's own notch falls on from this shorter head's axis
  const sgn = half === 'left' ? -1 : 1;
  const base: Pt = [T[0] - u[0] * H, T[1] - u[1] * H], notch: Pt = [T[0] - u[0] * C, T[1] - u[1] * C];
  const shaft = cut(path, C);
  const out: number[][][] = shapes.filter((q) => q.length !== 3 && q.length !== 4);
  for (let k = 0; k + 1 < shaft.length; k++) {
    const p = shaft[k], q = shaft[k + 1], d = dist(p, q);
    if (d < 1e-9) continue;
    const m: Pt = [-(q[1] - p[1]) / d * hw, (q[0] - p[0]) / d * hw];
    out.push([[p[0] + m[0], p[1] + m[1]], [q[0] + m[0], q[1] + m[1]], [q[0] - m[0], q[1] - m[1]], [p[0] - m[0], p[1] - m[1]]]);
  }
  const end = shaft[shaft.length - 1];
  // The SVG fills all subpaths together. Keep the head's winding the same as
  // the shaft's so their overlap at the notch cannot cancel the fill.
  const head = [T, [base[0] + n[0] * sgn * W, base[1] + n[1] * sgn * W],
                [end[0] + n[0] * sgn * hw, end[1] + n[1] * sgn * hw],
                [end[0] - n[0] * sgn * hw, end[1] - n[1] * sgn * hw]];
  out.push(sgn < 0 ? head : [T, head[3], head[2], head[1]]);
  return out;
}

const placed = (mol: any, d: any, ctx: Ctx, arrows: any[]) => placeCaptions(mol, d, ctx.capWidth, arrows, ctx.pt, ctx.style.captionSize);
// Captions that are obstacles while things are placed: not the atom numbers (placed last) and not the titles that are
// still waiting for their place (they sit at the origin until then).
const obstacleCaps = (mol: any, caps: any[], job: any) => {
  const skip = new Set<number>([...(job.numbers ?? []).map((n: NumberReq) => mol.captions[n.caption]?.id),
    ...(job.titles ?? []).filter((t: TitleReq) => (t.autoX || t.autoY) && !job.titlesPlaced).map((t: TitleReq) => mol.captions[t.caption]?.id)]);
  return caps.filter((c: any) => !skip.has(c.id));
};

// What each polygon of a drawing is: 'mark' (a circled charge's ring and sign, lone pairs, radical dots: polygons wholly
// inside the mark's reach around its center in `electrons`), 'hbond' (the dots of a hydrogen bond) or 'bond'.
function classify(mol: any, d: any, ctx: Ctx): string[] {
  const {f, ratio} = ctx, hw = f.line / 2, cls: string[] = d.polygons.map(() => 'bond'), px = atomPxOf(mol);
  mol.bonds.forEach((b: any) => {
    if (b.type !== HBOND) return;
    const p = px[b.atoms[0]], q = px[b.atoms[1]];
    d.polygons.forEach((poly: number[][], k: number) => { if (cls[k] === 'bond' && poly.every(([x, y]) => segDist([x, y], p, q) <= hw + 0.5)) cls[k] = 'hbond'; });
  });
  for (const e of d.electrons) {
    if (!e.key) continue;
    const z = f.size * ratio(mol.atoms[e.atom]);
    const r = e.key === 'charge' ? (mol.atoms[e.atom].circled ? 0.34 * z + hw + 0.6 : 0) : e.key.startsWith('pair') ? 0.28 * z + hw + 0.6 : e.key.startsWith('radical') ? 0.1 * z + 0.6 : 0;
    if (!r) continue;
    d.polygons.forEach((poly: number[][], k: number) => { if (cls[k] === 'bond' && poly.every(([x, y]) => Math.hypot(x - e.at[0], y - e.at[1]) <= r)) cls[k] = 'mark'; });
  }
  return cls;
}

// ---------------------------------------------------------------- one model of the drawn ink ---------
// Everything drawn at a point of the pipeline, each piece tagged with what it is and the atoms it belongs to: bond
// strokes (wedges, hashes, partial-bond dots), hydrogen-bond dots, marks (lone pairs, radical dots, circled charges),
// label pieces, captions other than the numbers and unplaced titles, straight arrows, shapes, and when given the routed
// curved arrows and the placed numbers.  Every placement step measures its candidates against this one list, leaving
// out only what it places and what that item is meant to meet, as check_rules.py measures the saved drawing against
// all of it.
type Ink = {kind: 'bond' | 'hbond' | 'mark' | 'label' | 'caption' | 'arrow' | 'shape' | 'curved' | 'number'; atoms: number[]; key?: string; poly?: number[][]; box?: Box};
// the reach of a mark around its center in `electrons` (classify uses the same)
const markReach = (mol: any, ctx: Ctx, e: any) => {
  const z = ctx.f.size * ctx.ratio(mol.atoms[e.atom]), hw = ctx.f.line / 2;
  return e.key === 'charge' ? (mol.atoms[e.atom].circled ? 0.34 * z + hw + 0.6 : 0) : e.key?.startsWith('pair') ? 0.28 * z + hw + 0.6 : e.key?.startsWith('radical') ? 0.1 * z + 0.6 : 0;
};
function inkOf(mol: any, ctx: Ctx, job: any, d: any, more: {curved?: number[][][]; numbers?: Box[]; owners?: boolean; fixed?: Ink[]} = {}): Ink[] {
  // bond strokes name their bond's atoms only when asked (owners: true); `fixed` gives the captions, straight arrows and
  // shapes when the caller has them already (they do not change while marks are seated)
  const {f} = ctx, cls = classify(mol, d, ctx), owners = more.owners ? polygonOwners(mol, d, cls) : null, px = atomPxOf(mol), hw = f.line / 2;
  const marks = d.electrons.filter((e: any) => e.key).map((e: any) => ({e, r: markReach(mol, ctx, e)})).filter((m: any) => m.r);
  const hbonds = mol.bonds.filter((b: any) => b.type === HBOND);
  const out: Ink[] = d.polygons.map((poly: number[][], k: number): Ink => {
    if (cls[k] === 'mark') {
      const m = marks.find(({e, r}: any) => poly.every(([x, y]) => Math.hypot(x - e.at[0], y - e.at[1]) <= r));
      return {kind: 'mark', atoms: m ? [m.e.atom] : [], key: m?.e.key, poly};
    }
    if (cls[k] === 'hbond') {
      const b = hbonds.find((h: any) => poly.every(([x, y]) => segDist([x, y], px[h.atoms[0]], px[h.atoms[1]]) <= hw + 0.5));
      return {kind: 'hbond', atoms: b ? [...b.atoms] : [], poly};
    }
    return {kind: 'bond', atoms: owners && owners[k] >= 0 ? [...mol.bonds[owners[k]].atoms] : [], poly};
  });
  piecesOf(mol, d, ctx).forEach((list, i) => list.forEach((p) => out.push({kind: 'label', atoms: [i], key: p.text, box: p.box})));
  if (more.fixed) out.push(...more.fixed);
  else {
    const straight = fittedArrows(mol, ctx);
    for (const c of obstacleCaps(mol, placed(mol, d, ctx, straight), job)) out.push({kind: 'caption', atoms: [], box: c.box});
    for (const a of straight) for (const poly of drawnShapes(a, f, L)) out.push({kind: 'arrow', atoms: [], poly});
    for (const sh of mol.shapes ?? []) for (const poly of shapeInk(sh, f, L)) out.push({kind: 'shape', atoms: [], poly});
  }
  for (const poly of more.curved ?? []) out.push({kind: 'curved', atoms: [], poly});
  for (const b of more.numbers ?? []) out.push({kind: 'number', atoms: [], box: b});
  return out;
}
// the captions, straight arrows and shapes of the shared ink, from captions already placed and arrows already fitted
const fixedInkOf = (mol: any, ctx: Ctx, job: any, caps: any[], straight: any[]): Ink[] => [
  ...obstacleCaps(mol, caps, job).map((c: any): Ink => ({kind: 'caption', atoms: [], box: c.box})),
  ...straight.flatMap((a: any) => drawnShapes(a, ctx.f, L)).map((poly: number[][]): Ink => ({kind: 'arrow', atoms: [], poly})),
  ...(mol.shapes ?? []).flatMap((sh: any) => shapeInk(sh, ctx.f, L)).map((poly: number[][]): Ink => ({kind: 'shape', atoms: [], poly}))];
// the distance field of the ink kept by `keep`, over `box`
const inkField = (ink: Ink[], box: Box, keep: (x: Ink) => boolean = () => true) =>
  new Field(box, {polys: ink.filter((x) => x.poly && keep(x)).map((x) => x.poly!), boxes: ink.filter((x) => x.box && keep(x)).map((x) => x.box!)});

// The drawn (visible) part of each bond, measured along its axis on its own polygons (px): a bond that stops at a letter
// is shorter than its atom-to-atom length, and this is what the eye reads as its length. s0 and s1 run from atoms[0].
const ownersMemo = new WeakMap<any, number[]>();
// The bond each 'bond' polygon belongs to: the one whose axis is nearest to the polygon's center (-1: none).
function polygonOwners(mol: any, d: any, cls: string[]): number[] {
  const hit = ownersMemo.get(d);
  if (hit) return hit;
  const px = (i: number): Pt => [mol.atoms[i].location[0] * L, -mol.atoms[i].location[1] * L];
  const owners = d.polygons.map((poly: number[][], k: number) => {
    if (cls[k] !== 'bond') return -1;
    const center: Pt = [poly.reduce((s, p) => s + p[0], 0) / poly.length, poly.reduce((s, p) => s + p[1], 0) / poly.length];
    let owner = -1, nearest = Infinity;
    mol.bonds.forEach((other: any, oi: number) => {
      if (other.type === HBOND || other.atoms.some((i: number) => mol.atoms[i].hidden)) return;
      const gap = segDist(center, px(other.atoms[0]), px(other.atoms[1]));
      if (gap < nearest) { nearest = gap; owner = oi; }
    });
    return owner;
  });
  ownersMemo.set(d, owners);
  return owners;
}
function bondVisible(mol: any, d: any, ctx: Ctx, cls: string[], bi: number): {len: number; s0: number; s1: number; visible: number} | null {
  const {f} = ctx, b = mol.bonds[bi];
  if (b.type === HBOND) return null;
  const px = (i: number): Pt => [mol.atoms[i].location[0] * L, -mol.atoms[i].location[1] * L];
  const p = px(b.atoms[0]), q = px(b.atoms[1]), len = dist(p, q);
  if (len < 1e-6) return null;
  const u: Pt = [(q[0] - p[0]) / len, (q[1] - p[1]) / len];
  const off = b.type === 1 && !b.stereo && b.display !== 'bold' ? 0 : b.type === 14 ? 1.5 * f.spacing : f.spacing;
  const half = b.stereo || b.display ? 0.75 * f.bold + f.line / 2 : f.line / 2;
  const tol = off + half + 1.0;
  let s0 = Infinity, s1 = -Infinity;
  const owners = polygonOwners(mol, d, cls);
  d.polygons.forEach((poly: number[][], k: number) => {
    if (owners[k] !== bi) return;
    let amin = Infinity, amax = -Infinity, pe = 0;
    for (const [x, y] of poly) { const a = (x - p[0]) * u[0] + (y - p[1]) * u[1]; amin = Math.min(amin, a); amax = Math.max(amax, a); pe = Math.max(pe, Math.abs((x - p[0]) * u[1] - (y - p[1]) * u[0])); }
    if (pe > tol || amax < 0 || amin > len) return;
    s0 = Math.min(s0, amin); s1 = Math.max(s1, amax);
  });
  if (!Number.isFinite(s0)) return null;
  s0 = Math.max(0, s0); s1 = Math.min(len, s1);
  return {len, s0, s1, visible: s1 - s0};
}

// Each atom's label pieces (px boxes from Octet's glyph metrics) and whether a piece is a charge sign.
function piecesOf(mol: any, d: any, ctx: Ctx) {
  const {f, measure} = ctx, px = atomPxOf(mol), key = (p: Pt) => `${Math.round(p[0] * 2)} ${Math.round(p[1] * 2)}`;
  const at = new Map<string, number>();
  // A folded H has coordinates but no label of its own. It can coincide with a visible atom.
  px.forEach((p, i) => { if (!mol.atoms[i].hidden) at.set(key(p), i); });
  // box: the advance from the cap ascent to the lowest ink; ink: the glyphs' own ink (what a reader sees and what
  // check_rules.py measures numbers against)
  const out: {text: string; box: Box; ink: Box; sign: boolean; k: number}[][] = mol.atoms.map(() => []);
  d.labels.forEach((l: any, k: number) => {
    const a = d.labelAt[k] ? at.get(key(d.labelAt[k])) : undefined;
    if (a === undefined) return;
    const m = measure(l.text, l.font || l.bold || l.italic ? {font: l.font, bold: l.bold, italic: l.italic} : undefined), s = l.size / f.size;
    let desc = 0;                    // ink below the baseline (the g of Mg)
    let il = Infinity, it = Infinity, ir = -Infinity, ib = -Infinity;
    for (const q of m.outline) { if (q[1] > desc) desc = q[1]; il = Math.min(il, q[0]); ir = Math.max(ir, q[0]); it = Math.min(it, q[1]); ib = Math.max(ib, q[1]); }
    const box: Box = [l.x, l.y - m.ascent * s, l.x + m.width * s, l.y + desc * s];
    out[a].push({text: l.text, box, ink: Number.isFinite(il) ? [l.x + il * s, l.y + it * s, l.x + ir * s, l.y + ib * s] : box, sign: isChargeText(l.text), k});
  });
  return out;
}

// The box of an atom's own symbol (the O of OH, the N of NH3, the C of CH3) without the hydrogens written beside it;
// the whole label when it holds no such piece (abbreviations); null for a bare vertex.
function ownSymbol(mol: any, pcs: {text: string; box: Box; sign: boolean}[][], px: Pt[], i: number): Box | null {
  const own = pcs[i].filter((p) => !p.sign && p.text === mol.atoms[i].label);
  return own.length ? own.reduce((a, b) => (boxDist(px[i], a.box) <= boxDist(px[i], b.box) ? a : b)).box : union(pcs[i].filter((p) => !p.sign).map((p) => p.box));
}

// What an arrow end reads as: the nearest atom (the box of its symbol letters, or the point of a bare vertex), unless a
// bond is nearer and the end sits beside the middle part of that bond (20-80 % along it): then that bond.
// `center` is the atom whose center is nearest.  The router keeps every end reading as what was asked; the report
// gives this reading for each end.
// of a bond's length: how far a bond end of an arrow stays inside the part of the bond that reads as the bond
const BOND_END_EDGE = 0.03;
const MISREAD_BOND = 2000;    // a bond end read as an atom or another bond (see misread in routeArrows)
const MISREAD_EDGE = 1000;    // a bond end within BOND_END_EDGE of reading as the atom: above any cramped tail
function readEnd(mol: any, px: Pt[], symbolBox: (j: number) => Box | null, p: Pt, drawing: any, cls: string[]) {
  let atom = -1, dA = 1e9, center = -1, dC = 1e9, bond = -1, dB = 1e9, along = 0;
  px.forEach((q, j) => {
    if (mol.atoms[j].hidden) return;
    const b = symbolBox(j), v = b ? boxDist(p, b) : dist(p, q), c = dist(p, q);
    if (v < dA) { dA = v; atom = j; }
    if (c < dC) { dC = c; center = j; }
  });
  mol.bonds.forEach((b: any, bi: number) => { if (b.type === HBOND || b.atoms.some((i: number) => mol.atoms[i].hidden)) return; const v = segDist(p, px[b.atoms[0]], px[b.atoms[1]]); if (v < dB) { dB = v; bond = bi; } });
  if (bond >= 0) {
    const a = px[mol.bonds[bond].atoms[0]], c = px[mol.bonds[bond].atoms[1]], l2 = (c[0] - a[0]) ** 2 + (c[1] - a[1]) ** 2;
    along = l2 ? ((p[0] - a[0]) * (c[0] - a[0]) + (p[1] - a[1]) * (c[1] - a[1])) / l2 : 0;
  }
  const middle = bond >= 0 && along > R.BOND_MIDDLE[0] && along < R.BOND_MIDDLE[1];
  // Between two symbols the outer line of a multiple bond can be nearer
  // than either letter even when its axis is not. Measure the actual strokes
  // (including their clipping at the labels), without changing the bond or
  // the part of its length that can be read as a bond end.
  if (middle && dB >= dA && [2, 3].includes(mol.bonds[bond].type) && mol.bonds[bond].atoms.includes(atom)
      && mol.bonds[bond].atoms.every((i: number) => symbolBox(i))) {
    const [a, b] = mol.bonds[bond].atoms.map((i: number) => px[i]);
    const project = (q: Pt) => (q[0] - a[0]) * (b[0] - a[0]) + (q[1] - a[1]) * (b[1] - a[1]);
    const owners = polygonOwners(mol, drawing, cls);
    owners.forEach((owner, k) => {
      if (owner !== bond) return;
      const poly: Pt[] = drawing.polygons[k];
      // Near a clipped end the arrow can still refer to the atom itself.
      const ts = poly.map(project), lo = Math.min(...ts), hi = Math.max(...ts);
      if (hi <= lo || Math.abs((project(p) - lo) / (hi - lo) - 0.5) > R.BOND_END_OFF) return;
      for (let i = 0; i < poly.length; i++) dB = Math.min(dB, segDist(p, poly[i], poly[(i + 1) % poly.length]));
    });
  }
  return {kind: (middle && dB < dA ? 'bond' : 'atom') as 'atom' | 'bond', atom, bond, center, dA, dB, middle, along};
}

// the atoms on start's side of bond `cut` (hydrogen bonds do not join, nor, with skipPartial, the partial bonds of a
// transition state); null when the bond is in a ring
function branchSide(mol: any, start: number, across: number, cut: number, skipPartial = false): number[] | null {
  const seen = new Set<number>([start]), todo = [start];
  while (todo.length) {
    const i = todo.pop()!;
    mol.bonds.forEach((b: any, k: number) => {
      if (k === cut || b.type === HBOND || (skipPartial && b.type === 1 && b.display === 'dashed') || !b.atoms.includes(i)) return;
      const j = b.atoms[0] === i ? b.atoms[1] : b.atoms[0];
      if (!seen.has(j)) { seen.add(j); todo.push(j); }
    });
  }
  return seen.has(across) ? null : [...seen];
}

// A delocalized edge in a covalent ring cannot grow by translating a branch.
// Rotate each end about its other ring neighbour, carrying its substituents.
// Try one end first. A pair of labeled vertices can need both ends to move.
function growRingEdge(mol: any, ctx: Ctx, bi: number, visible: number) {
  const ends: number[] = mol.bonds[bi].atoms, minimum = 0.4 * L;
  const save = ends.map((i: number) => mol.atoms[i].align);
  const sides = ends.map((i: number) => hydrogenSide(mol, ctx, i));
  ends.forEach((i: number, k: number) => {
    // Anchor the element at the vertex instead of centering the entire CH label.
    if (save[k] === 'centre' && sides[k] === 'right') mol.atoms[i].align = 'left';
  });
  const swings: {moving: number; branch: number[]; was: number[][]; turn: (theta: number) => void}[] = [];
  for (const k of sides[0] && !sides[1] ? [1, 0] : [0, 1]) {
    const moving = ends[k];
    const branch = [moving], pivots: number[] = [];
    mol.bonds.forEach((e: any, index: number) => {
      if (index === bi || e.type === HBOND || (e.type === 1 && e.display === 'dashed') || !e.atoms.includes(moving)) return;
      const j = e.atoms.find((a: number) => a !== moving);
      const atoms = branchSide(mol, j, moving, index, true);
      if (atoms) branch.push(...atoms);
      else pivots.push(j);
    });
    if (pivots.length !== 1) continue;
    const pivot = mol.atoms[pivots[0]].location, was = branch.map(i => mol.atoms[i].location);
    const x = was[0][0] - pivot[0], y = was[0][1] - pivot[1];
    const turn = (angle: number) => {
      const c = Math.cos(angle), s = Math.sin(angle);
      const dx = pivot[0] + x * c - y * s - was[0][0], dy = pivot[1] + y * c + x * s - was[0][1];
      branch.forEach((i, j) => {
        const p = was[j];
        mol.atoms[i].location = [p[0] + dx, p[1] + dy, ...p.slice(2)];
      });
    };
    swings.push({moving, branch, turn, was});
  }
  const span = () => dist(mol.atoms[ends[0]].location, mol.atoms[ends[1]].location);
  const length = span(), trials = swings.map(a => [a]);
  if (swings.length === 2 && !swings[0].branch.some(i => swings[1].branch.includes(i))) trials.push(swings);
  for (const trial of trials) {
    // Prefer a half-stroke of extra room. The final fallback uses the
    // measured solid line with a rounding margin, still above 0.4 bonds.
    const target = minimum + (trial.length === 1 ? ctx.f.line / 2 : 0.01);
    for (let deg = 1; deg <= 10; deg++) for (const sign of [1, -1]) {
      trial.forEach((a, k) => a.turn((k ? -sign : sign) * deg * Math.PI / 180));
      const next = span();
      if (next > length && next <= R.STRETCH_MAX) {
        const test = drawn(mol, ctx);
        const shown = bondVisible(mol, test.d, ctx, test.cls, bi)?.visible ?? 0;
        if (shown >= target && shown <= LINE_SHOW) {
          const {moving, was} = trial[0];
          return {bond: bi, moving, named: false, branch: trial.flatMap(a => a.branch),
            moved_px: dist(mol.atoms[moving].location, was[0]) * L,
            length_before_px: length * L, length_px: next * L, visible_before_px: visible, visible_px: shown, target_px: minimum};
        }
      }
      for (const a of trial) a.branch.forEach((i, j) => { mol.atoms[i].location = a.was[j]; });
    }
  }
  ends.forEach((i: number, k: number) => { mol.atoms[i].align = save[k]; });
}

// ---------------------------------------------------------------- 1. label-label bonds ---------
const LINE_SHOW = 0.6 * L, LINE_DOT = 0.25 * L;

// Visible terminal ligands of five- and six-coordinate centers. A hydrogen
// bond is a contact and hidden hydrogens have no separate label.
function terminalLigands(mol: any) {
  const degree = mol.atoms.map(() => 0), ends = new Map<number, number>();
  const edges = mol.bonds.filter((b: any) => b.type !== HBOND && !b.atoms.some((i: number) => mol.atoms[i].hidden));
  for (const b of edges) for (const i of b.atoms) degree[i]++;
  for (const {atoms: [i, j]} of edges) {
    if (degree[i] >= 5 && degree[j] === 1) ends.set(j, i);
    if (degree[j] >= 5 && degree[i] === 1) ends.set(i, j);
  }
  // A lone axial ligand in a chelate has no terminal partner to align with.
  const counts = new Map<number, number>();
  for (const center of ends.values()) counts.set(center, (counts.get(center) ?? 0) + 1);
  for (const [end, center] of ends) if (counts.get(center) === 1) ends.delete(end);
  return ends;
}

// Give each center a common radius based on its most occluded labeled bond.
function lengthenLabelBonds(mol: any, ctx: Ctx, job: any, extra: Set<number> = new Set()) {
  const t0 = now(), rows: any[] = [], skipped: any[] = [], moveEnds = job.moveEnds ?? [];
  const terminals = terminalLigands(mol), radius = new Map<number, number>();
  if (terminals.size) {
    const {d, cls} = drawn(mol, ctx);
    mol.bonds.forEach((b: any, bi: number) => {
      const end = b.atoms.find((i: number) => terminals.has(i)), center = terminals.get(end);
      if (center == null || !b.atoms.includes(center) || b.type === HBOND || !d.label[end] || !d.label[center]) return;
      const visible = bondVisible(mol, d, ctx, cls, bi)?.visible ?? 0;
      const length = dist(mol.atoms[center].location, mol.atoms[end].location);
      radius.set(center, Math.min(R.STRETCH_CAP, Math.max(radius.get(center) ?? 0, length + (LINE_SHOW - visible) / L)));
    });
  }
  const bondOf = (e: End) => mol.bonds.findIndex((b: any) => b.type !== HBOND && b.atoms.includes(e.atoms[0]) && b.atoms.includes(e.atoms[1]));
  const withArrow = new Set<number>(((job.curved ?? []) as CurvedReq[]).flatMap((r) => [r.src, r.snk]).filter((e) => e.kind === 'bond').map(bondOf));
  // a bond in a ring that only partial bonds close (a transition state's cyclic array) grows like an open-chain bond
  const side = (start: number, across: number, cut: number) => branchSide(mol, start, across, cut) ?? branchSide(mol, start, across, cut, true);
  mol.bonds.forEach((b: any, bi: number) => {
    if (b.type === HBOND || b.atoms.some((i: number) => mol.atoms[i].hidden) || (extra.size && !extra.has(bi))) return;
    const {d, cls} = drawn(mol, ctx);
    if (!b.atoms.every((i: number) => d.label[i])) return;
    const v = bondVisible(mol, d, ctx, cls, bi), visible = v?.visible ?? 0;
    // a partial bond needs room for three marks, and a 1.5 bond for its solid line and three dashes (partial_dashes)
    const marked = [1, 2].includes(b.type) && b.display === 'dashed';
    const end = b.atoms.find((i: number) => terminals.has(i));
    const target = end == null ? undefined : radius.get(terminals.get(end)!);
    if (target == null && (visible >= LINE_SHOW || (visible >= LINE_DOT && !withArrow.has(bi) && !extra.has(bi) && !marked))) return;
    const asked = moveEnds.find((r: any) => r.bond === bi)?.atom;
    const ends = b.atoms.map((i: number) => ({i, atoms: side(i, b.atoms[0] === i ? b.atoms[1] : b.atoms[0], bi)})).filter((c: any) => c.atoms)
      .sort((p: any, q: any) => Number(q.i === asked) - Number(p.i === asked) || p.atoms.length - q.atoms.length);
    if (!ends.length) {
      const grown = marked && b.type === 2 && visible < 0.4 * L && growRingEdge(mol, ctx, bi, visible);
      if (grown) rows.push(grown);
      else skipped.push({bond: bi, reason: 'ring bond'});
      return;
    }
    const {i: moving, atoms} = ends[0], anchor = b.atoms[0] === moving ? b.atoms[1] : b.atoms[0];
    const from = mol.atoms[anchor].location, to = mol.atoms[moving].location, length = Math.hypot(to[0] - from[0], to[1] - from[1]);
    const grow = target == null ? (LINE_SHOW - visible) / L : target - length;
    if (grow <= 0) return;
    const ux = (to[0] - from[0]) / length, uy = (to[1] - from[1]) / length;
    for (const j of atoms) { const q = mol.atoms[j].location; mol.atoms[j].location = [q[0] + ux * grow, q[1] + uy * grow, ...q.slice(2)]; }
    rows.push({bond: bi, moving, named: moving === asked, branch: atoms, moved_px: grow * L, length_before_px: length * L, length_px: (length + grow) * L,
      visible_before_px: visible, visible_px: visible + grow * L, target_px: LINE_SHOW});
  });
  return {target_px: LINE_SHOW, rows, skipped, ms: now() - t0};
}

// A local curved arrow (a bond's electrons onto one of its own atoms, or an atom's pair into one of its own bonds) with
// too little room is given some on request (opts.stretchArrows {ids, ratio, ratios}): its bond grows to ratios[id], else
// `ratio`, standard bond lengths, the smaller side moving out along the bond.  The bonds of a numbered atom crowded by
// its neighbours (opts.stretchAt {refs, ratio, ratios}, ratios by ref) grow too, the numbered atom staying, to leave its
// number and marks a seat; and bonds asked to give crowded labels and marks room (opts.stretchBonds [{a, b, move, ratio}]
// by atom ref) grow with the side of `move`.  Each bond grows once, to the longest length asked of it (at most
// R.STRETCH_CAP) that it can take: longer than it is, the asked side moving out (a ring bond keeps its length).  The
// order of the requests does not matter; equal lengths go to an arrow, a number, then room, then by name.
// Reported as stretched for the arrow's id, 'number' or 'room'.
function localBondOf(r: CurvedReq): [number, number] | null {
  if (r.src.kind === 'bond' && r.snk.kind === 'atom' && r.src.atoms.includes(r.snk.atoms[0])) return [r.src.atoms[0], r.src.atoms[1]];
  if (r.src.kind === 'atom' && r.snk.kind === 'bond' && r.snk.atoms.includes(r.src.atoms[0])) return [r.snk.atoms[0], r.snk.atoms[1]];
  return null;
}
function stretchArrowBonds(mol: any, job: any) {
  const o = job.options ?? {}, refs: string[] = job.refs ?? [], arrows = o.stretchArrows ?? {}, at = o.stretchAt ?? {}, rows: any[] = [];
  const ratioOf = (v: any) => Math.min(R.STRETCH_CAP, Math.max(1, Number(v) || 1));
  const bondOf = (i: number, j: number) => (i < 0 || j < 0 ? -1 : mol.bonds.findIndex((b: any) => b.type !== HBOND && b.atoms.includes(i) && b.atoms.includes(j)));
  type Ask = {bond: number; moving: number; atoms: number[]; ratio: number; why: string; rank: number};
  const asks: Ask[] = [];
  const ask = (bi: number, moving: number, ratio: number, why: string, rank: number) => {
    const b = mol.bonds[bi], anchor = b.atoms[0] === moving ? b.atoms[1] : b.atoms[0], atoms = branchSide(mol, moving, anchor, bi);
    const from = mol.atoms[anchor].location, to = mol.atoms[moving].location, length = Math.hypot(to[0] - from[0], to[1] - from[1]);
    if (atoms && length > 1e-9 && ratio - length > 1e-6) asks.push({bond: bi, moving, atoms, ratio, why, rank});   // locations are in standard bond lengths
  };
  const arrowIds = new Set<string>([...(arrows.ids ?? []), ...Object.keys(arrows.ratios ?? {})]);
  for (const r of (job.curved ?? []) as CurvedReq[]) {
    const pair = arrowIds.has(r.id) ? localBondOf(r) : null, bi = pair ? bondOf(pair[0], pair[1]) : -1;
    if (bi < 0) continue;
    const b = mol.bonds[bi];
    const ends = b.atoms.map((i: number) => ({i, atoms: branchSide(mol, i, b.atoms[0] === i ? b.atoms[1] : b.atoms[0], bi)}))
      .filter((c: any) => c.atoms).sort((p: any, q: any) => p.atoms.length - q.atoms.length);
    const ratio = Object.hasOwn(arrows.ratios ?? {}, r.id) ? arrows.ratios[r.id] : arrows.ratio;
    if (ends.length) ask(bi, ends[0].i, ratioOf(ratio), r.id, 0);
  }
  for (const ref of new Set<string>([...(at.refs ?? []), ...Object.keys(at.ratios ?? {})])) {
    const i = refs.indexOf(ref);
    if (i >= 0) mol.bonds.forEach((b: any, bi: number) => {
      if (b.type !== HBOND && b.atoms.includes(i)) ask(bi, b.atoms[0] === i ? b.atoms[1] : b.atoms[0], ratioOf(at.ratios?.[ref] ?? at.ratio), ref, 1);
    });
  }
  for (const sb of (o.stretchBonds ?? []) as any[]) {
    const ia = refs.indexOf(sb.a), ib = refs.indexOf(sb.b), im = refs.indexOf(sb.move), bi = bondOf(ia, ib);
    if (bi >= 0 && (im === ia || im === ib)) ask(bi, im, ratioOf(sb.ratio), `${sb.a}-${sb.b}-${sb.move}`, 2);
  }
  const best = new Map<number, Ask>();
  const before = (x: Ask, y: Ask) => (Math.abs(x.ratio - y.ratio) > 1e-9 ? x.ratio > y.ratio : x.rank !== y.rank ? x.rank < y.rank : x.why !== y.why ? x.why < y.why : x.moving < y.moving);
  for (const x of asks) { const y = best.get(x.bond); if (!y || before(x, y)) best.set(x.bond, x); }
  // a branch moves rigidly and holds no other bond's end alone, so the bonds grow independently
  for (const x of [...best.values()].sort((p, q) => p.bond - q.bond)) {
    const b = mol.bonds[x.bond], anchor = b.atoms[0] === x.moving ? b.atoms[1] : b.atoms[0];
    const from = mol.atoms[anchor].location, to = mol.atoms[x.moving].location, length = Math.hypot(to[0] - from[0], to[1] - from[1]);
    const grow = x.ratio - length, ux = (to[0] - from[0]) / length, uy = (to[1] - from[1]) / length;
    for (const j of x.atoms) { const q = mol.atoms[j].location; mol.atoms[j].location = [q[0] + ux * grow, q[1] + uy * grow, ...q.slice(2)]; }
    rows.push({bond: x.bond, arrow: x.rank === 0 ? x.why : x.rank === 1 ? 'number' : 'room', ratio: x.ratio});
  }
  return rows;
}

// ---------------------------------------------------------------- 2. circled charges ---------
// Octet puts a circled charge up and to the right of its atom when that is clear of the atom's own bonds, else in the
// widest gap; it does not look at other atoms, arrows or text. Here every circled single charge without a set angle
// takes the first open seat of eight (upper right, upper left, lower right, lower left, right, left, above, below),
// clear of other ink and of where its curved arrows go; when none is open, the one of 24 directions with the most
// room.  The same atom in several panels takes one seat where that fits in every panel.
function placeCharges(mol: any, ctx: Ctx, job: any, only?: number): {rows: any[]; ms: number; seats?: {angle: number; cost: number}[]} {
  // only: list the open seats of that atom's ring (best first) without moving it, for seatWithNumbers
  const {f, measure, ratio} = ctx, t0 = now(), fixed = new Set<number>(job.fixedChargeAngles ?? []);
  const todo: number[] = mol.atoms.map((_: any, i: number) => i).filter((i: number) => mol.atoms[i].circled && Math.abs(mol.atoms[i].charge ?? 0) === 1 && !fixed.has(i)
    && (only === undefined || i === only));
  if (!todo.length) return {rows: [], ms: now() - t0, seats: []};
  const base = render(mol, f, measure, L), px = atomPxOf(mol), hw = f.line / 2;
  // the shared ink: everything drawn but the rings being placed now (letters and captions are measured below, leaving
  // out each ring's own letters, which Octet already seats it clear of)
  const ink = inkOf(mol, ctx, job, base), placing = new Set<number>(todo);
  const capBoxes: Box[] = ink.filter((x) => x.kind === 'caption').map((x) => x.box!);
  const pcs = piecesOf(mol, base, ctx);
  const all: Box[] = [...pcs.flat().map((p) => p.box), ...capBoxes];
  const bb = union([...px.map((p) => [p[0], p[1], p[0], p[1]] as Box), ...all]) ?? [0, 0, 1, 1];
  const field = inkField(ink, pad(bb, 2 * L), (x) => x.poly !== undefined && !(x.kind === 'mark' && x.key === 'charge' && placing.has(x.atoms[0])));
  // the field reads whole pixels; the lines of the atom's own bonds, which the ring sits beside, are measured on their
  // outlines, as check_rules.py measures the saved drawing
  const cls = classify(mol, base, ctx), owners = polygonOwners(mol, base, cls);
  const ownLines = (i: number): Pt[][] => base.polygons.filter((_: any, k: number) => cls[k] === 'bond' && owners[k] >= 0 && mol.bonds[owners[k]].atoms.includes(i));
  const lineGap = (c: Pt, polys: Pt[][]) => {
    let m = Infinity;
    for (const poly of polys) {
      if (inPoly(c, poly)) return 0;
      poly.forEach((v, k) => { m = Math.min(m, segDist(c, v, poly[(k + 1) % poly.length])); });
    }
    return m;
  };
  const angles = Array.from({length: 24}, (_, k) => k * 15);
  if (job.options?.repairCharges) for (let a = 1.25; a < 360; a += 1.25) if (a % 15) angles.push(a);
  const centers = new Map<number, (Pt | null)[]>(todo.map((i) => [i, angles.map(() => null)]));
  const saved = new Map<number, any>(todo.map((i) => [i, mol.atoms[i].angles]));
  angles.forEach((deg, k) => {
    for (const i of todo) mol.atoms[i].angles = {...(saved.get(i) ?? {}), charge: deg};
    const dk = render(mol, f, measure, L);
    for (const e of dk.electrons) if (e.key === 'charge' && centers.has(e.atom)) centers.get(e.atom)![k] = e.at;
  });
  for (const i of todo) { if (saved.get(i)) mol.atoms[i].angles = saved.get(i); else delete mol.atoms[i].angles; }
  // where the curved arrows at each atom go: from an atom end toward the other end; around the middle of a bond end;
  // along the line between the two ends
  const endPoint = (e: End): Pt => (e.kind === 'atom' ? px[e.atoms[0]] : [(px[e.atoms[0]][0] + px[e.atoms[1]][0]) / 2, (px[e.atoms[0]][1] + px[e.atoms[1]][1]) / 2]);
  const corridors = new Map<number, number[]>(), bondMids = new Map<number, Pt[]>(), chords = new Map<number, [Pt, Pt][]>();
  const add = <T,>(m: Map<number, T[]>, i: number, v: T) => { if (!m.has(i)) m.set(i, []); m.get(i)!.push(v); };
  for (const r of (job.curved ?? []) as CurvedReq[]) {
    for (const [me, them] of [[r.src, r.snk], [r.snk, r.src]] as [End, End][]) {
      if (me.kind === 'atom') add(corridors, me.atoms[0], pageDeg(px[me.atoms[0]], endPoint(them)));
      else for (const i of me.atoms) add(bondMids, i, endPoint(me));
    }
    for (const i of new Set([...r.src.atoms, ...r.snk.atoms])) add(chords, i, [endPoint(r.src), endPoint(r.snk)] as [Pt, Pt]);
  }
  const nbrDirs = (i: number) => mol.bonds.filter((b: any) => b.atoms.includes(i) && !b.atoms.some((j: number) => mol.atoms[j].hidden)).map((b: any) => pageDeg(px[i], px[b.atoms[0] === i ? b.atoms[1] : b.atoms[0]]));
  const chosen = new Map<number, Pt>();
  const reacting = new Set<number>((job.curved ?? []).filter((r: CurvedReq) => r.electrons !== 1 && r.src.kind === 'atom').map((r: CurvedReq) => r.src.atoms[0]));
  // the letters and bonds of every other molecule, apart from the atom's hydrogen-bond partners: check_rules.py
  // species_gap keeps half a bond of white between two molecules, whether or not a curved arrow joins them
  const speciesOf = (j: number) => String(job.refs?.[j] ?? '').replace(/:[^:]*$/, '');
  const partnersOf = (i: number) => new Set<number>(mol.bonds.filter((b: any) => b.type === HBOND && b.atoms.includes(i)).map((b: any) => b.atoms[0] === i ? b.atoms[1] : b.atoms[0]));
  const foreignRoom = (i: number, c: Pt, Rout: number) => {
    const mine = speciesOf(i), partners = partnersOf(i);
    let room = Infinity;
    if (!mine) return room;
    const other = (j: number) => j !== i && !partners.has(j) && !!speciesOf(j) && speciesOf(j) !== mine;
    pcs.forEach((list, j) => { if (other(j)) for (const p of list) room = Math.min(room, boxDist(c, p.box) - Rout); });
    for (const b of mol.bonds) if (b.type !== HBOND && other(b.atoms[0]) && other(b.atoms[1]) && !b.atoms.some((j: number) => mol.atoms[j].hidden))
      room = Math.min(room, segDist(c, px[b.atoms[0]], px[b.atoms[1]]) - Rout - hw);
    // the other molecules' lone-pair dots, which species_gap measures too
    for (const e of base.electrons) if (e.key?.startsWith('pair') && other(e.atom))
      room = Math.min(room, dist(c, e.at) - Rout - 0.28 * f.size * ratio(mol.atoms[e.atom]));
    return room;
  };
  const cost = (i: number, k: number) => {
    const c = centers.get(i)![k];
    if (!c) return {total: 1e9, clear: -1e3, ownership: 1e6};
    const z = f.size * ratio(mol.atoms[i]), Rout = 0.34 * z + hw;
    let clear = field.at(c) - Rout;
    if (clear < 10) clear = Math.min(clear, lineGap(c, ownLines(i)) - Rout);
    // Octet already seats the ring just clear of its own label's outline; measure the room to everything else
    pcs.forEach((list, j) => { if (j !== i) for (const p of list) clear = Math.min(clear, boxDist(c, p.box) - Rout); });
    for (const b of capBoxes) clear = Math.min(clear, boxDist(c, b) - Rout);
    for (const e of base.electrons) if (e.key?.startsWith('pair')) clear = Math.min(clear, dist(c, e.at) - Rout - 0.28 * f.size * ratio(mol.atoms[e.atom]));
    for (const [j, q] of chosen) if (j !== i) clear = Math.min(clear, dist(c, q) - 2 * Rout);
    const th = pageDeg(px[i], c), dirs = nbrDirs(i);
    const sep = dirs.length ? Math.min(...dirs.map((b: number) => angDiff(th, b))) : 180;
    const corr = (corridors.get(i) ?? []).reduce((s, a) => s + Math.max(0, 75 - angDiff(th, a)) * 3, 0)
      + (bondMids.get(i) ?? []).reduce((s, m) => s + Math.max(0, 0.75 * L - dist(c, m)) * (60 / L), 0)
      + (chords.get(i) ?? []).reduce((s, [p, q]) => s + Math.max(0, 0.35 * L - segDist(c, p, q)) * (80 / L), 0);
    const near = (dist(c, px[i]) / z) * 30;
    let ownership = 0;
    {
      const pg = (b: Box) => {
        const dx = Math.max(b[0] - c[0], 0, c[0] - b[2]), dy = Math.max(b[1] - c[1], 0, c[1] - b[3]);
        return dx || dy ? Math.hypot(dx, dy) : -Math.min(c[0] - b[0], b[2] - c[0], c[1] - b[1], b[3] - c[1]);
      };
      const gap = (j: number) => pcs[j].length ? Math.min(...pcs[j].map((p) => pg(p.ink))) - Rout : dist(c, px[j]) - Rout;
      // other atoms, and the captions (residue names) that check_rules.det_charge_own_atom measures too
      const own = gap(i), other = Math.min(...px.map((_, j) => j === i ? Infinity : gap(j)), ...capBoxes.map((b) => pg(b) - Rout));
      const symbols = pcs[i].filter((p) => !p.sign && p.text === mol.atoms[i].label);
      const symbol = symbols.length ? symbols.reduce((a, b) => boxDist(px[i], a.ink) < boxDist(px[i], b.ink) ? a : b).ink : null;
      // Match the saved-drawing check's whole hydrogen tail, not just its separate glyphs.
      const box: Box | null = base.label[i], tail: Box | null = !box || !symbol ? null
        : box[2] - symbol[2] > 2 * ctx.pt ? [symbol[2], box[1], box[2], box[3]]
        : symbol[0] - box[0] > 2 * ctx.pt ? [box[0], box[1], symbol[0], box[3]] : null;
      // hydrogens stacked above or below the symbol (H2 over N): a sign nearer to them than to the symbol reads as theirs
      const stacked = !symbol ? [] : pcs[i].filter((p) => !p.sign && p.ink !== symbol && p.ink[0] < symbol[2] && p.ink[2] > symbol[0] && (p.ink[3] <= symbol[1] + 1 || p.ink[1] >= symbol[3] - 1));
      if (other < own + 0.05 * ctx.pt || (symbol && (pg(symbol) - Rout > 2.95 * ctx.pt
          || (tail && pg(tail) < pg(symbol) + 0.05 * ctx.pt) || stacked.some((p) => pg(p.ink) < pg(symbol) + 0.05 * ctx.pt)))) ownership = 1e6;
      // the ring may reach into the empty corner of its own label box only as far as the checks allow
      if (pcs[i].some((p) => !p.sign && pg(p.box) - Rout < -(R.CIRCLE_OWN_OVERLAP_PT - 0.05) * ctx.pt)) ownership = 1e6;
    }
    const foreign = foreignRoom(i, c, Rout), crowded = Math.max(0, R.SPECIES_GAP_BONDS * L - foreign);
    // another atom's ring within one ring's width: the two read as one pair of signs (the ⊕⊖ of N and C2'')
    let ringGap = Infinity;
    for (const e of base.electrons) if (e.key === 'charge' && e.atom !== i && !placing.has(e.atom) && mol.atoms[e.atom].circled)
      ringGap = Math.min(ringGap, dist(c, e.at) - Rout - (0.34 * f.size * ratio(mol.atoms[e.atom]) + hw));
    for (const [j, q] of chosen) if (j !== i) ringGap = Math.min(ringGap, dist(c, q) - 2 * Rout);
    const ringNear = ringGap < 2 * Rout;
    // the room to other atoms' letters and to bonds that do not end at this atom (check_rules LETTER_CLEAR_PT)
    let room = Infinity;
    pcs.forEach((list, j) => { if (j !== i) for (const p of list) room = Math.min(room, boxDist(c, p.box) - Rout); });
    for (const b of mol.bonds) if (b.type !== HBOND && !b.atoms.includes(i)) room = Math.min(room, segDist(c, px[b.atoms[0]], px[b.atoms[1]]) - Rout - hw);
    const total = ownership + (sep < R.CHARGE_OPEN_DEG + 1 ? 1e6 : 0) + (ringNear ? 500 : 0) + (clear < 2 ? 1000 + (2 - clear) * 200 : 0) + (clear < 10 ? (10 - clear) ** 2 * 0.8 : 0) + (room < R.LETTER_CLEAR_PT * ctx.pt ? 1000 * ((R.LETTER_CLEAR_PT * ctx.pt - room) / (R.LETTER_CLEAR_PT * ctx.pt)) ** 2 : 0) + Math.max(0, 50 - sep) * 2 + corr + near + 0.03 * angDiff(th, 45)
      + crowded * 20;
    return {total, clear, th, ownership, sep, corr, crowded, ringNear, room};
  };
  // A diagonal between adjacent ligands may be open but too close to the other bond.
  const radial = terminalLigands(mol);
  // the same atom in several panels (job.sameAtom) is placed together
  const groups: number[][] = [];
  const inGroup = new Set<number>();
  for (const g of (job.sameAtom ?? []) as number[][]) { const m = g.filter((i) => centers.has(i)); if (m.length > 1) { groups.push(m); m.forEach((i) => inGroup.add(i)); } }
  for (const i of todo) if (!inGroup.has(i)) groups.push([i]);
  const rows: any[] = [];
  // check_rules.py CHARGE_CLEAR_PT (0.5 pt) with 0.1 pt to spare: the saved drawing measures the ink a little apart from
  // this page's field
  const minClear = Math.max(job.options?.repairCharges ? 4 : 0, (R.CHARGE_CLEAR_PT + 0.1) * ctx.pt);
  if (only !== undefined) {
    // the seats that keep the ring's rules (one ring's width from another atom's ring included)
    const seats = angles.map((deg, k) => ({k, deg, c: cost(only, k), at: centers.get(only)![k]}))
      .filter(({c, at}) => at && c.clear >= minClear && !c.ownership && (c.sep ?? 0) >= 26 && !c.ringNear && c.total < 1000)
      .sort((a, b) => a.c.total - b.c.total).map(({deg, c}) => ({angle: deg, cost: c.total}));
    return {rows: [], ms: now() - t0, seats};
  }
  for (const g of groups) {
    let bestK = -1, best = Infinity;
    // with no open seat, the seat that leaves the most of half a bond to the other molecules (species_gap), then the
    // cheapest
    angles.forEach((_, k) => { const cs = g.map((i) => cost(i, k)); if (cs.some((c) => c.clear < minClear || c.ownership || (c.sep ?? 0) < 26 || c.ringNear)) return; const s = cs.reduce((t, c) => t + c.total + 1e4 * c.crowded, 0); if (s < best) { best = s; bestK = k; } });
    // the first open seat, diagonals first: upper right, upper left, lower right, lower left, then right, left, above,
    // below; other directions only when none is open
    const diagonals = [45, 135, 315, 225, 0, 180, 90, 270].map((a) => angles.indexOf(a));
    const open = (i: number, k: number) => { const c = cost(i, k); return (!radial.has(i) || (c.room ?? 0) >= R.LETTER_CLEAR_PT * ctx.pt) && c.clear >= minClear && !c.ownership && (c.sep ?? 0) >= 35 && !c.corr && !c.crowded && !c.ringNear; };
    const shared = diagonals.find((k) => g.every((i) => open(i, k)));
    const cheapest = (i: number) => { let kk = 0, bv = Infinity; angles.forEach((_, k) => { const c = cost(i, k).total; if (c < bv) { bv = c; kk = k; } }); return kk; };
    for (const i of g) {
      const k = shared ?? diagonals.find((d) => open(i, d)) ?? (bestK >= 0 ? bestK : cheapest(i)), c = cost(i, k);
      mol.atoms[i].angles = {...(mol.atoms[i].angles ?? {}), charge: angles[k]};
      chosen.set(i, centers.get(i)![k]!);
      const squeezed = squeezedBy(mol, ctx, pcs, i, centers.get(i)![k]!);
      rows.push({atom: i, angle_deg: angles[k], together: g.length > 1 && bestK >= 0, clearance_px: r2(c.clear), cost: r2(c.total), squeezed});
    }
  }
  return {rows, ms: now() - t0};
}

// The marks of one atom are seated one after another (pairs, then the ring, then the number), each taking its own best
// seat, so the number can be left without one.  For an atom whose number has no seat that keeps every rule (the dry
// number search), the open seats of the rings that crowd it (its own and its bonded neighbours', when they may move) are
// tried best first with the number searched again each time; the first seats that keep every rule (all numbers too)
// are kept.  When none do, the rings stay, the first layout lengthens a bond (draw_figure.py _room_round, up to
// R.STRETCH_CAP) and releases the rings at its ends, and they are seated again together with the number.
function seatWithNumbers(mol: any, ctx: Ctx, job: any) {
  const t0 = now(), rows: any[] = [];
  if (!(job.numbers ?? []).length) return {ms: 0, rows};
  const fixed = new Set<number>(job.fixedChargeAngles ?? []);
  const movable = (j: number) => mol.atoms[j].circled && Math.abs(mol.atoms[j].charge ?? 0) === 1 && !fixed.has(j);
  let stuck = placeNumbers(mol, ctx, job, [], true).stuck ?? [];
  rows.push({stuck: [...stuck]});
  // If even the fine grid without charges or other numbers has no legal
  // seat, moving a charge cannot help. Do not rerun the entire figure for it.
  const blocked = stuck.length ? new Set(placeNumbers(mol, ctx, job, [], true, new Set(stuck)).stuck) : new Set<number>();
  for (const i of [...stuck]) {
    if (blocked.has(i)) continue;
    if (!stuck.includes(i)) continue;
    // the rings that can crowd the number's seats: the atom's own and those of the atoms bonded to it
    const near = [i, ...mol.bonds.filter((b: any) => b.type !== HBOND && b.atoms.includes(i)).map((b: any) => (b.atoms[0] === i ? b.atoms[1] : b.atoms[0]))].filter(movable);
    let kept: any = null;
    for (const j of near) {
      const a = mol.atoms[j], was = a.angles ? {...a.angles} : undefined;
      const seats = (placeCharges(mol, ctx, job, j).seats ?? []).filter((x) => x.angle !== was?.charge).slice(0, 12);
      for (const seat of seats) {
        a.angles = {...(was ?? {}), charge: seat.angle};
        const now_ = placeNumbers(mol, ctx, job, [], true).stuck ?? [];
        if (!now_.includes(i) && now_.length < stuck.length) { kept = {ring: j, angle: seat.angle}; stuck = now_; break; }
      }
      if (kept) break;
      if (was) a.angles = was; else delete a.angles;
    }
    rows.push({atom: i, rings: near, kept});
  }
  return {ms: now() - t0, rows};
}

// bonded labels whose letters come within 2.95 pt of the ring's distance to its own letters: the ring at `at` reads as
// squeezed between the two (the O- of Zn-OH beside the Zn)
function squeezedBy(mol: any, ctx: Ctx, pcs: any[][], i: number, at: Pt): number[] {
  const Rout = 0.34 * ctx.f.size * ctx.ratio(mol.atoms[i]) + ctx.f.line / 2;
  const glyph = (j: number) => Math.min(Infinity, ...pcs[j].filter((p: any) => !p.sign).map((p: any) => boxDist(at, p.ink))) - Rout;
  return mol.bonds.filter((b: any) => b.type !== HBOND && b.atoms.includes(i)).map((b: any) => b.atoms[0] === i ? b.atoms[1] : b.atoms[0])
    .filter((j: number) => pcs[j].length && glyph(j) - glyph(i) < 2.95 * ctx.pt);
}

// the same test for rings whose angle is fixed (kept by a retry), which placeCharges leaves where they are
function squeezedFixed(mol: any, ctx: Ctx, job: any) {
  const fixed = new Set<number>(job.fixedChargeAngles ?? []);
  if (!mol.atoms.some((a: any, i: number) => fixed.has(i) && a.circled && Math.abs(a.charge ?? 0) === 1)) return [];
  const d = render(mol, ctx.f, ctx.measure, L), pcs = piecesOf(mol, d, ctx);
  return d.electrons.filter((e: any) => e.key === 'charge' && fixed.has(e.atom) && mol.atoms[e.atom].circled && Math.abs(mol.atoms[e.atom].charge ?? 0) === 1)
    .map((e: any) => ({atom: e.atom, squeezed: squeezedBy(mol, ctx, pcs, e.atom, e.at)}));
}

// The reacting pair faces the arrow target where the atom's bonds and label leave room.
// Octet's per-mark angles keep this position in both native and CDXML saves.
// Directions from atom i along the bonds whose electrons a local curved arrow moves onto i: its hook sits there.  Only
// in a retry after two arrows touched (options.hookSeats): which side a hook bulges to is known only once drawn.
function hookDirs(mol: any, job: any, i: number, px: Pt[]): number[] {
  if (!job.options?.hookSeats) return [];
  return ((job.curved ?? []) as CurvedReq[]).filter((r) => r.snk.kind === 'atom' && r.snk.atoms[0] === i && r.src.kind === 'bond'
    && r.src.atoms.includes(i)).map((r) => pageDeg(px[i], px[r.src.atoms[0] === i ? r.src.atoms[1] : r.src.atoms[0]]));
}
// The two points in the CDXML symbol must be the ones tested during placement.
function pairDots(atom: Pt, center: Pt, size: number): Pt[] {
  const dx = center[0] - atom[0], dy = center[1] - atom[1], len = Math.hypot(dx, dy) || 1;
  return [1, -1].map(s => [center[0] - s * dy / len * .19 * size, center[1] + s * dx / len * .19 * size] as Pt);
}
function pairInRange(atom: Pt, dots: Pt[]): boolean {
  // Octet reads a free CDXML lone pair only within one bond length of its atom.
  return dots.every(dot => dist(dot, atom) < L);
}
function placeLonePairs(mol: any, ctx: Ctx, job: any) {
  const px = atomPxOf(mol), {f, measure} = ctx;
  // the shared ink that no pair angle changes (captions, straight arrows, shapes); the structure's own ink is taken from
  // each candidate drawing below
  let fixedInk: Ink[] | null = null;
  const sources = new Map<number, End>();
  for (const r of (job.curved ?? []) as CurvedReq[]) if (r.electrons !== 1 && r.src.kind === 'atom' && mol.atoms[r.src.atoms[0]].pairs)
    sources.set(r.src.atoms[0], r.snk);
  for (let i = 0; i < mol.atoms.length; i++) {
    const count = Math.min(4, mol.atoms[i].pairs ?? 0);
    if (!count) continue;
    const saved = {...(mol.atoms[i].angles ?? {})}, used: number[] = [];
    const end = sources.get(i), target: Pt | null = !end ? null : end.kind === 'atom' ? px[end.atoms[0]]
      : [(px[end.atoms[0]][0] + px[end.atoms[1]][0]) / 2, (px[end.atoms[0]][1] + px[end.atoms[1]][1]) / 2];
    const want = target ? pageDeg(px[i], target) : 90, narrow = narrowSide(mol, px, i, end);
    for (let pairIndex = 0; pairIndex < count; pairIndex++) {
      const key = `pair${pairIndex}`;
      mol.atoms[i].pairs = pairIndex + 1;  // later pairs must not occupy unassigned seats
      // A count written with the H (the 2 of H2N, H2O) is no atom, but a pair beside it stands near the H: it blocks
      // its seats first.  When that leaves no clear seat (the pair would go left of the H, where it reads as the H's),
      // the seats are weighed again with the count left out.
      // A reacting pair seats again with the count left out also when the count leaves it more than 45 degrees off what
      // it attacks: an open axial seat nearer the target (below the O of H2O) is taken.  settle.py lays the molecules out
      // for that seat (_pairs_short), and check_rules.py lone_pair_geometry reads no count.  Within 45 degrees the seat
      // stays, and with it the arrow's route.
      const reacting = pairIndex === 0 && target;
      // Test both dot disks against actual bond outlines. A sub-pixel
      // clearance can look clear in the sampled field but fail in the SVG.
      const z = f.size * ctx.ratio(mol.atoms[i]), dotRadius = .09 * z;
      const need = dotRadius + R.CHARGE_CLEAR_PT * ctx.pt;
      let bondGap: ReturnType<typeof partnerGap> | undefined;
      let angle = 90, digit = false, firstClear = -Infinity;
      for (const countBlocks of [true, false]) {
      let best = Infinity, bestClear = -Infinity, axialClear = false, pick = 90, pickOpen = false;
      let cramped = false;
      // Keep the original quadrant of the arrow tail if it has room nearby.
      for (const deg of pairDirections()) {
        const fine = deg % 45 !== 0;
        if (used.includes(deg) || (!fine && deg % 90 && axialClear)) continue;
        mol.atoms[i].angles = {...saved, ...Object.fromEntries(used.map((a, k) => [`pair${k}`, a])), [key]: deg};
        const d = render(mol, f, measure, L), pair = d.electrons.find((e: any) => e.atom === i && e.key === key);
        if (!pair) continue;
        const dots = pairDots(px[i], pair.at, z);
        if (!pairInRange(px[i], dots)) continue;
        const own = (poly: number[][]) => dots.some((dot) => poly.every(([x, y]) => dist([x, y], dot) <= dotRadius + .1));
        const movableCharges = d.electrons.filter((e: any) => e.key === 'charge' && mol.atoms[e.atom].circled && !(job.fixedChargeAngles ?? []).includes(e.atom));
        if (!bondGap) {
          const shapes = inkOf(mol, ctx, job, d, {fixed: fixedInk ?? undefined});
          fixedInk ??= shapes.filter((x) => ['caption', 'arrow', 'shape'].includes(x.kind));
          bondGap = partnerGap(shapes.filter(x => x.kind === 'bond' || x.kind === 'hbond').map(x => x.poly as Pt[]), need);
        }
        const short = need - bondGap(dots.map(dot => [dot]));
        const ink = [...d.polygons.filter((poly: number[][]) => !own(poly) && !movableCharges.some((e: any) =>
          poly.every(([x, y]) => dist([x, y], e.at) <= .34 * f.size * ctx.ratio(mol.atoms[e.atom]) + f.line / 2 + .6))), ...fixedInk.filter((x) => x.poly).map((x) => x.poly!)];
        const field = new Field(pad(union(dots.map((p) => [p[0], p[1], p[0], p[1]] as Box))!, 12), {polys: ink, boxes: fixedInk.filter((x) => x.box).map((x) => x.box!)});
        let clear = Math.min(...dots.map((dot) => field.at(dot) - dotRadius));
        const pcs = piecesOf(mol, d, ctx);
        pcs.forEach((list, j) => { if (j !== i) for (const p of list) for (const dot of dots) clear = Math.min(clear, boxDist(dot, p.box) - dotRadius); });
        // A seat past the H of the atom's own label (left of H2N) reads as the H's pair: blocked.
        const symbol = ownSymbol(mol, pcs, px, i);
        // A candidate on the far side of H cannot represent the heavy atom's
        // pair, even if all directions toward the target are crowded.
        const element = pcs[i].find(p => p.box === symbol);
        if (element && element.text !== 'H') {
          const gap = Math.min(...dots.map(dot => boxDist(dot, element.ink)));
          if (pcs[i].some(p => p.text === 'H' && dots.some(dot => boxDist(dot, p.ink) <= gap))) continue;
        }
        if (symbol && Math.min(...dots.map((dot) => boxDist(dot, symbol))) > .5 * z) clear = Math.min(clear, 0);
        // A pair reads as the pair of the nearest letter (the radical rule, and Octet's CDXML reader gives a free pair to
        // the nearest atom): its dots must stand nearer their own symbol (the point of a bare vertex) than any other
        // atom and than the other pieces of the atom's own label (the H of NH below the N).
        const ownGap = Math.min(...dots.map((dot) => symbol ? boxDist(dot, symbol) : dist(dot, px[i])));
        let otherGap = Infinity;
        for (const q of pcs[i] ?? []) if (!q.sign && q.box !== symbol && !q.text.includes('•')) {
          const count = /^\d+$/.test(q.text);
          digit ||= count;
          if (countBlocks || !count) for (const dot of dots) otherGap = Math.min(otherGap, boxDist(dot, q.box));
        }
        px.forEach((q, j) => { if (j !== i && !mol.atoms[j].hidden) { const b = ownSymbol(mol, pcs, px, j); for (const dot of dots) otherGap = Math.min(otherGap, b ? boxDist(dot, b) : dist(dot, q)); } });
        if (ownGap >= otherGap) clear = Math.min(clear, 0);
        // the drawn bonds (an H folded into the label is not drawn and takes no seat)
        const bondDirs = mol.bonds.filter((b: any) => b.type !== HBOND && b.atoms.includes(i) && !b.atoms.some((j: number) => mol.atoms[j].hidden))
          .map((b: any) => pageDeg(px[i], px[b.atoms[0] === i ? b.atoms[1] : b.atoms[0]]));
        // hydrogen-bond lines leaving the atom are ink lines like its bonds: a pair keeps the same 35 degrees off them
        // (the dots and the pair, or the pair's arrow and the line, would touch), except a reacting pair's own hydrogen
        // bond to what it attacks (the arrow runs along it)
        const lineDirs = [...bondDirs, ...mol.bonds.filter((b: any) => b.type === HBOND && b.atoms.includes(i)
          && !(pairIndex === 0 && end && end.atoms.includes(b.atoms[0] === i ? b.atoms[1] : b.atoms[0])))
          .map((b: any) => pageDeg(px[i], px[b.atoms[0] === i ? b.atoms[1] : b.atoms[0]]))];
        const sep = Math.min(180, ...lineDirs.map((b: number) => angDiff(deg, b)));
        // a reacting pair takes no seat facing away (more than 90 degrees) from what it attacks
        // ... nor a seat with one of the atom's own bonds between it and what it attacks (the arrow would have to cross
        // or go round that bond)
        const across = bondDirs.some((b: number) => angDiff(deg, b) + angDiff(b, want) <= angDiff(deg, want) + .5 && angDiff(deg, b) > .5 && angDiff(b, want) > .5);
        const away = pairIndex === 0 && target && (angDiff(deg, want) > 90 || across);
        if (!(deg % 90) && clear >= 1 && sep >= 35 && !away) axialClear = true;
        // Prefer axial seats; diagonal seats are allowed only when every axial seat is blocked.
        // The explicit pair identifies its atom; a nearby bare vertex is not an electron source.
        // a reacting pair keeps off the side where a local arrow's hook comes onto the same atom (the two would touch)
        const hooked = pairIndex === 0 && target && hookDirs(mol, job, i, px).some((h: number) => angDiff(deg, h) < 70) ? 100 : 0;
        const score = Math.max(0, 1 - clear) * 1000 + Math.max(0, 35 - sep) * 30 + (deg % 90 ? 180 : 0) + (away ? 1000 : 0) + hooked
          + (pairIndex === 0 && target ? angDiff(deg, want) + narrow(deg) : -sep * 0.2);
        if (fine && (short > 0 || clear <= 0 || away)) continue;
        if ((fine && cramped) || score < best) {
          best = score; pick = deg; bestClear = clear; cramped = short > 0;
          pickOpen = !cramped && !(deg % 90) && clear >= 1 && sep >= 35 && !away && !hooked;
        }
      }
      function* pairDirections() {
        yield* [90, 270, 0, 180, 45, 135, 225, 315];
        const start = pick;
        for (let delta = 5; cramped && delta < 45; delta += 5) {
          yield (start + delta) % 360;
          yield (start - delta + 360) % 360;
        }
      }
      if (countBlocks) { angle = pick; firstClear = bestClear; }
      else if (firstClear < 1 || (pickOpen && angDiff(angle, want) > 45 && angDiff(pick, want) < angDiff(angle, want))) angle = pick;
      if (!digit || (firstClear >= 1 && !reacting)) break;
      }
      used.push(angle);
    }
    mol.atoms[i].pairs = count;
    mol.atoms[i].angles = {...saved, ...Object.fromEntries(used.map((a, k) => [`pair${k}`, a]))};
  }
}

// ---------------------------------------------------------------- 3. curved arrows ---------
// IUPAC chemical features use Octet's native marks, hidden H, multicenter atoms and captions.
function chemicalAnnotations(mol: any): Record<string, any> {
  return Object.assign({}, ...(mol.annotations ?? []).filter((a: any) => a.keyword === 'figure-chemistry').map((a: any) => JSON.parse(a.content)));
}
function radicalIonDisplay(mol: any) {
  if (!mol.atoms.some((a: any) => a.radical === 1 || a.radical === 2)) return mol;
  const chemistry = chemicalAnnotations(mol);
  return {...mol, atoms: mol.atoms.map((a: any, i: number) => {
    if (a.radical !== 1 && a.radical !== 2) return a;
    const used = mol.bonds.filter((b: any) => b.atoms.includes(i)).reduce((v: number, b: any) => v + orderOf(b.type), 0);
    const hiddenH = mol.bonds.filter((b: any) => b.atoms.includes(i) && b.atoms.some((j: number) => j !== i && mol.atoms[j].hidden && mol.atoms[j].label === 'H')).length;
    const h = (chemistry[a.hiddenNumber]?.h ?? hydrogens(a.label, a.charge, used, a.radical)) + hiddenH;
    // Keep a native element/H label and native movable electron dots.
    return {...a, implicitHCount: h, shown: true};
  })};
}
function render(mol: any, style: any, measure: any, scale: number): any {
  let display = radicalIonDisplay(mol);
  if (mol.atoms.some((a: any) => a.hidden)) display = {...display, atoms: display.atoms.map((a: any, i: number) => {
    if (a.implicitHCount === undefined || a.text || a.radical) return a;
    const h = mol.bonds.filter((b: any) => b.atoms.includes(i) && b.atoms.some((j: number) => j !== i && mol.atoms[j].hidden && mol.atoms[j].label === 'H')).length;
    return h ? {...a, implicitHCount: a.implicitHCount + h} : a;
  })};
  const hybrid = mol.annotations?.find((a: any) => a.keyword === 'figure-wheland');
  if (!hybrid) return renderPartialBonds(display, style, measure, scale);
  // The chemical model remains the specified contributor. Show the open
  // conjugated path with a single outline and the native sign at ring center.
  const systems: {ring: number[]; owner: number}[] = JSON.parse(hybrid.content);
  const bonds = display.bonds.map((b: any) => b.type === 2 && systems.some(({ring}) =>
    b.atoms.every((i: number) => ring.includes(i))) ? {...b, type: 1} : b);
  const d = renderPartialBonds({...display, bonds}, style, measure, scale);
  for (const {ring, owner} of systems) {
    const mark = d.electrons.find((e: any) => e.atom === owner && e.key === 'charge');
    if (!mark || !mol.atoms[owner].circled) throw new Error('Wheland ion requires a circled charge');
    const center = [0, 1].map(k => ring.reduce((v, i) => v + mol.atoms[i].location[k], 0) * (k ? -scale : scale) / ring.length);
    const reach = 0.34 * style.size + style.line / 2 + 0.6;
    d.polygons = d.polygons.map((p: Pt[]) => p.every(q => dist(q, mark.at) <= reach)
      ? p.map(q => [q[0] + center[0] - mark.at[0], q[1] + center[1] - mark.at[1]]) : p);
    mark.at = center;
  }
  return d;
}
function logicalStraight(mol: any, rows: any[]) {
  const groups: any[] = (mol.annotations ?? []).filter((a: any) => a.keyword === 'figure-arrow-groups').flatMap((a: any) => JSON.parse(a.content));
  const skipped = new Set(groups.flatMap((g: any) => g.indices.slice(1)));
  return rows.flatMap((row, i) => {
    if (skipped.has(i)) return [];
    const group = groups.find((g: any) => g.indices[0] === i);
    if (group?.kind === 'delocalization' || group?.kind === 'newman') return [];
    return [{...row, kind: group?.kind ?? row.kind, segments: group ? group.indices.map((j: number) => rows[j]).filter(Boolean) : [row]}];
  });
}
// The drawing of the document with its polygon classes and label pieces, by its atoms, bonds and style (the last 8 of
// them): the label passes ask for it once per atom and per alignment tried, and come back to the alignment they keep.
const drawnMemo = new WeakMap<any, Map<string, {key: string; d: any; cls: string[]; pcs: ReturnType<typeof piecesOf>}>>();
function drawn(mol: any, ctx: Ctx) {
  const key = JSON.stringify([mol.atoms, mol.bonds, ctx.f]);
  let memo = drawnMemo.get(mol);
  if (!memo) drawnMemo.set(mol, (memo = new Map()));
  const hit = memo.get(key);
  if (hit) return hit;
  const d = render(mol, ctx.f, ctx.measure, L), made = {key, d, cls: classify(mol, d, ctx), pcs: piecesOf(mol, d, ctx)};
  memo.set(key, made);
  if (memo.size > 8) memo.delete(memo.keys().next().value!);
  return made;
}
// The boxes of the captions placed so far (residue names, texts, conditions; not the numbers and titles placed later),
// each with the atom it moves with (job.attached) or -1.
function captionBoxes(mol: any, ctx: Ctx, job: any): {box: Box; atom: number}[] {
  if (!(mol.captions ?? []).length) return [];
  const own = new Map<number, number>(((job.attached ?? []) as {caption: number; atom: number}[]).map((t) => [mol.captions[t.caption]?.id, t.atom]));
  return obstacleCaps(mol, placed(mol, drawn(mol, ctx).d, ctx, fittedArrows(mol, ctx)), job).map((c: any) => ({box: c.box as Box, atom: own.get(c.id) ?? -1}));
}
// How badly atom i's label sits: its bonds without a visible line, and its letters on other letters, on bond ink or on
// a caption other than its own (caps: captionBoxes).
function labelClash(mol: any, ctx: Ctx, job: any, i: number, caps: {box: Box; atom: number}[] = []): number {
  const {d, cls, pcs} = drawn(mol, ctx);
  let value = 0;
  for (const c of caps) if (c.atom !== i) for (const part of pcs[i]) value += Math.max(0, 1 - boxGap(part.box, c.box)) * 100000;
  mol.bonds.forEach((b: any, k: number) => {
    if (!b.atoms.includes(i) || b.type === HBOND || b.atoms.some((j: number) => mol.atoms[j].hidden)) return;
    const v = bondVisible(mol, d, ctx, cls, k);
    value += !v ? 1e6 : Math.max(0, L / 3 - v.visible - 0.1) * 1000;   // under 0.1 px short is rounding
  });
  for (const part of pcs[i]) for (let j = 0; j < pcs.length; j++) if (j !== i)
    for (const other of pcs[j]) value += Math.max(0, 2 - boxGap(part.box, other.box)) * 100000;
  if (d.label[i] && pcs[i].length) {
    // in a label that writes H, the atom's own bonds meet its symbol by design (their visible length is counted
    // above) and are left out for the symbol, or they would push the H onto the bond side; its written H and every
    // other piece stay off all bonds and off the dots of hydrogen bonds
    const owners = polygonOwners(mol, d, cls), ink = (k: number) => cls[k] === 'bond' || cls[k] === 'hbond';
    const bonds = d.polygons.filter((_: any, k: number) => ink(k));
    const others = d.polygons.filter((_: any, k: number) => ink(k) && !(owners[k] >= 0 && mol.bonds[owners[k]].atoms.includes(i)));
    const all = new Field(pad(d.label[i], 8), {polys: bonds}), foreign = new Field(pad(d.label[i], 8), {polys: others});
    const writesH = pcs[i].some((p) => !p.sign && p.text !== mol.atoms[i].label);
    for (const part of pcs[i]) {
      const ink = writesH && !part.sign && part.text === mol.atoms[i].label ? foreign : all;
      value += Math.max(0, 2 - ink.overBox(part.box, 1)) * 100000;
    }
    // a piece whose glyph ink lies on a bond of other atoms fails overlap_text_bond (check_rules.py measures the ink
    // against the bonds, the atom's own left out) and no later step moves it off: it outweighs any contact of boxes
    const notOwn = new Field(pad(d.label[i], 8), {polys: d.polygons.filter((_: any, k: number) => cls[k] === 'bond' && !(owners[k] >= 0 && mol.bonds[owners[k]].atoms.includes(i)))});
    for (const part of pcs[i]) if (notOwn.overBox(part.ink, 1) <= 0) value += 1e6;
  }
  // Use the same ion_text flag as the checker. Hydrogen bonds can push a monatomic ion's sign below its symbol.
  const own = ownSymbol(mol, pcs, atomPxOf(mol), i);
  if (own && job.ionText.includes(i))
    for (const part of pcs[i]) if (part.sign && part.box[1] >= (own[1] + own[3]) / 2) value += 1e6;
  return value;
}
// A folded H may fill the short gap between two standard-length labeled atoms.
// Search Octet's native label alignments without moving any atom or changing H counts.
// A label stacks on several lines (H above or below its symbol) only on an atom with at least two bonds (IUPAC GR-2).
function stackable(mol: any, i: number): boolean {
  return mol.bonds.filter((b: any) => b.atoms.includes(i) && b.type !== HBOND && !b.atoms.some((j: number) => mol.atoms[j].hidden)).length >= 2;
}
const SIDE_DEG: Record<string, number> = {right: 0, above: 90, left: 180, below: 270};
// The side of the symbol where atom i's label writes its H, or null.
function hydrogenSide(mol: any, ctx: Ctx, i: number): string | null {
  const pcs = drawn(mol, ctx).pcs[i], own = pcs.find((p) => !p.sign && p.text === mol.atoms[i].label), mate = pcs.find((p) => !p.sign && p !== own);
  if (!own || !mate) return null;
  const dx = mate.box[0] + mate.box[2] - own.box[0] - own.box[2], dy = mate.box[1] + mate.box[3] - own.box[1] - own.box[3];
  return Math.abs(dx) >= Math.abs(dy) ? (dx > 0 ? 'right' : 'left') : (dy > 0 ? 'below' : 'above');
}
// Whether atom i's label writes an H toward one of its drawn bonds as check_rules.py one_label_bonds reads it: from the
// center of the symbol nearest the atom to the center of the H nearest that symbol (glyph ink), less than acos 0.7
// (45.6 degrees) from the bond.
function hydrogenOnBond(mol: any, ctx: Ctx, i: number): boolean {
  const pcs = drawn(mol, ctx).pcs[i], p: Pt = [mol.atoms[i].location[0] * L, -mol.atoms[i].location[1] * L];
  const syms = pcs.filter((q) => !q.sign && q.text === mol.atoms[i].label), hs = pcs.filter((q) => !q.sign && q.text === 'H' && q.text !== mol.atoms[i].label);
  if (!syms.length || !hs.length) return false;
  const sym = syms.reduce((a, b) => (boxDist(p, b.ink) < boxDist(p, a.ink) ? b : a)).ink;
  const h = hs.reduce((a, b) => (boxGap(b.ink, sym) < boxGap(a.ink, sym) ? b : a)).ink;
  const ux = (h[0] + h[2] - sym[0] - sym[2]) / 2, uy = (h[1] + h[3] - sym[1] - sym[3]) / 2, un = Math.hypot(ux, uy);
  if (un < 1e-6) return false;
  return mol.bonds.some((b: any) => {
    if (!b.atoms.includes(i) || b.type === HBOND || b.atoms.some((j: number) => mol.atoms[j].hidden)) return false;
    const o = mol.atoms[b.atoms[0] === i ? b.atoms[1] : b.atoms[0]].location, vx = o[0] * L - p[0], vy = -o[1] * L - p[1], vn = Math.hypot(vx, vy);
    return vn > 1e-6 && (ux * vx + uy * vy) / un / vn > 0.7;
  });
}
// The axial seat atom i's reacting lone pair takes in placeLonePairs (35 degrees or more from each bond, within 90
// degrees of what it attacks, nearest that), or null: the written H keep off it.  A label with H and one bond keeps
// its heavy atom at the bond (H2N, HO): the side across from the bond is the H's, not a seat.  For a hook back onto
// one of i's own bonds, a seat on the side of that bond where the hook has less room counts PAIR_SEAT_TIE_DEG farther
// (narrowSide), as in placeLonePairs.
function pairSeat(mol: any, job: any, i: number, ctx?: Ctx): number | null {
  if (!mol.atoms[i].pairs) return null;
  let end: End | null = null;
  for (const r of (job.curved ?? []) as CurvedReq[]) if (r.electrons !== 1 && r.src.kind === 'atom' && r.src.atoms[0] === i) end = r.snk;
  if (!end) return null;
  const px = atomPxOf(mol), target: Pt = end.kind === 'atom' ? px[end.atoms[0]]
    : [(px[end.atoms[0]][0] + px[end.atoms[1]][0]) / 2, (px[end.atoms[0]][1] + px[end.atoms[1]][1]) / 2];
  const want = pageDeg(px[i], target);
  const bondDirs = mol.bonds.filter((b: any) => b.type !== HBOND && b.atoms.includes(i)).map((b: any) => pageDeg(px[i], px[b.atoms[0] === i ? b.atoms[1] : b.atoms[0]]));
  const hSide = ctx && bondDirs.length === 1 && hydrogenSide(mol, ctx, i) !== null && Math.abs(angDiff(0, bondDirs[0]) - angDiff(180, bondDirs[0])) > 40
    ? (angDiff(0, bondDirs[0]) > angDiff(180, bondDirs[0]) ? 0 : 180) : null;
  const free = [0, 90, 180, 270].filter((deg) => deg !== hSide && angDiff(deg, want) <= 90 && bondDirs.every((b: number) => angDiff(deg, b) >= 35));
  const hooks = hookDirs(mol, job, i, px), clear = free.filter((deg) => hooks.every((h: number) => angDiff(deg, h) >= 70));
  const seats = clear.length ? clear : free;
  if (!seats.length) return null;
  const narrow = narrowSide(mol, px, i, end);
  return seats.reduce((a, b) => (angDiff(b, want) + narrow(b) < angDiff(a, want) + narrow(a) ? b : a));
}
// For a reacting pair of atom i whose arrow hooks back onto one of i's own bonds (i-j): PAIR_SEAT_TIE_DEG for a seat
// (degrees) on the side of i-j where the hook has less room (the angle at j from j->i to j's next bond on that side),
// else 0: a seat that far nearer what it attacks still wins.  Any other pair: 0 for every seat.
function narrowSide(mol: any, px: Pt[], i: number, end: End | null | undefined): (deg: number) => number {
  if (!end || end.kind !== 'bond' || !end.atoms.includes(i)) return () => 0;
  const j = end.atoms[0] === i ? end.atoms[1] : end.atoms[0], u = pageDeg(px[i], px[j]), back = pageDeg(px[j], px[i]);
  const signed = (x: number) => ((x % 360) + 540) % 360 - 180;
  // a bond of j on a seat's side of i-j turns from j->i the other way than the seat turns from i->j
  const turns = mol.bonds.filter((b: any) => b.type !== HBOND && b.atoms.includes(j) && !b.atoms.includes(i))
    .map((b: any) => signed(pageDeg(px[j], px[b.atoms[0] === j ? b.atoms[1] : b.atoms[0]]) - back));
  const room = (side: number) => turns.filter((t: number) => Math.sign(t) === -side).reduce((r: number, t: number) => Math.min(r, Math.abs(t)), 180);
  const left = room(1), right = room(-1);
  return (deg: number) => { const side = Math.sign(signed(deg - u)); return (side > 0 ? left < right - 1e-6 : side < 0 && right < left - 1e-6) ? PAIR_SEAT_TIE_DEG : 0; };
}
// The side (0 right, 180 left) toward which a fishhook leaves atom i's unpaired electron, or null: the written H keep
// off it, so that the dot and the arrow read as the heavy atom's (OH*, not *HO).
function radicalSeat(mol: any, job: any, i: number): number | null {
  if (!mol.atoms[i].radical) return null;
  const r = ((job.curved ?? []) as CurvedReq[]).find((c) => c.electrons === 1 && c.src.kind === 'atom' && c.src.atoms[0] === i);
  if (!r) return null;
  const px = atomPxOf(mol), target: Pt = r.snk.kind === 'atom' ? px[r.snk.atoms[0]]
    : [(px[r.snk.atoms[0]][0] + px[r.snk.atoms[1]][0]) / 2, (px[r.snk.atoms[0]][1] + px[r.snk.atoms[1]][1]) / 2];
  return angDiff(pageDeg(px[i], target), 0) <= 90 ? 0 : 180;
}
// Octet's render.ts reads an atom's alignment only to lay out the rest of its label (H, counts, a sign, more letters)
// and to turn a label: one glyph alone (an O without H) or no label at all is drawn alike in every alignment, so every
// alignment costs the same and the current one stays.  The label's own runs are those drawn at the atom (labelAt).
function alignFree(mol: any, ctx: Ctx, i: number): boolean {
  const a = mol.atoms[i], {d} = drawn(mol, ctx), p: Pt = [a.location[0] * L, -a.location[1] * L];
  if (a.text || a.labelAngle) return false;
  const runs = d.labels.filter((_: any, k: number) => d.labelAt[k] && d.labelAt[k][0] === p[0] && d.labelAt[k][1] === p[1]);
  return !runs.length || (runs.length === 1 && a.label.length === 1 && runs[0].text === a.label);
}
// How far the white between atom i's letters and the letters of other molecules falls short of `need` (half a bond:
// check_rules.py species_gap), counting only molecules no curved arrow reaches (the later retries keep their seats) and
// leaving out the atom's hydrogen-bond partners.
function foreignShort(mol: any, ctx: Ctx, job: any, i: number, need = R.SPECIES_GAP_BONDS * L): number {
  const speciesOf = (j: number) => String(job.refs?.[j] ?? '').replace(/:[^:]*$/, '');
  const mine = speciesOf(i);
  if (!mine) return 0;
  const reached = new Set<string>(((job.curved ?? []) as CurvedReq[]).flatMap((r) => [...r.src.atoms, ...r.snk.atoms]).map(speciesOf));
  const partners = new Set<number>(mol.bonds.filter((b: any) => b.type === HBOND && b.atoms.includes(i)).map((b: any) => b.atoms[0] === i ? b.atoms[1] : b.atoms[0]));
  const {pcs} = drawn(mol, ctx);
  let room = Infinity;
  for (const part of pcs[i]) if (!part.sign) pcs.forEach((list: any[], j: number) => {
    const s = speciesOf(j);
    if (j !== i && !partners.has(j) && s && s !== mine && !reached.has(s)) for (const q of list) room = Math.min(room, boxGap(part.box, q.box));
  });
  return Math.max(0, need - room);
}
// pt the written H of a label keep from the bonds that end neither at its atom nor at an atom bonded to it
// (check_rules.LETTER_CLEAR_PT): closer ones fail overlap_text_bond
// How far atom i's written H (and their counts) fall short of R.LETTER_CLEAR_PT from such bonds, summed over the pieces (px).
function hydrogenRoomShort(mol: any, ctx: Ctx, i: number): number {
  const {d, cls, pcs} = drawn(mol, ctx);
  const written = pcs[i].filter((p) => !p.sign && p.text !== mol.atoms[i].label);
  if (!written.length || !d.label[i]) return 0;
  const near = new Set<number>([i]);
  for (const b of mol.bonds) if (b.type !== HBOND && b.atoms.includes(i)) b.atoms.forEach((j: number) => near.add(j));
  const owners = polygonOwners(mol, d, cls);
  const polys = d.polygons.filter((_: any, k: number) => cls[k] === 'bond' && owners[k] >= 0
    && !mol.bonds[owners[k]].atoms.some((j: number) => near.has(j)));
  if (!polys.length) return 0;
  const field = new Field(pad(d.label[i], 8), {polys}), need = R.LETTER_CLEAR_PT * ctx.pt;
  return written.reduce((s: number, p: any) => s + Math.max(0, need - field.overBox(p.ink, 1)), 0);
}
// The directions (page degrees) of the hydrogen bonds atom i takes from a drawn H atom.
function hbondHDirs(mol: any, i: number): number[] {
  const px = atomPxOf(mol);
  return mol.bonds.filter((b: any) => b.atoms.includes(i) && b.type === HBOND)
    .map((b: any) => (b.atoms[0] === i ? b.atoms[1] : b.atoms[0]))
    .filter((j: number) => mol.atoms[j].label === 'H' && !mol.atoms[j].hidden)
    .map((j: number) => pageDeg(px[i], px[j]));
}
// Whether the H that atom i writes toward page direction `side` stands between its double bond and its one other bond
// (the iminium N of C=N(H)-C with its H in the V of the two bonds): the H then reads on the side of the other group, and
// the double bond with no E or Z (check_rules.py stereochemistry).
function hydrogenInDoubleBondV(mol: any, i: number, side: number | undefined): boolean {
  if (side === undefined) return false;
  const px = atomPxOf(mol);
  const bonds = mol.bonds.filter((b: any) => b.atoms.includes(i) && b.type !== HBOND && !b.atoms.some((j: number) => mol.atoms[j].hidden));
  if (bonds.length !== 2 || !bonds.some((b: any) => b.type === 2)) return false;
  const [d1, d2] = bonds.map((b: any) => pageDeg(px[i], px[b.atoms[0] === i ? b.atoms[1] : b.atoms[0]]));
  return angDiff(side, d1) + angDiff(side, d2) <= angDiff(d1, d2) + 1;
}
// Octet puts a double bond's second line inside its ring or toward the bond's other substituents (a C=O: both lines
// about the axis); it does not look at the letters of other atoms.  A double bond whose lines stand closer than
// R.LETTER_CLEAR_PT to the letters of an atom of its molecule bonded to neither of its atoms (check_rules.py
// overlap_text_bond: glyph ink against the drawn lines) takes the position (left, right or centre) that keeps them
// clear, when one does.
function placeDoubleBondSides(mol: any, ctx: Ctx, job: any) {
  const need = R.LETTER_CLEAR_PT * ctx.pt, refs: string[] = job.refs ?? [], ts = new Set<number>(job.chemdraw?.ts ?? []);
  const speciesOf = (j: number) => String(refs[j] ?? '').replace(/:[^:]*$/, '');
  const nbrs: Set<number>[] = mol.atoms.map(() => new Set<number>());
  for (const b of mol.bonds) if (b.type !== HBOND) { nbrs[b.atoms[0]].add(b.atoms[1]); nbrs[b.atoms[1]].add(b.atoms[0]); }
  mol.bonds.forEach((b: any, bi: number) => {
    if (b.type !== 2 || b.position || b.display || b.stereo || b.atoms.some((j: number) => mol.atoms[j].hidden)) return;
    const sid = speciesOf(b.atoms[0]);
    const room = () => {
      const {d, cls, pcs} = drawn(mol, ctx), owners = polygonOwners(mol, d, cls);
      const polys = d.polygons.filter((_: any, k: number) => cls[k] === 'bond' && owners[k] === bi);
      let m = Infinity;
      pcs.forEach((list, j) => {
        if (b.atoms.includes(j) || b.atoms.some((e: number) => nbrs[j].has(e)) || ts.has(j) || speciesOf(j) !== sid) return;
        for (const p of list) if (!p.sign && /\p{L}/u.test(p.text)) {
          const q = p.ink, corners: Pt[] = [[q[0], q[1]], [q[2], q[1]], [q[0], q[3]], [q[2], q[3]]];
          for (const poly of polys) poly.forEach((u: number[], k: number) => {
            const v = poly[(k + 1) % poly.length];
            m = Math.min(m, boxGap(q, [u[0], u[1], u[0], u[1]]), ...corners.map((c) => segDist(c, u as Pt, v as Pt)));
          });
        }
      });
      return m;
    };
    let most = room(), best: string | undefined;
    if (most >= need) return;
    for (const side of ['left', 'right', 'centre']) {
      b.position = side;
      const r = room();
      if (r > most + 1e-6) { most = r; best = side; }
    }
    b.position = most >= need ? best : undefined;
  });
}
function placeFoldedHydrogens(mol: any, ctx: Ctx, job: any) {
  for (let i = 0; i < mol.atoms.length; i++) {
    const dotSeat = radicalSeat(mol, job, i);
    if (mol.atoms[i].hidden || (job.fixedLabelAligns ?? []).includes(i) || (!mol.bonds.some((b: any) => b.atoms.includes(i)) && dotSeat === null)) continue;
    // the hydrogen bonds the atom takes from a drawn H: H written toward one read as H...H, so an atom with one may also
    // write its H above or below its symbol (an atom that gives its own written H keeps them toward the bond: N-H...O)
    const hbondDirs = hbondHDirs(mol, i);
    const numbered = (job.attached ?? []).some((t: any) => t.atom === i && job.captionRoles?.[t.caption] === 'label_number');
    const stackOk = numbered || stackable(mol, i) || hbondDirs.length > 0;
    const stacked = ['above', 'below'].includes(mol.atoms[i].align) && !stackOk;
    if (!stacked && alignFree(mol, ctx, i)) continue;
    // written H on the reacting pair's seat count as H on bond ink; so do H written within 45 degrees of one of the
    // atom's drawn bonds, or toward one as one_label_bonds reads it (NH-C, H2N on the right of its bond): the heavy
    // atom stands at its bonds
    const seat = pairSeat(mol, job, i, ctx), px = atomPxOf(mol);
    // The number beside an element occupies space even when the atom also
    // has a hydrogen. Keep the H clear of its own number and nearby captions.
    const caps = numbered ? captionBoxes(mol, ctx, job).map(c => ({box: c.box, atom: -1})) : [];
    const bondDirs = mol.bonds.filter((b: any) => b.atoms.includes(i) && b.type !== HBOND && !b.atoms.some((j: number) => mol.atoms[j].hidden))
      .map((b: any) => pageDeg(px[i], px[b.atoms[0] === i ? b.atoms[1] : b.atoms[0]]));
    const cost = () => {
      const side = SIDE_DEG[hydrogenSide(mol, ctx, i) ?? ''];
      if (numbered && side === SIDE_DEG.right) return Infinity;
      return labelClash(mol, ctx, job, i, caps) + (seat !== null && side === seat ? 200000 : 0) + (dotSeat !== null && side === dotSeat ? 200000 : 0)
        + foreignShort(mol, ctx, job, i) * 20
        // H written too near a bond of the molecule fail the checks as letters on a bond do
        + hydrogenRoomShort(mol, ctx, i) * 20000
        // H written on a drawn bond fails the checks and no later step moves it: it outweighs any contact of letters
        + ((side !== undefined && bondDirs.some((b: number) => angDiff(side, b) < 45)) || hydrogenOnBond(mol, ctx, i) ? 1e6 : 0)
        + (side !== undefined && hbondDirs.some((b: number) => angDiff(side, b) < 46) ? 300000 : 0)
        + (hydrogenInDoubleBondV(mol, i, side) ? 1e6 : 0);
    };
    let best = stacked ? Infinity : cost(), chosen = mol.atoms[i].align;
    if (best < 1) continue;
    for (const align of stackOk ? ['left', 'right', 'above', 'below', 'centre'] : ['left', 'right', 'centre']) {
      mol.atoms[i].align = align;
      const value = cost();
      if (value < best) { best = value; chosen = align; }
    }
    mol.atoms[i].align = chosen;
  }
}
// The same atom keeps the side of its folded hydrogens from panel to panel (water drawn H-OH leaves OH, not HO).
function keepHydrogenSides(mol: any, ctx: Ctx, job: any) {
  const sideOf = (i: number) => hydrogenSide(mol, ctx, i);
  // the atom maps an atom is bonded to; a group that moved to another atom (a transferred methyl) follows its new bond
  const partners = (i: number): string[] => mol.bonds.filter((b: any) => b.atoms.includes(i) && b.type !== HBOND)
    .map((b: any) => String(job.refs[b.atoms[0] === i ? b.atoms[1] : b.atoms[0]]).split(':').pop() as string);
  // the side taken keeps its letters off the captions (another molecule's residue name, a text): the layout left
  // room for the side the label had
  const caps = (job.sameAtom ?? []).length ? captionBoxes(mol, ctx, job) : [];
  for (const group of (job.sameAtom ?? []) as number[][]) {
    let want: string | null = null, first = -1;
    for (const i of group) {
      if (mol.atoms[i].hidden || (job.fixedLabelAligns ?? []).includes(i)) continue;
      const side = sideOf(i);
      if (!side || side === want) continue;
      if (!want) { want = side; first = i; continue; }
      const was = partners(first), now = partners(i);
      if (was.length && now.length && !now.some((m) => was.includes(m))) continue;
      // only onto a side at least 60 degrees from each of its drawn bonds (the written H stand away from them), never toward
      // one of its hydrogen bonds (H...H), and never onto the seat of its reacting lone pair
      const px = atomPxOf(mol), toward = SIDE_DEG[want] ?? 0;
      if (mol.bonds.some((b: any) => b.atoms.includes(i) && b.type !== HBOND && !b.atoms.some((j: number) => mol.atoms[j].hidden)
        && angDiff(pageDeg(px[i], px[b.atoms[0] === i ? b.atoms[1] : b.atoms[0]]), toward) < 60)
        || hbondHDirs(mol, i).some((d: number) => angDiff(d, toward) < 46)
        || pairSeat(mol, job, i, ctx) === toward
        || radicalSeat(mol, job, i) === toward
        || hydrogenInDoubleBondV(mol, i, toward)) continue;
      // nor, within a bond, nearer the letters of another molecule than the side it leaves: the layout kept half a bond
      // of white beside the side the label had, and bonds still grow after this step (lengthenLabelBonds, a squeezed ring)
      const saved = mol.atoms[i].align, short = foreignShort(mol, ctx, job, i, L);
      const fit = (stackable(mol, i) ? ['left', 'right', 'above', 'below'] : ['left', 'right']).find((align) => { mol.atoms[i].align = align; return sideOf(i) === want && labelClash(mol, ctx, job, i, caps) < 1 && foreignShort(mol, ctx, job, i, L) <= short + 1e-6; });
      mol.atoms[i].align = fit ?? saved;
    }
  }
}
function placeRadicals(mol: any, ctx: Ctx, job: any) {
  const px = atomPxOf(mol);
  mol.atoms.forEach((a: any, i: number) => {
    if (!a.radical || a.radical === 3) return;
    const reqs = ((job.curved ?? []) as CurvedReq[]).filter((r) => r.electrons === 1 && r.src.kind === 'atom' && r.src.atoms[0] === i);
    const angles = reqs.map((r) => {
      // a dot whose electron goes into one of its own bonds sits off its bonds, not beside the target bond: 120 degrees
      // from a lone bond (as an sp2 lobe), else in the widest opening between them; the arrow curves from there
      if (r.snk.kind === 'bond' && r.snk.atoms.includes(i)) {
        const dirs = mol.bonds.filter((b: any) => b.atoms.includes(i) && !b.atoms.some((j: number) => mol.atoms[j].hidden))
          .map((b: any) => pageDeg(px[i], px[b.atoms[0] === i ? b.atoms[1] : b.atoms[0]])).sort((x: number, y: number) => x - y);
        if (dirs.length === 1) return (dirs[0] + 240) % 360;
        let open = 0, wide = -1;
        dirs.forEach((t: number, k: number) => { const g = (k + 1 < dirs.length ? dirs[k + 1] : dirs[0] + 360) - t; if (g > wide + 1e-6) { wide = g; open = (t + g / 2) % 360; } });
        return open;
      }
      const target: Pt = r.snk.kind === 'atom' ? px[r.snk.atoms[0]] : [(px[r.snk.atoms[0]][0] + px[r.snk.atoms[1]][0]) / 2, (px[r.snk.atoms[0]][1] + px[r.snk.atoms[1]][1]) / 2];
      return pageDeg(px[i], target);
    });
    const fixed = job.radicalAngles?.[i];
    if (fixed === undefined && !angles.length) {
      // a dot no arrow starts from takes the widest opening between the atom's bonds and its written H
      const pcs = drawn(mol, ctx).pcs[i], own = pcs.find((p) => !p.sign && p.text === a.label);
      const center = (b: Box): Pt => [(b[0] + b[2]) / 2, (b[1] + b[3]) / 2];
      const taken = [...mol.bonds.filter((b: any) => b.atoms.includes(i) && !b.atoms.some((j: number) => mol.atoms[j].hidden))
        .map((b: any) => pageDeg(px[i], px[b.atoms[0] === i ? b.atoms[1] : b.atoms[0]])),
        ...(own ? pcs.filter((p) => !p.sign && p !== own && !p.text.includes('•')).map((p) => pageDeg(center(own.box), center(p.box))) : [])].sort((x, y) => x - y);
      if (taken.length) {
        let open = 0, wide = -1;
        taken.forEach((t, k) => { const g = ((k + 1 < taken.length ? taken[k + 1] : taken[0] + 360) - t); if (g > wide + 1e-6) { wide = g; open = (t + g / 2) % 360; } });
        angles.push(open, (open + 120) % 360);
      } else if (own) {
        // a lone atom (Br*): the dot on a side half a bond clear of other molecules' letters (check_rules.py species_gap),
        // upper right first
        const all = drawn(mol, ctx).pcs, mine = String(job.refs?.[i] ?? '').replace(/:[^:]*$/, '');
        const theirs = all.flatMap((list: any[], j: number) => j !== i && mine && String(job.refs?.[j] ?? '').replace(/:[^:]*$/, '') !== mine ? list.map((q: any) => q.box) : []);
        const c = center(own.box), reach = Math.max(own.box[2] - own.box[0], own.box[3] - own.box[1]) / 2 + 0.1 * L;
        const room = (deg: number) => { const t = (deg * Math.PI) / 180, q: Pt = [c[0] + reach * Math.cos(t), c[1] - reach * Math.sin(t)];
          return Math.min(Infinity, ...theirs.map((b: Box) => boxDist(q, b))); };
        const sides = [30, 150, 330, 210, 90, 270];
        const clear = sides.find((deg) => room(deg) >= R.SPECIES_GAP_BONDS * L);
        if (theirs.length) angles.push(clear ?? sides.reduce((x, y) => (room(y) > room(x) ? y : x)));
      }
    }
    if (fixed === undefined) {
      // each dot takes the seat nearest the one wished that keeps clear of the shared ink and reads as its own atom's:
      // nearer its own symbol (the point of a bare vertex) than any other atom and than the other pieces of its own label
      // (a written H, a count), 25 degrees or more off its bonds (check_rules.py radical_marks)
      const n = a.radical === 2 ? 2 : 1, wish = Array.from({length: n}, (_, k) => angles[k] ?? (k ? ((angles[0] ?? 30) + 120) % 360 : 30));
      const bonds = mol.bonds.filter((b: any) => b.atoms.includes(i) && !b.atoms.some((j: number) => mol.atoms[j].hidden))
        .map((b: any) => pageDeg(px[i], px[b.atoms[0] === i ? b.atoms[1] : b.atoms[0]]));
      const z = ctx.f.size * ctx.ratio(a), dotR = 0.1 * z;
      const keep = {...(a.angles ?? {})};
      let fixedInk: Ink[] | null = null;
      const seat = (k: number, deg: number, chosen: number[]) => {
        a.angles = {...keep, ...Object.fromEntries(chosen.map((c, m) => [`radical${m}`, c])), [`radical${k}`]: deg};
        if (n === 2 && k === 0) a.angles.radical1 = (deg + 120) % 360;
        const d = render(mol, ctx.f, ctx.measure, L), e = d.electrons.find((x: any) => x.atom === i && x.key === `radical${k}`);
        if (!e) return {ok: false, score: 1e9};
        fixedInk ??= inkOf(mol, ctx, job, d).filter((x) => ['caption', 'arrow', 'shape'].includes(x.kind));
        const ink = inkOf(mol, ctx, job, d, {fixed: fixedInk});
        const reach = markReach(mol, ctx, e);
        const field = inkField(ink, pad([e.at[0], e.at[1], e.at[0], e.at[1]], 14), (x) => !(x.kind === 'mark' && x.atoms[0] === i && x.key === `radical${k}`)
          && !(x.poly && x.poly.every(([u, v]) => Math.hypot(u - e.at[0], v - e.at[1]) <= reach)) && !(x.kind === 'label' && x.atoms[0] === i));
        const clear = field.at(e.at) - dotR;
        const pcs = piecesOf(mol, d, ctx), sym = ownSymbol(mol, pcs, px, i);
        const ownGap = sym ? boxDist(e.at, sym) : dist(e.at, px[i]);
        let other = Infinity;
        for (const q of pcs[i]) if (!q.sign && q.box !== sym && !q.text.includes('•')) other = Math.min(other, boxDist(e.at, q.box));
        px.forEach((q, j) => { if (j !== i && !mol.atoms[j].hidden) { const b = ownSymbol(mol, pcs, px, j); other = Math.min(other, b ? boxDist(e.at, b) : dist(e.at, q)); } });
        const sep = Math.min(180, ...bonds.map((bd: number) => angDiff(bd, deg)));
        const ok = clear >= 1 && ownGap < other && sep >= 25;
        return {ok, score: Math.max(0, 1 - clear) * 1000 + (ownGap >= other ? 500 + (ownGap - other) * 50 : 0) + Math.max(0, 25 - sep) * 30};
      };
      const chosen: number[] = [];
      for (let k = 0; k < n; k++) {
        let best = {deg: wish[k], score: Infinity};
        for (let step = 0; step <= 180; step += 5) {
          let found = false;
          for (const deg of step ? [(wish[k] - step + 360) % 360, (wish[k] + step) % 360] : [wish[k]]) {
            const r = seat(k, deg, chosen);
            if (r.ok) { best = {deg, score: 0}; found = true; break; }
            if (r.score < best.score) best = {deg, score: r.score};
          }
          if (found) break;
        }
        chosen.push(best.deg);
      }
      a.angles = keep;
      angles.splice(0, angles.length, ...chosen);
    }
    a.angles = {...(a.angles ?? {}), radical0: fixed ?? angles[0] ?? 30,
      ...(a.radical === 2 ? {radical1: angles[1] ?? ((fixed ?? angles[0] ?? 30) + 120) % 360} : {})};
    if (a.charge) a.circled = false;
  });
}
function fitShortHashes(mol: any, ctx: Ctx) {
  // At the default pitch, a short labeled bond can collapse to one transverse mark.
  // Use one finer figure-wide pitch; explicit non-default hash spacing is preserved.
  if (Math.abs((mol.style.hash ?? 2.5) - 2.5) > .01) return;
  const d = render(mol, ctx.f, ctx.measure, L), cls = classify(mol, d, ctx);
  if (!mol.bonds.some((b: any, i: number) => b.stereo === 6 && (bondVisible(mol, d, ctx, cls, i)?.visible ?? Infinity) <= 1.05 * ctx.f.line)) return;
  mol.style.hash = .8;
  ctx.f.hash = .8 * ctx.pt;
}
function placeOxidation(mol: any, ctx: Ctx, job: any) {
  const d = render(mol, ctx.f, ctx.measure, L);
  for (const row of job.attached ?? []) {
    if (job.captionRoles?.[row.caption] !== 'oxidation') continue;
    const box = d.label[row.atom];
    if (!box) continue;
    const c = mol.captions[row.caption];
    const x = box[2] + .07 * L, y = box[1] + .18 * ctx.f.size;
    const obstacles = d.label.filter((b: Box) => b && b !== box);
    const field = new Field(pad(box, L), {polys: d.polygons, boxes: obstacles});
    let best = Infinity, target = [x, y];
    // Try raised positions before moving the roman numeral across the metal.
    for (const [dx, dy] of [[0, 0], [0, -.25], [-.15, -.45], [-.35, -.55], [0, -.55]]) {
      c.x = (x + dx * L) / L;
      c.y = -(y + dy * L) / L;
      const cap = placed(mol, d, ctx, []).find((v: any) => v.id === c.id);
      if (!cap) continue;
      const cost = Math.max(0, 2 - field.overBox(cap.box, 1)) * L + Math.hypot(dx, dy);
      if (cost < best) { best = cost; target = [c.x * L, -c.y * L]; }
      if (!cost) break;
    }
    c.x = target[0] / L;
    c.y = -target[1] / L;
  }
}
// With only one fishhook, its tip still ends in the forming bond. Aim
// its barb toward the other atom instead of the nearest point of the axis.
function unpairedTarget(req: CurvedReq, paired: boolean) {
  if (paired || req.electrons !== 1 || req.src.kind !== 'atom' || req.snk.kind !== 'gap' ||
      !req.snk.atoms.includes(req.src.atoms[0])) return undefined;
  return req.snk.atoms.find(i => i !== req.src.atoms[0]);
}

// Paired heads meet in the middle. With no partner arrow, prefer
// the existing in-gap candidate nearest the other atom, in either order.
function gapFraction(end: End, toward?: number) {
  return toward === undefined ? .5 : end.atoms[0] === toward ? .3 : .7;
}

// Independent of the router's costs. The saved-vector checks repeat these
// measurements on exported shapes, including any rounding in the file.
function routeChecks(bondAxes: {atoms: number[]; p: Pt; q: Pt; box: Box}[],
                     hashHulls: {atoms: number[]; hull: Pt[]; box: Box}[],
                     px: Pt[], atoms: any[], refs: string[], symbolInk: (i: number) => Box | null) {
  const sameAtoms = (a: number[], b: number[]) => a.length === b.length && a.every((x) => b.includes(x));
  return (req: any, polys: Pt[][], headPoly: Pt[] | undefined, end: Pt, touched: boolean): string[] => {
    const out: string[] = [], mine = new Set<number>([...req.src.atoms, ...req.snk.atoms]);
    const course: Pt[] = [...polys.filter((q) => q !== headPoly).map((q) => [q.reduce((t, v) => t + v[0], 0) / q.length, q.reduce((t, v) => t + v[1], 0) / q.length] as Pt), end];
    const near = R.ALONG_NEAR * L, need = R.ALONG_LEN * L, onBody = R.ALONG_BODY * L, cosMin = Math.cos(R.ALONG_DEG * Math.PI / 180);
    const cb = union(course.map((v) => [v[0], v[1], v[0], v[1]] as Box))!;
    if (!touched) for (const ln of bondAxes) {
      if (ln.atoms.every((a) => mine.has(a)) || ln.box[0] > cb[2] + near || ln.box[2] < cb[0] - near || ln.box[1] > cb[3] + near || ln.box[3] < cb[1] - near) continue;
      const lx = ln.q[0] - ln.p[0], ly = ln.q[1] - ln.p[1], lq = Math.hypot(lx, ly);
      if (lq < 1e-6) continue;
      let run = 0, body = 0;
      for (let j = 0; j + 1 < course.length; j++) {
        const u = course[j], v = course[j + 1], lu = dist(u, v);
        if (lu < 1e-6 || Math.abs((v[0] - u[0]) * lx + (v[1] - u[1]) * ly) / (lu * lq) < cosMin) continue;
        for (let i = 0; i < 4; i++) {
          const m: Pt = [u[0] + (i + 0.5) / 4 * (v[0] - u[0]), u[1] + (i + 0.5) / 4 * (v[1] - u[1])];
          const t = ((m[0] - ln.p[0]) * lx + (m[1] - ln.p[1]) * ly) / (lq * lq);
          if (t >= 0 && t <= 1 && segDist(m, ln.p, ln.q) < near) { run += lu / 4; if (j < course.length - 2) body += lu / 4; }
        }
      }
      if (run >= need && body >= onBody) { out.push('runs along a bond'); break; }
    }
    if (!touched && hashHulls.length) {
      const shared = req.src.atoms.filter((x: number) => req.snk.atoms.includes(x));
      const pivot = req.src.kind !== 'gap' && req.snk.kind !== 'gap' && shared.length === 1 &&
        Math.max(req.src.atoms.length, req.snk.atoms.length) === 2 ? shared[0] : -1;
      const ab = union(polys.flat().map((v) => [v[0], v[1], v[0], v[1]] as Box))!;
      for (const h of hashHulls) {
        if (sameAtoms(h.atoms, req.src.atoms) || sameAtoms(h.atoms, req.snk.atoms) || h.atoms.includes(pivot)
            || h.box[0] > ab[2] || h.box[2] < ab[0] || h.box[1] > ab[3] || h.box[3] < ab[1]) continue;
        if (polys.some((q) => polysMeet(q, h.hull))) { out.push('runs over a hashed bond'); break; }
      }
    }
    if (req.snk.kind === 'gap' && req.snk.receiver === undefined) {
      const reach = (i: number) => { const b = symbolInk(i); return b ? boxDist(end, b) : dist(end, px[i]); };
      const ownReach = Math.min(...req.snk.atoms.map(reach)), panel = String(refs?.[req.snk.atoms[0]] ?? '').split('.')[0] + '.';
      for (let j = 0; j < px.length; j++)
        if (!req.snk.atoms.includes(j) && !atoms[j].hidden && String(refs?.[j] ?? '').startsWith(panel) && reach(j) < ownReach) {
          out.push('head nearer a third atom than its gap'); break;
        }
    }
    return out;
  };
}

type RouteScore = {broken: string[]; cost: number; seat: number};

// Minimize broken rules first. A geometric preference cannot buy a violation.
function betterRoute(a: RouteScore, b: RouteScore | null, seats = false) {
  if (!b || a.broken.length !== b.broken.length) return !b || a.broken.length < b.broken.length;
  return a.cost + (seats ? a.seat : 0) < b.cost + (seats ? b.seat : 0);
}

// A partial route can only accumulate more violations. Bound its cost
// only for equal counts, reserving the largest possible seat penalty.
function routeLimit(count: number, best: RouteScore | null, seats: boolean) {
  if (!best || count < best.broken.length) return Infinity;
  return count > best.broken.length ? -Infinity : best.cost + (seats ? 100 : 0);
}

// Two arrows read as one tangle when their heads come close (check_rules.py det_overlap_arrow_arrow): the heads of the
// arrows drawn so far that an arrow's head keeps clear of, other than those of its pair (the other fishhook of its forming
// bond, or an arrow from its source): `short`, those of short arcs (kept clear when this arrow is short too), and `any`,
// those of arcs of any length neither of which starts where the other ends (kept clear always)
type Drawn = {req: CurvedReq; arrow: any; polys: number[][][]; info: any};
function crowdingHeads(req: CurvedReq, done: Drawn[]): {short: Pt[][]; any: Pt[][]} {
  const same = (x: number[], y: number[]) => x.length === y.length && x.every((i) => y.includes(i));
  const meets = (x: number[], y: number[]) => x.some((i) => y.includes(i));
  const head = (q: Drawn) => { const tip: Pt = [q.arrow.to[0] * L, -q.arrow.to[1] * L]; return q.polys.find((p) => p.length >= 3 && p.some((v) => dist(v as Pt, tip) < 0.1)) as Pt[] | undefined; };
  const short: Pt[][] = [], any: Pt[][] = [];
  for (const q of done) {
    if ((q.req.src.kind === req.src.kind && same(q.req.src.atoms, req.src.atoms))
        || (q.req.electrons === 1 && req.electrons === 1 && same(q.req.snk.atoms, req.snk.atoms))) continue;
    const h = head(q);
    if (!h) continue;
    if (q.info.chord_bonds < R.SHORT_ARC_BONDS) short.push(h);
    if (!meets(q.req.snk.atoms, req.src.atoms) && !meets(req.snk.atoms, q.req.src.atoms)) any.push(h);
  }
  return {short, any};
}

// seats: where the atom numbers would go without arrows; a route through a seat costs more, so an arrow leaves the
// number its place when it has another good route (the arrow still wins when it has none: numbers are placed after).
function routeArrows(mol: any, ctx: Ctx, job: any, seats: Box[] = []) {
  const {f, measure} = ctx, t0 = now(), opts = job.options ?? {};
  const d0 = render(mol, f, measure, L), cls = classify(mol, d0, ctx), px = atomPxOf(mol);
  const straight = fittedArrows(mol, ctx), caps0 = placed(mol, d0, ctx, straight);
  const pcs = piecesOf(mol, d0, ctx);
  const ratioZ = (i: number) => f.size * ctx.ratio(mol.atoms[i]);
  const ringBox = (e: any): Box => { const R = 0.34 * ratioZ(e.atom) + f.line / 2; return [e.at[0] - R, e.at[1] - R, e.at[0] + R, e.at[1] + R]; };
  const rings = d0.electrons.filter((e: any) => e.key === 'charge' && mol.atoms[e.atom].circled);
  // obstacles: the shared ink (every polygon, the reaction arrows and shapes; letters and captions other than the atom
  // numbers as boxes), with each ring as its whole box
  const ink0 = inkOf(mol, ctx, job, d0, {fixed: fixedInkOf(mol, ctx, job, caps0, straight)});
  const textBoxes: Box[] = [...ink0.filter((x) => x.box).map((x) => x.box!), ...rings.map(ringBox)];
  // Padded text can lower a rank only within 2 + 2 pixels of the box.
  const textReach = 4;
  const nearText = byColumn(textBoxes, b => pad(b, textReach));
  // the lines an arrow's body may cross (plain bonds and hydrogen bonds; never a wedge, hash or wavy bond)
  const crossLines = mol.bonds.filter((b: any) => !b.stereo && !b.atoms.some((i: number) => mol.atoms[i].hidden))
    .map((b: any) => { const p = px[b.atoms[0]], q = px[b.atoms[1]];
      return {p, q, hb: b.type === HBOND, x0: Math.min(p[0], q[0]), x1: Math.max(p[0], q[0]), y0: Math.min(p[1], q[1]), y1: Math.max(p[1], q[1])}; });
  const basePolys = ink0.filter((x) => x.poly).map((x) => x.poly!);
  const bb = union([...px.map((p) => [p[0], p[1], p[0], p[1]] as Box), ...textBoxes]) ?? [0, 0, 1, 1], bounds = pad(bb, 2 * L);
  // a field over the whole figure is the costly part of routing: the shared ink (letters padded 2 px) and the drawn ink
  // alone are each laid out once per drawing; every arrow routed gets a small field over its own box, and an arrow is
  // measured against the shared field and the small fields of the arrows before it
  const baseField = new Field(bounds, {polys: basePolys, boxes: textBoxes.map((b) => pad(b, 2))});
  const baseInk = new Field(bounds, {polys: basePolys});
  const ownBase = new Map<string, [Field, Field]>();
  const arrowFields = new WeakMap<any, Field>();
  const fieldOf = (q: any): Field => {
    let fq = arrowFields.get(q);
    if (!fq) {
      fq = new Field(union(q.polys.flat().map((v: number[]) => [v[0], v[1], v[0], v[1]] as Box)) ?? [0, 0, 1, 1], {polys: q.polys});
      arrowFields.set(q, fq);
    }
    return fq;
  };
  const symbols = px.map((_, i) => ownSymbol(mol, pcs, px, i));
  const atomBox = (i: number): Box | null => symbols[i];
  const besideMates = (i: number, p: Pt): number => {
    const own = atomBox(i);
    if (!own) return 0;
    const mates = pcs[i].filter((q) => !q.sign && q.box !== own);
    return mates.some((q) => boxDist(p, q.box) < boxDist(p, own) + 0.1 * L) ? 400 : 0;
  };
  // the point outside an atom's letters (or just outside a bare vertex) in direction ang, plus a gap
  const boundary = (i: number, ang: number, gap: number): Pt => {
    const p = px[i], b = atomBox(i), u: Pt = [Math.cos(ang), Math.sin(ang)];
    let r = 0.08 * L;
    if (b) for (const t of [(b[0] - p[0]) / u[0], (b[2] - p[0]) / u[0], (b[1] - p[1]) / u[1], (b[3] - p[1]) / u[1]]) if (t > 0 && Number.isFinite(t)) { const q: Pt = [p[0] + t * u[0], p[1] + t * u[1]]; if (q[0] >= b[0] - 0.01 && q[0] <= b[2] + 0.01 && q[1] >= b[1] - 0.01 && q[1] <= b[3] + 0.01) r = Math.max(r, t); }
    return [p[0] + (r + gap) * u[0], p[1] + (r + gap) * u[1]];
  };
  // three rules the checks judge that the route costs below do not see, measured as check_rules.py measures them, only for
  // a route that could still be kept (cheaper without them than the best so far): a body that runs close beside a bond's
  // line, nearly parallel to it (_runs_along), a route over the outline of a hashed bond's strokes (_hash_hulls), and a
  // head in a forming-bond gap nearer to a third atom of its panel than to both atoms of the gap (det_arrows_ends).  The
  // first two are contacts (overlap_arrow_bond): a route that touches ink already breaks that rule
  const owners0 = polygonOwners(mol, d0, cls);
  const bondAxes: {atoms: number[]; p: Pt; q: Pt; box: Box}[] = [];
  const strokesOf = new Map<number, Pt[][]>(), bondInk = new Map<number, Pt[][]>();
  d0.polygons.forEach((poly: Pt[], k: number) => {
    const bi = owners0[k];
    if (cls[k] !== 'bond' || bi < 0 || mol.bonds[bi].type === HBOND) return;
    bondInk.set(bi, [...(bondInk.get(bi) ?? []), poly]);
    if (mol.bonds[bi].stereo === 6) strokesOf.set(bi, [...(strokesOf.get(bi) ?? []), poly]);
    const ax = axisOf(poly);
    if (ax) bondAxes.push({atoms: mol.bonds[bi].atoms, p: ax[0], q: ax[1], box: [Math.min(ax[0][0], ax[1][0]), Math.min(ax[0][1], ax[1][1]), Math.max(ax[0][0], ax[1][0]), Math.max(ax[0][1], ax[1][1])]});
  });
  const hashHulls = [...strokesOf].filter(([, list]) => list.length >= 2).map(([bi, list]) => {
    const hull = convexHull(list.flat());
    return {atoms: mol.bonds[bi].atoms as number[], hull, box: union(hull.map((v) => [v[0], v[1], v[0], v[1]] as Box))!};
  });
  const symbolInk = (i: number): Box | null => {
    const own = pcs[i].filter((q) => !q.sign && q.text === mol.atoms[i].label);
    return own.length ? own.reduce((a, b) => (boxDist(px[i], a.ink) <= boxDist(px[i], b.ink) ? a : b)).ink : union(pcs[i].filter((q) => !q.sign).map((q) => q.ink));
  };
  const moreBroken = routeChecks(bondAxes, hashHulls, px, mol.atoms, job.refs, symbolInk);
  // an arrow must point at (or start from) the atom's symbol, not its charge
  const chargeOf = (i: number): Box[] => [...pcs[i].filter((p) => p.sign).map((p) => p.box), ...rings.filter((e: any) => e.atom === i).map(ringBox)];
  const symbolOf = (i: number): Box[] => pcs[i].filter((p) => !p.sign).map((p) => p.box);
  const chargeAmbiguity = (p: Pt, atom: number): number => {
    const cs = chargeOf(atom), ss = symbolOf(atom);
    if (!cs.length) return 0;
    const dC = Math.min(...cs.map((c) => boxDist(p, c))), dS = ss.length ? Math.min(...ss.map((c) => boxDist(p, c))) : dist(p, px[atom]);
    return (dC < 20 ? (20 - dC) * 25 : 0) + (dC < dS + 6 ? 500 : 0);
  };
  const bondIndex = (i: number, j: number) => mol.bonds.findIndex((b: any) => b.type !== HBOND && b.atoms.includes(i) && b.atoms.includes(j));
  // the middle of a bond's drawn line, as a fraction from its stored first atom: the line stops a label margin short of
  // each labeled end's letters (check_rules.py _drawn_segment reads it the same way); an unlabeled bond, the visible part
  // the drawn lines of a bond: its label margins cut, each line of a double or triple bond at its offset
  const cuts = new Map<number, {left: number; right: number; span: number; middle: number}>();
  const lineRange = (bi: number) => {
    const cached = cuts.get(bi);
    if (cached) return cached;
    const b = mol.bonds[bi], p = px[b.atoms[0]], q = px[b.atoms[1]];
    const cut = (i: number, from: Pt, to: Pt): number => {
      const boxes = pcs[i].filter((x) => !x.sign).map((x) => x.box);
      let t = 0;
      while (boxes.length && t < 1 && Math.min(...boxes.map((bx) => boxDist([from[0] + (to[0] - from[0]) * t, from[1] + (to[1] - from[1]) * t], bx))) <= f.margin) t += 0.01;
      return t;
    };
    const left = cut(b.atoms[0], p, q), right = cut(b.atoms[1], q, p);
    // For bare ends only the span and midpoint use the rendered ink.
    const bare = !atomBox(b.atoms[0]) && !atomBox(b.atoms[1]);
    const v = bare ? bondVisible(mol, d0, ctx, cls, bi) : null;
    const span = bare ? (v ? (v.s1 - v.s0) / v.len : 1) : Math.max(0.05, 1 - left - right);
    const middle = bare ? (v ? (v.s0 + v.s1) / 2 / v.len : 0.5) : (left + 1 - right) / 2;
    const range = {left, right, span, middle};
    cuts.set(bi, range);
    return range;
  };
  const drawnLines = (bi: number): [Pt, Pt][] => {
    const b = mol.bonds[bi], p = px[b.atoms[0]], q = px[b.atoms[1]], dx = q[0] - p[0], dy = q[1] - p[1], len = Math.hypot(dx, dy) || 1;
    const {left, right} = lineRange(bi);
    const t0 = left, t1 = 1 - right, n: Pt = [-dy / len, dx / len], sd = d0.sides?.[bi] ?? 0;
    const offs = b.type === 2 ? (sd ? [0, sd * f.spacing] : [-f.spacing / 2, f.spacing / 2]) : b.type === 3 ? [0, -f.spacing, f.spacing] : [0];
    return offs.map((o) => [[p[0] + dx * t0 + n[0] * o, p[1] + dy * t0 + n[1] * o], [p[0] + dx * t1 + n[0] * o, p[1] + dy * t1 + n[1] * o]] as [Pt, Pt]);
  };
  // the center line of a bond as drawn, its label margins cut (check_rules.py _drawn_segment)
  const drawnAxis = (bi: number): [Pt, Pt] => {
    const b = mol.bonds[bi], p = px[b.atoms[0]], q = px[b.atoms[1]], dx = q[0] - p[0], dy = q[1] - p[1], {left, right} = lineRange(bi);
    return [[p[0] + dx * left, p[1] + dy * left], [p[0] + dx * (1 - right), p[1] + dy * (1 - right)]];
  };
  // These lines do not change when the same endpoint tries another bend.
  const linesAt = new Map<number, [Pt, Pt][]>();
  const headOnBond = (atom: number, head: Pt[]) => {
    let lines = linesAt.get(atom);
    if (!lines) {
      lines = mol.bonds.flatMap((b: any, bi: number) => b.type !== HBOND && b.atoms.includes(atom) ? drawnLines(bi) : []);
      linesAt.set(atom, lines!);
    }
    const clear = R.HEAD_BOND_PT * ctx.pt + 0.02;
    for (let j = 0; j < head.length; j++) {
      const p = head[j], q = head[(j + 1) % head.length], m = Math.max(1, Math.ceil(dist(p, q)));
      for (let k = 0; k <= m; k++) {
        const x: Pt = [p[0] + (q[0] - p[0]) * k / m, p[1] + (q[1] - p[1]) * k / m];
        for (const [u, v] of lines!) if (segDist(x, u, v) - f.line / 2 < clear) return true;
      }
    }
    return false;
  };
  const lineSpan = (bi: number) => lineRange(bi).span;
  const lineMiddle = (bi: number) => lineRange(bi).middle;
  const bondEnd = (bi: number, t: number, side: number, extra: number): Pt => {
    // t runs from the bond's stored first atom; the side of a double bond's second line (d0.sides) is relative to that order
    const b = mol.bonds[bi], p = px[b.atoms[0]], q = px[b.atoms[1]], dx = q[0] - p[0], dy = q[1] - p[1], len = Math.hypot(dx, dy);
    const n: Pt = [-dy / len, dx / len], s = d0.sides?.[bi] ?? 0;
    const lines = b.type === 2 ? (s ? [0, s * f.spacing] : [-f.spacing / 2, f.spacing / 2]) : b.type === 3 ? [0, -f.spacing, f.spacing] : [0];
    const off = (side > 0 ? Math.max(...lines) : Math.min(...lines)) + side * (f.line / 2 + extra);
    return [p[0] + dx * t + n[0] * off, p[1] + dy * t + n[1] * off];
  };
  // an end nearer to some other atom or bond than to its own target is misleading
  const site = (j: number, p: Pt) => { const b = atomBox(j); return b ? boxDist(p, b) : dist(p, px[j]); };
  const siteBoxes = px.map((q, j) => atomBox(j) ?? [q[0], q[1], q[0], q[1]] as Box);
  const aimMargin = (p: Pt, end: End) => {
    const members = new Set(end.atoms);
    const mine = end.kind === 'atom' ? site(end.atoms[0], p) : end.kind === 'gap' ? Math.min(site(end.atoms[0], p), site(end.atoms[1], p))
      : segDist(p, px[end.atoms[0]], px[end.atoms[1]]);
    // The aim penalty is zero once all competitors are at least six pixels farther.
    let others = Math.min(1e9, mine + 6);
    siteBoxes.forEach((b, j) => {
      if (!beyond(p, b, others) && !members.has(j)) others = Math.min(others, site(j, p));
    });
    if (end.kind !== 'gap') mol.bonds.forEach((b: any) => { if (b.type === HBOND || b.atoms.some((x: number) => members.has(x))) return; others = Math.min(others, segDist(p, px[b.atoms[0]], px[b.atoms[1]])); });
    return {mine, others};
  };
  const aim = (p: Pt, end: End) => { const m = aimMargin(p, end); return m.others < m.mine + 6 ? 600 + (m.mine + 6 - m.others) * 30 : 0; };
  // the end must read as what was asked (readEnd, the reading the report gives), an atom end with some room to spare
  // from reading as a bond beside it (the atom's own bonds included)
  const sideHasPair = (p: Pt, end: End) => end.kind === 'atom' && d0.electrons.some((e: any) =>
    e.atom === end.atoms[0] && (e.key?.startsWith('pair') || e.key?.startsWith('radical')) && dist(p, e.at) <= PAIR_GAP + .1);
  const misread = (p: Pt, end: End) => {
    if (end.kind === 'gap' || sideHasPair(p, end)) return 0;
    const r = readEnd(mol, px, atomBox, p, d0, cls);
    if (end.kind === 'atom') {
      const j = end.atoms[0];
      return (r.kind !== 'atom' || r.atom !== j ? 600 : 0) + (r.center !== j ? 600 : 0) + (r.middle && r.dB < r.dA + 4 ? (r.dA + 4 - r.dB) * 30 : 0);
    }
    // a bond end that reads as something else fails arrows_ends with no automatic remedy, and so may one on the edge of
    // the middle that reads as the bond (BOND_END_EDGE inside 0.2 to 0.8 of it), where the glyphs of another platform's
    // font or the rounding of the drawn path move it out: both cost more than a cramped tail (600 + the missing margin
    // x 30, about 780), whose finding grows the bond
    if (r.kind !== 'bond' || r.bond !== bondIndex(end.atoms[0], end.atoms[1]) || r.along <= R.BOND_MIDDLE[0] || r.along >= R.BOND_MIDDLE[1]) return MISREAD_BOND;
    return r.along < R.BOND_MIDDLE[0] + BOND_END_EDGE || r.along > R.BOND_MIDDLE[1] - BOND_END_EDGE ? MISREAD_EDGE : 0;
  };
  const native = (p: Pt): [number, number] => [p[0] / L, -p[1] / L];
  const radial = (n: number) => Array.from({length: n}, (_, k) => (2 * Math.PI * k) / n);
  const sub2 = (a: Pt, b: Pt): Pt => [a[0] - b[0], a[1] - b[1]];
  const norm = (v: Pt): Pt => { const l = Math.hypot(v[0], v[1]) || 1; return [v[0] / l, v[1] / l]; };
  const angleBetween = (a: Pt, b: Pt) => (Math.acos(Math.max(-1, Math.min(1, a[0] * b[0] + a[1] * b[1]))) * 180) / Math.PI;
  // the point an end aims at: the atom itself, or the nearest point of the bond's axis
  const targetPoint = (end: End, p: Pt): Pt => {
    if (end.kind === 'atom') return px[end.atoms[0]];
    const a = px[end.atoms[0]], b = px[end.atoms[1]], dx = b[0] - a[0], dy = b[1] - a[1], l2 = dx * dx + dy * dy;
    const t = Math.max(0, Math.min(1, ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / (l2 || 1)));
    return [a[0] + t * dx, a[1] + t * dy];
  };
  const HEAD_DEV = 25;                        // degrees: a head turned further from its target (an atom: its center) costs
  const HOOK_DEV = 55;                        // degrees: a bond's electrons onto its own atom arrive this near the bond's direction
  const T_OFF = 120;                          // cost per bond length a bond end lies off the middle of the bond's visible line
  const MEET = 0.1;                            // bond lengths: the second fishhook of a forming bond ends this near the first's head
  const MEET_FREE = 0.3;                       // bond lengths around that head where the first fishhook is no obstacle
  const BARE_HEAD_GAP = 0.07;                  // bond lengths beyond the 0.08 L around a bare vertex (head 0.15 L from it)
  const BENDS = [0.18, -0.18, 0.3, -0.3, 0.45, -0.45, 0.65, -0.65, 0.9, -0.9, 1.2, -1.2, 1.6, -1.6];
  const ARC_MAX = 1.9;                         // longest route / distance between the ends
  const done: {req: CurvedReq; arrow: any; polys: number[][][]; info: any}[] = [];
  const problems: string[] = [];
  const seatField = seats.length ? new Field(bounds, {boxes: seats.map((b) => pad(b, 2))}) : null;
  const requests: CurvedReq[] = [...(job.curved ?? [])];
  // an arrow from an atom's electrons (its tail fixed beside the dots) goes before one whose head lands on that atom
  // (free to come in from any side), so that head is routed around the tail
  for (let j = 1; j < requests.length; j++) {
    const b = requests[j];
    if (b.src.kind !== 'atom') continue;
    const i = requests.findIndex((a, k) => k < j && a.snk.kind === 'atom' && a.snk.atoms[0] === b.src.atoms[0]);
    if (i >= 0) { requests.splice(j, 1); requests.splice(i, 0, b); }
  }
  if (opts.reverseCurved) requests.reverse();
  // of the two fishhooks of one forming bond, the one from an unpaired-electron dot (short, little room) goes first and
  // the one from a bond (a free arc) meets its tip
  for (let i = 0; i < requests.length; i++) for (let j = i + 1; j < requests.length; j++) {
    const a = requests[i], b = requests[j];
    if (a.electrons === 1 && b.electrons === 1 && a.snk.kind === 'gap' && b.snk.kind === 'gap' && a.snk.atoms.every((x) => b.snk.atoms.includes(x)) &&
        a.src.kind !== 'atom' && b.src.kind === 'atom') { requests[i] = b; requests[j] = a; }
  }
  for (const req of requests) {
    // the first of the two fishhooks of one forming bond: its head stays near the middle of the gap, where the second
    // meets it tip to tip; it ends off the middle only when no head near the middle can be drawn
    const pairFirst = req.electrons === 1 && req.snk.kind === 'gap' && requests.some((q) => q !== req && q.electrons === 1 &&
      q.snk.kind === 'gap' && req.snk.atoms.every((i) => q.snk.atoms.includes(i)) && !done.some((d) => d.req === q));
    const offMiddle = (end: End, nat: [number, number] | undefined) => {
      if (end.kind !== 'bond' || !nat) return false;
      const bi = bondIndex(end.atoms[0], end.atoms[1]);
      if (bi < 0) return false;
      const tm = lineMiddle(bi);
      const a = px[mol.bonds[bi].atoms[0]], b = px[mol.bonds[bi].atoms[1]], p: Pt = [nat[0] * L, -nat[1] * L];
      const l2 = (b[0] - a[0]) ** 2 + (b[1] - a[1]) ** 2;
      const local = (end === req.src && req.snk.kind === 'atom' && end.atoms.includes(req.snk.atoms[0]))
        || (end === req.snk && req.src.kind === 'atom' && end.atoms.includes(req.src.atoms[0]));
      return !local && l2 > 0 && Math.abs(((p[0] - a[0]) * (b[0] - a[0]) + (p[1] - a[1]) * (b[1] - a[1])) / l2 - tm) > 0.245 * lineSpan(bi);
    };
    // a kept route as it is drawn: a fishhook keeps Octet's own half head, as when it was routed (the saved file reads it
    // back as 'half'; an explicit 'left' reads back as 'left' and fails arrows_head)
    const keptArrow = (k: any, id = 0): any => {
      const arrow: any = {id, kind: req.electrons === 1 ? 'fishhook' : 'curved', from: k.from, to: k.to, bend: k.bend, colour: '#000000', start: k.start ?? 'none'};
      if (k.end != null || req.electrons !== 1) arrow.end = k.end ?? 'full';
      return arrow;
    };
    // a kept head at an atom (or at the atom receiving a new bond's pair) that points beside it (more than 45 degrees off
    // the middle of its symbol; check_rules.py _head_beside) is routed again
    const besideHead = (k: any): boolean => {
      const tgt = req.snk.kind === 'atom' && !(req.src.kind === 'bond' && req.src.atoms.includes(req.snk.atoms[0])) ? req.snk.atoms[0]
        : req.snk.receiver;
      if (tgt === undefined) return false;
      const arrow = keptArrow(k);
      const tip: Pt = [k.to[0] * L, -k.to[1] * L];
      const head = drawnShapes(arrow, f, L).find((q) => q.length >= 3 && q.some((v) => dist(v as Pt, tip) < 0.5));
      const rest = head ? head.filter((v) => dist(v as Pt, tip) >= 0.5) : [];
      if (!rest.length) return false;
      const u = norm([tip[0] - rest.reduce((t, v) => t + v[0], 0) / rest.length, tip[1] - rest.reduce((t, v) => t + v[1], 0) / rest.length]);
      const own = pcs[tgt].filter((q) => !q.sign && q.text === mol.atoms[tgt].label);
      const box = own.length ? own.reduce((a, b) => (boxDist(px[tgt], a.ink) <= boxDist(px[tgt], b.ink) ? a : b)).ink : null;
      const c: Pt = box ? [(box[0] + box[2]) / 2, (box[1] + box[3]) / 2] : px[tgt];
      if (angleBetween(u, norm(sub2(c, tip))) > R.HEAD_BESIDE_DEG) return true;
      // check_rules.py _reads_as_bond: nearer the middle part of a bond than its atom's symbol unless, carried on, it
      // meets the symbol first; or, missing the symbol, it meets one of the atom's own bonds within a bond length
      const reach = box ? boxDist(tip, box) : dist(tip, px[tgt]);
      let near = -1, nd = 1e9;
      mol.bonds.forEach((b: any, bi: number) => {
        if (b.type === HBOND || b.atoms.some((x: number) => mol.atoms[x].hidden)) return;
        const a0 = px[b.atoms[0]], a1 = px[b.atoms[1]], dx = a1[0] - a0[0], dy = a1[1] - a0[1];
        const t = ((tip[0] - a0[0]) * dx + (tip[1] - a0[1]) * dy) / (dx * dx + dy * dy || 1);
        if (t > R.BOND_MIDDLE[0] && t < R.BOND_MIDDLE[1]) { const d = segDist(tip, a0, a1); if (d < nd) { nd = d; near = bi; } }
      });
      if (near >= 0 && nd < reach) {
        const sb = box ? rayBox(tip, u, box) : null, sl = raySeg(tip, u, px[mol.bonds[near].atoms[0]], px[mol.bonds[near].atoms[1]]);
        if (!(sb !== null && (sl === null || sb < sl))) return true;
      } else if (box && rayBox(tip, u, box) === null)
        for (const b of mol.bonds) {
          if (b.type === HBOND || !b.atoms.includes(tgt) || b.atoms.some((x: number) => mol.atoms[x].hidden)) continue;
          const sl = raySeg(tip, u, px[b.atoms[0]], px[b.atoms[1]]);
          if (sl !== null && sl <= L) return true;
        }
      return false;
    };
    // a kept arrow that touches other ink or letters (its layout may have changed since it was routed), or whose head
    // lies within 3 px of other ink, is routed again
    const tightHead = (k: any): boolean => {
      const arrow = keptArrow(k);
      const tip: Pt = [k.to[0] * L, -k.to[1] * L];
      const shapes = drawnShapes(arrow, f, L);
      const head = shapes.find((q) => q.length >= 3 && q.some((v) => dist(v as Pt, tip) < 0.5));
      const endAtoms = new Set([...req.src.atoms, ...req.snk.atoms]);       // the letters of its own end atoms are its targets
      const fld = new Field(union(shapes.flat().map((v) => [v[0], v[1], v[0], v[1]] as Box)) ?? bounds, {polys: [...basePolys, ...done.flatMap((p) => p.polys)],
        boxes: [...ink0.filter((x) => x.box && !(x.kind === 'label' && x.atoms.some((a) => endAtoms.has(a)))).map((x) => x.box!), ...rings.map(ringBox)]});
      for (const poly of shapes) for (let j = 0; j < poly.length; j++) {
        const p = poly[j] as Pt, q = poly[(j + 1) % poly.length] as Pt, n = Math.max(1, Math.ceil(dist(p, q)));
        for (let k2 = 0; k2 <= n; k2++) if (fld.at([p[0] + (q[0] - p[0]) * k2 / n, p[1] + (q[1] - p[1]) * k2 / n]) < (poly === head ? 3 : 1)) return true;
      }
      return false;
    };
    const kept = opts.fixedCurved?.[req.id];
    const retained = kept && !offMiddle(req.src, kept.from) && !offMiddle(req.snk, kept.to) && !besideHead(kept) && !tightHead(kept) ? kept : undefined;
    if (retained) {
      const arrow = keptArrow(retained, 900 + done.length);
      const path = arrowPath(arrow, L) as Pt[];
      const length = path.slice(1).reduce((sum, p, k) => sum + dist(p, path[k]), 0);
      done.push({req, arrow, polys: drawnShapes(arrow, f, L),
        info: {start: 'retained', end: 'retained', bend: arrow.bend, length_bonds: length / L, chord_bonds: dist(path[0], path[path.length - 1]) / L}});
      continue;
    }
    const repairRequested = opts.repairArrows && (!opts.repairArrowIds || opts.repairArrowIds.includes(req.id));
    // Exhaust the existing route candidates before declaring an arrow undrawable.
    // a first-pass route that breaks a rule is kept aside while the wider repair candidates are tried; the better is taken
    let fallback: any = null;
    for (const repair of repairRequested ? [true] : [false, true]) {
    // never flatter than the first default bend (0.18 of the chord): a flatter arc reads as a straight line
    const autoBends = repair ? [...BENDS, 0.24, -0.24, 0.38, -0.38, 0.52, -0.52,
      ...(req.src.kind === 'atom' ? [.2, .22, .26, .28, .32, .34, .36, .4, .42, .46, .5, .55, .6, .7, .8, .95, 1].flatMap((b) => [b, -b]) : [])] : BENDS;
    // an arrow from one atom to another atom or to the gap between it and another (a proton taken across a hydrogen
    // bond) runs along the hydrogen bond between those two atoms: that line is not its obstacle (check_rules.py
    // _arrow_hbond leaves it out too)
    const pair = req.src.kind === 'atom' && req.snk.kind !== 'bond' ? [...new Set([...req.src.atoms, ...req.snk.atoms])] : [];
    const ownPolys = pair.length === 2 ? ink0.filter((x) => x.poly && !(x.kind === 'hbond' && x.atoms.length === 2
      && x.atoms.every((a) => pair.includes(a)))).map((x) => x.poly!) : basePolys;
    let bases: [Field, Field] = [baseField, baseInk];
    if (ownPolys.length !== basePolys.length) {
      const k = [...pair].sort((x, y) => x - y).join('-');
      if (!ownBase.has(k)) ownBase.set(k, [new Field(bounds, {polys: ownPolys, boxes: textBoxes.map((b) => pad(b, 2))}), new Field(bounds, {polys: ownPolys})]);
      bases = ownBase.get(k)!;
    }
    const clearance = arrowClearance(done.map(fieldOf));
    // the two fishhooks of one forming bond meet tip to tip: the second ends at the head of the first, facing it, and near
    // that head the first is no obstacle (it must still not be touched)
    const mate = req.electrons === 1 && req.snk.kind === 'gap' ? done.find((q) => q.req.electrons === 1 && q.req.snk.kind === 'gap' &&
      req.snk.atoms.every((i) => q.req.snk.atoms.includes(i))) : undefined;
    const meetAt: Pt | null = mate ? [mate.arrow.to[0] * L, -mate.arrow.to[1] * L] : null;
    const matePath = mate ? arrowPath(mate.arrow, L) as Pt[] : [];
    const mateDir: Pt | null = mate ? norm([matePath[matePath.length - 1][0] - matePath[Math.max(0, matePath.length - 3)][0], matePath[matePath.length - 1][1] - matePath[Math.max(0, matePath.length - 3)][1]]) : null;
    const partner = mate ? fieldOf(mate) : undefined;
    const mateClear = R.ARROW_CLEAR_BOND * L + 0.01;  // allow for rounding in the exported SVG
    const gapToMate = mate ? partnerGap(mate.polys as Pt[][], mateClear) : null;
    const headLimit = R.HEADS_APART_BONDS * L + 0.01;  // allow for rounding in the exported SVG
    const heads = crowdingHeads(req, done);
    const gapToShort = heads.short.length ? partnerGap(heads.short, headLimit) : null;
    const gapToAny = heads.any.length ? partnerGap(heads.any, headLimit) : null;
    const omit = (x: number, y: number) => meetAt && Math.hypot(x - meetAt[0], y - meetAt[1]) < MEET_FREE * L ? partner : undefined;
    const at = (p: Pt) => clearance(bases[0], p[0], p[1], omit(p[0], p[1]));
    const inkAtXY = (x: number, y: number) => clearance(bases[1], x, y, omit(x, y));
    // the clearance on the padded scale (letters 2 px larger), carried on toward and into a letter as its true distance less
    // 2 px: it falls as a route comes nearer, so it ranks routes.
    // Only points within two pixels of padded ink need the exact letter
    // distances. Use the signed gaps for both ranking and contact checks.
    let fusedDx = 0, fusedDr = 0;
    const clearRank = (p: Pt, pd: number) => {
      if (pd >= 2) { fusedDx = pd; fusedDr = pd; return; }
      let t = inkAtXY(p[0], p[1]), r = pd;
      // Exact clearance can exceed the padded neighborhood. In that case
      // retain the complete search, including more distant glyphs.
      for (let pass = 0; pass < 2; pass++) {
        for (const b of pass ? textBoxes : nearText(p[0])) {
          const dx = Math.max(b[0] - p[0], p[0] - b[2]), dy = Math.max(b[1] - p[1], p[1] - b[3]), lb = Math.max(dx, dy);
          if (lb >= t && lb - 2 >= r) continue;
          const v = dx > 0 || dy > 0 ? Math.hypot(Math.max(dx, 0), Math.max(dy, 0)) : Math.max(dx, dy);
          t = Math.min(t, v);
          const d = v - 2;
          if (d < r) r = d;
        }
        if (t <= textReach) break;
      }
      fusedDx = t; fusedDr = r;
    };
    type Cand = {p: Pt; tag: string; t: number; tm: number; ex: number; atom?: number; pen: number; fail?: number};
    const toward = unpairedTarget(req, pairFirst || !!mate);
    const ends = (side: End, gapAtom: number, extras: number[]): Cand[] => {
      const out: Cand[] = [];
      if (side.kind === 'atom') {
        const pairs = side === req.src ? d0.electrons.filter((e: any) => e.atom === side.atoms[0] && e.key?.startsWith(req.electrons === 1 ? 'radical' : 'pair') &&
          done.filter((p) => p.req.src.kind === 'atom' && p.req.src.atoms[0] === e.atom && p.req.electrons === req.electrons && p.info.start.split(':')[0] === e.key).length < (e.multiplier ?? 1)) : [];
        if (pairs.length) {
          const target = targetPoint(req.snk, px[side.atoms[0]]);
          for (const pair of pairs) {
            const outward = norm(sub2(pair.at, px[side.atoms[0]]));
            const directions: Pt[] = req.electrons === 1 ? [outward, ...radial(12).map((a): Pt => [Math.cos(a), Math.sin(a)])] : [outward];
            directions.forEach((u, k) => {
              const p: Pt = [pair.at[0] + PAIR_GAP * u[0], pair.at[1] + PAIR_GAP * u[1]];
              out.push({p, tag: pair.key + (req.electrons === 1 ? ':' + k : ''), t: 0.5, tm: 0.5, ex: 0, atom: side.atoms[0], pen: aim(p, side) + misread(p, side) + angDiff(pageDeg(px[side.atoms[0]], pair.at), pageDeg(px[side.atoms[0]], target))});
            });
          }
          return out;
        }
        // a head that points at a bare vertex ends close to it: there is no letter to point at
        const bareHead = side === req.snk && !atomBox(side.atoms[0]);
        for (const gap of (bareHead ? (repair ? [BARE_HEAD_GAP * L, 0.1 * L, 0.13 * L, 0.16 * L] : [BARE_HEAD_GAP * L]) : repair ? [gapAtom, 0.1 * L, 0.25 * L] : [gapAtom])) for (const ang of radial(repair ? 48 : 24)) { const p = boundary(side.atoms[0], ang, gap); out.push({p, tag: `a${Math.round((ang * 180) / Math.PI)}${repair ? ':' + gap : ''}`, t: 0.5, tm: 0.5, ex: 0, atom: side.atoms[0], pen: aim(p, side) + misread(p, side) + besideMates(side.atoms[0], p)}); }
        return out;
      }
      if (side.kind === 'gap') {
        const a = px[side.atoms[0]], b = px[side.atoms[1]], dx = b[0] - a[0], dy = b[1] - a[1], len = Math.hypot(dx, dy) || 1;
        // an electron pair that makes a new bond: the head reaches the atom that receives it
        if (side.receiver !== undefined) {
          const asAtom: End = {kind: 'atom', atoms: [side.receiver]};
          // a bare receiving vertex: in repair, heads may also end a little farther out, clear of its bonds (still within
          // check_rules.py BARE_HEAD_REACH)
          const gaps = atomBox(side.receiver) ? [gapAtom] : repair ? [BARE_HEAD_GAP * L, 0.1 * L, 0.13 * L, 0.16 * L] : [BARE_HEAD_GAP * L];
          for (const gapR of gaps) for (const ang of radial(repair ? 48 : 24)) { const p = boundary(side.receiver, ang, gapR); out.push({p, tag: `to-atom a${Math.round((ang * 180) / Math.PI)}${gapR !== gaps[0] ? ':' + (gapR / L).toFixed(2) : ''}`, t: .5, tm: .5, ex: 0, atom: side.receiver, pen: aim(p, asAtom) + misread(p, asAtom) + besideMates(side.receiver, p)}); }
          return out;
        }
        const tm = gapFraction(side, side === req.snk ? toward : undefined);
        const fractions = req.electrons === 1 ? [.5, .45, .55, .3, .7] : [.5, .4, .6, .3, .7, ...(repair ? [.26, .35, .65, .74] : [])];
        const offsets = req.electrons === 1 ? [0, .08 * L, -.08 * L] : [0, .08 * L, -.08 * L, .18 * L, -.18 * L, ...(repair ? [.195 * L, -.195 * L, .199 * L, -.199 * L] : [])];
        const meet = (p: Pt) => (meetAt ? Math.max(0, dist(p, meetAt) - MEET * L) * 60 : 0);
        for (const t of fractions) for (const off of offsets) {
          const p: Pt = [a[0] + dx * t - dy / len * off, a[1] + dy * t + dx / len * off];
          out.push({p, tag: `gap:${t}:${off}`, t, tm, ex: 0, pen: Math.abs(t - tm) * 60 + (pairFirst && Math.abs(t - .5) > .1 ? 1e5 : 0) + meet(p) + aim(p, side)});
        }
        if (meetAt) for (const r of [.06, .08, .1]) for (const ang of radial(16)) {
          const p: Pt = [meetAt[0] + r * L * Math.cos(ang), meetAt[1] + r * L * Math.sin(ang)];
          // inside the gap's band (check_rules electron_flow: 25-75 % along it, within 0.2 bond of its line)
          const t = ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / (len * len), off = Math.abs((p[0] - a[0]) * dy - (p[1] - a[1]) * dx) / len;
          if (t >= R.GAP_BAND[0] + .03 && t <= R.GAP_BAND[1] - .03 && off <= (R.GAP_BAND_OFF - .03) * L) out.push({p, tag: `meet:${r}:${Math.round((ang * 180) / Math.PI)}`, t, tm: .5, ex: 0, pen: aim(p, side)});
        }
        return out;
      }
      const bi = bondIndex(side.atoms[0], side.atoms[1]);
      if (bi < 0) { problems.push(`arrow ${req.id}: no bond between the atoms of its ${side === req.src ? 'start' : 'end'}`); return out; }
      // the middle of the visible line (a bond that stops at a letter), else the atom-to-atom middle
      const tm = lineMiddle(bi), span = lineSpan(bi);
      // an end outside the middle of the drawn line fails arrows_ends (R.BOND_END_OFF): it costs as much as ink a
      // few px too close (hard), which passes; a short hook from a bond onto its own atom is exempt there and here
      const hookTail = side === req.src && req.snk.kind === 'atom' && side.atoms.includes(req.snk.atoms[0]);
      const hookHead = side === req.snk && req.src.kind === 'atom' && side.atoms.includes(req.src.atoms[0]);
      const band = (t: number) => (!hookTail && !hookHead && Math.abs(t - tm) > (R.BOND_END_OFF - 0.005) * span ? 1 : 0);
      // a tail keeps R.TAIL_MARGIN_PT nearer its own bond's ink than any other bond's ink (arrows_ends): it costs as aim
      // does but is not counted as a broken rule, so that a route breaking a worse one is not preferred; where no tail has
      // the room, the check's finding grows this bond (draw_figure.py ARROW_SEAT_KINDS)
      const others = side === req.src ? [...bondInk].filter(([b]) => b !== bi).flatMap(([, v]) => v) : [];
      const tailLimit = R.TAIL_MARGIN_PT * ctx.pt + 0.01;
      const cramped = (p: Pt) => { if (side !== req.src) return 0; const m = tailMargin(p, bondInk.get(bi) ?? [], others); return m < tailLimit ? 600 + (tailLimit - m) * 30 : 0; };
      // A standard-length bond between two labels has a short visible middle.
      // Keep a positive ink gap while allowing its arrow to read as that bond.
      if (atomBox(side.atoms[0]) && atomBox(side.atoms[1])) extras = [...extras, 0.02 * L, 0.04 * L];
      // the tail or head sits at the middle of the bond's visible line; off it only where the middle is blocked (T_OFF)
      for (const dt of (repair ? [0, -0.04, 0.04, -0.08, 0.08, -0.12, 0.12, -0.16, 0.16, -0.24, 0.24] : [0, -0.04, 0.04, -0.08, 0.08, -0.16, 0.16, -0.24, 0.24])) for (const sd of [1, -1]) for (const ex of (repair ? [...extras, 0.08 * L, 0.1 * L] : extras)) {
        const t = +(tm + dt).toFixed(3), p = bondEnd(bi, t, sd, ex);
        out.push({p, tag: `b t=${t} side=${sd > 0 ? '+' : '-'} off=${(ex / L).toFixed(2)}L`, t, tm, ex, pen: aim(p, side) + misread(p, side) + cramped(p), fail: band(t)});
      }
      return out;
    };
    const matches = (p: Pt, end: End) => { if (end.kind === 'gap' || sideHasPair(p, end)) return true; const r = readEnd(mol, px, atomBox, p, d0, cls); return end.kind === 'atom' ? r.kind === 'atom' && r.atom === end.atoms[0] && r.center === end.atoms[0] : r.kind === 'bond' && r.bond === bondIndex(end.atoms[0], end.atoms[1]); };
    const srcPts = ends(req.src, 0.17 * L, [0.14 * L, 0.2 * L, 0.28 * L]).filter((s) => !repair || matches(s.p, req.src));
    // a head does not end beside a drawn pair (or unpaired electron) of the atom it points at: the dots belong to another arrow
    const headAtPair = (i: number, p: Pt): number => d0.electrons.some((e: any) => e.atom === i && (e.key?.startsWith('pair') || e.key?.startsWith('radical')) &&
      angDiff(pageDeg(px[i], p), pageDeg(px[i], e.at)) < 50) ? 500 : 0;
    const snkPts = ends(req.snk, 0.19 * L, [0.16 * L, 0.22 * L, 0.3 * L]).filter((s) => !repair || matches(s.p, req.snk))
      .map((s) => s.atom === undefined ? s : {...s, pen: s.pen + headAtPair(s.atom, s.p)});
    // Endpoint ownership is independent of the bend and of the opposite end.
    const badStarts = new Set(srcPts.filter(s => !repair && !(req.electrons === 1 && req.src.kind === 'atom') && !matches(s.p, req.src)));
    const badEnds = new Set(snkPts.filter(e => !repair && !matches(e.p, req.snk)));
    const compactHook = req.electrons === 1 && req.src.kind === 'atom' && req.snk.kind === 'gap';
    // a local arrow asked to be short (opts.compactArrows): a bond's electrons moving onto one of its own atoms, or an
    // atom's pair moving into one of its own bonds, drawn as a small hook instead of a wide arc
    const ownEndHook = ((req.src.kind === 'bond' && req.snk.kind === 'atom' && req.src.atoms.includes(req.snk.atoms[0])) ||
      (req.src.kind === 'atom' && req.snk.kind === 'bond' && req.snk.atoms.includes(req.src.atoms[0]))) &&
      (opts.compactArrows ?? []).includes(req.id);
    const minLen = (compactHook || ownEndHook ? 0.45 : 0.62) * L, kind = req.electrons === 1 ? 'fishhook' : 'curved';
    // a bond's electrons moving to a neighboring bond of the same atom: a short arrow in the angle between them is natural
    const tight = req.src.kind === 'bond' && req.snk.kind === 'bond' && req.src.atoms.some((x) => req.snk.atoms.includes(x));
    const localPair = req.src.kind === 'bond' && req.snk.kind === 'atom' && req.src.atoms.includes(req.snk.atoms[0]) ? req.src.atoms
      : req.src.kind === 'atom' && req.snk.kind === 'bond' && req.snk.atoms.includes(req.src.atoms[0]) ? req.snk.atoms : null;
    const localBond: Pt | null = localPair ? [(px[localPair[0]][0] + px[localPair[1]][0]) / 2, (px[localPair[0]][1] + px[localPair[1]][1]) / 2] : null;
    // such an arrow starts in the angle between the two bonds (a tail beyond its own bond reads as from elsewhere: a
    // rule, check_rules.py arrows_ends); where
    // that angle is blocked it may go round the far end of the target bond, its head on the other side of that bond
    // near the shared atom (tail and head on the two sides of the target bond's line: up to R.WRAP_RATIO_MAX)
    const pivot = tight ? req.src.atoms.find((x) => req.snk.atoms.includes(x))! : -1;
    const srcFar = tight ? req.src.atoms.find((x) => x !== pivot)! : -1, snkFar = tight ? req.snk.atoms.find((x) => x !== pivot)! : -1;
    const lineSide = (a: number, b: number, q: Pt) => Math.sign((px[b][0] - px[a][0]) * (q[1] - px[a][1]) - (px[b][1] - px[a][1]) * (q[0] - px[a][0]));
    const wishLen = (tight ? 0.6 : ownEndHook ? 0.5 : 0.85) * L, wishChord = (tight ? 0.5 : ownEndHook ? 0.35 : 0.8) * L;
    // The ends come from the cost without the numbers' seats (an arrow end never moves for a number); among the routes
    // with those two ends, the bend that keeps off the seats is taken.
    let bestFree: any = null;
    const withEnds = new Map<string, any>();
    const consider = (cand: any) => {
      if (betterRoute(cand, bestFree)) bestFree = cand;
      const other = withEnds.get(cand.key);
      if (betterRoute(cand, other, true)) withEnds.set(cand.key, cand);
    };
    for (const bends of typeof req.bend === 'number' ? [[req.bend], autoBends] : [autoBends]) {
    const bendMin = Math.min(...bends.map((b) => Math.abs(b)));
    for (const s of srcPts) for (const e of snkPts) {
      const chord = dist(s.p, e.p);
      // a short local hook keeps at least the ends' distance of the shortest one that still reads as an arrow (0.42 L;
      // a tighter curl hides its line behind the head)
      if (chord < (compactHook ? 0.12 : ownEndHook ? 0.42 : 0.28) * L || (!repair && chord > 3.2 * L)) continue;
      const amb = (s.atom !== undefined ? chargeAmbiguity(s.p, s.atom) : 0) + (e.atom !== undefined ? chargeAmbiguity(e.p, e.atom) : 0);
      const key = s.tag + '|' + e.tag;
      // The part of the cost known before a route is traced: the gap at its two end points (its first and last points,
      // as arrowPath makes them), the ends' terms, the chord and the bend, summed in the cost's order; the cost only adds
      // terms >= 0 to them.  Ends (with the smallest bend) or a bend already past the best route plus a seat's full cost
      // are never taken and are not traced (the bound of the centerline test below).
      const nFrom = native(s.p), nTo = native(e.p), endGap = Math.min(at([nFrom[0] * L, -nFrom[1] * L]), at([nTo[0] * L, -nTo[1] * L]));
      // a bond's electrons onto one of its own atoms: past 70 degrees from the bond it breaks a rule, past HOOK_DEV it costs
      const ownHook = req.src.kind === 'bond' && e.atom !== undefined && req.src.atoms.includes(e.atom);
      const hookAngle = ownHook ? angleBetween(norm(sub2(px[req.src.atoms.find(x => x !== e.atom)!], px[e.atom!])),
                                                norm(sub2(e.p, px[e.atom!]))) : 0;
      const badHook = hookAngle > R.HOOK_DEV_MAX;
      const around = Math.max(0, hookAngle - HOOK_DEV) * 30;
      const misread = badStarts.has(s) || badEnds.has(e);
      const wraps = tight && lineSide(pivot, snkFar, s.p) * lineSide(pivot, snkFar, e.p) < 0;
      const tailAway = tight && lineSide(pivot, srcFar, s.p) * lineSide(pivot, srcFar, px[snkFar]) < 0;
      const ratioMax = wraps ? R.WRAP_RATIO_MAX : R.ARC_RATIO_MAX;
      const apart = !!meetAt && dist(e.p, meetAt) > R.MEET_BONDS * L;
      const offCenter = !!(s.fail || e.fail);
      const endCount = Number(misread) + Number(apart) + Number(offCenter) + Number(badHook) + Number(tailAway);
      const pre = (endGap < 5.5 ? (5.5 - endGap) * 1e4 : 0) + around + amb + s.pen + e.pen + Math.max(0, wishChord - chord) * 2.5;
      const preEx = (s.ex + e.ex) * 1.2, preT = (Math.abs(s.t - s.tm) + Math.abs(e.t - e.tm)) * T_OFF;
      const known = (b: number) => pre + b * 18 + preEx + preT;
      if (known(bendMin) > routeLimit(endCount, bestFree, !!seatField)) continue;
      for (const bend of bends) {
        if (known(Math.abs(bend)) > routeLimit(endCount, bestFree, !!seatField)) continue;
        const a: any = {id: 900 + done.length, kind, from: native(s.p), to: native(e.p), bend, colour: '#000000'};
        if (kind === 'curved') { a.start = 'none'; a.end = 'full'; }
        const path = arrowPath(a, L) as Pt[];
        let len = 0; for (let k = 1; k < path.length; k++) len += dist(path[k - 1], path[k]);
        if (len < minLen) continue;
        if ((repair || req.snk.kind === 'gap') && len > (wraps ? ratioMax : 2) * chord) continue;
        // the side of a local arrow and a loop are known from the path alone (the same terms as the cost below)
        const midW = path[Math.floor(path.length / 2)], halfW: Pt = [(s.p[0] + e.p[0]) / 2, (s.p[1] + e.p[1]) / 2];
        const pivotW = tight ? px[req.src.atoms.find((x) => req.snk.atoms.includes(x))!] : null;
        const sideW = (q: Pt) => (e.p[0] - s.p[0]) * (q[1] - s.p[1]) - (e.p[1] - s.p[1]) * (q[0] - s.p[0]);
        const wrongW = (pivotW && (midW[0] - halfW[0]) * (pivotW[0] - halfW[0]) + (midW[1] - halfW[1]) * (pivotW[1] - halfW[1]) > 0 ? 1e6 : 0)
          + (localBond && sideW(midW) * sideW(localBond) > 0 ? 1e6 : 0);
        const isLoop = len > ratioMax * chord;
        const count = endCount + Number(isLoop);
        const lim = routeLimit(count, bestFree, !!seatField);
        if (around + wrongW > lim) continue;
        const polys = drawnShapes(a, f, L);
        // the head is measured along its edges (a corner-only sample misses an edge lying on a bond)
        const headPoly = polys.find((q) => q.length >= 3 && q.some((v) => dist(v as Pt, e.p) < 0.1));
        // as check_rules.py _arrow_crossings judges it: the body may cross a plain bond's or a hydrogen bond's line once,
        // through its middle (a quarter of it from either atom), at 30 degrees or more, no letter within 2 pt; the
        // contact there is not a touch, only a small cost (a route that need not cross is still preferred)
        const headLen = headPoly ? Math.max(...headPoly.map((v) => dist(v as Pt, e.p))) : 0;
        const body = path.filter((p) => dist(p, e.p) > headLen);
        const crossAt: {x: Pt; r: number; p: Pt; q: Pt}[] = [];
        let crossCost = 0;
        // (only the lines whose box meets the body's box can cross it)
        let bx0 = Infinity, bx1 = -Infinity, by0 = Infinity, by1 = -Infinity;
        for (const p of body) { if (p[0] < bx0) bx0 = p[0]; if (p[0] > bx1) bx1 = p[0]; if (p[1] < by0) by0 = p[1]; if (p[1] > by1) by1 = p[1]; }
        for (const ln of crossLines) {
          if (ln.x1 < bx0 || ln.x0 > bx1 || ln.y1 < by0 || ln.y0 > by1) continue;
          const hits: {t: number; ang: number; x: Pt}[] = [];
          const e0 = ln.q[0] - ln.p[0], e1 = ln.q[1] - ln.p[1];
          for (let k = 1; k < body.length; k++) {
            const u = body[k - 1], v = body[k], a0 = v[0] - u[0], a1 = v[1] - u[1], den = a0 * e1 - a1 * e0;
            if (Math.abs(den) < 1e-9) continue;
            const w0 = ln.p[0] - u[0], w1 = ln.p[1] - u[1], s1 = (w0 * e1 - w1 * e0) / den, t = (w0 * a1 - w1 * a0) / den;
            if (s1 < 0 || s1 >= 1 || t <= 0 || t >= 1) continue;
            const c = Math.abs(a0 * e0 + a1 * e1) / ((Math.hypot(a0, a1) * Math.hypot(e0, e1)) || 1);
            hits.push({t, ang: (Math.acos(Math.min(1, c)) * 180) / Math.PI, x: [u[0] + s1 * a0, u[1] + s1 * a1]});
          }
          if (hits.length !== 1) continue;
          const {t, ang, x} = hits[0];
          if (t < R.CROSS_END || t > 1 - R.CROSS_END || ang < R.CROSS_DEG || textBoxes.some((b) => !beyond(x, b, R.CROSS_TEXT_PT * ctx.pt) && boxDist(x, b) < R.CROSS_TEXT_PT * ctx.pt)) continue;
          crossAt.push({x, r: (2 / Math.sin((ang * Math.PI) / 180) + 2) * ctx.pt, p: ln.p, q: ln.q});
          crossCost += ln.hb ? 60 : 120;
        }
        // such an arrow leaves its bond from the side facing the target bond: its tail on that side and its body not
        // across that bond's drawn line (check_rules.py arrows_ends 'tail outside angle')
        let tailOut = tailAway;
        if (tight && !tailOut) {
          const [p0, q0] = drawnAxis(bondIndex(req.src.atoms[0], req.src.atoms[1])), e0 = q0[0] - p0[0], e1 = q0[1] - p0[1];
          for (let k = 1; k < body.length && !tailOut; k++) {
            const u = body[k - 1], v = body[k], a0 = v[0] - u[0], a1 = v[1] - u[1], den = a0 * e1 - a1 * e0;
            if (Math.abs(den) < 1e-9) continue;
            const w0 = p0[0] - u[0], w1 = p0[1] - u[1], s1 = (w0 * e1 - w1 * e0) / den, t = (w0 * a1 - w1 * a0) / den;
            tailOut = s1 >= 0 && s1 < 1 && t > 0 && t < 1;
          }
        }
        // near a clean crossing a sample whose nearest ink is the crossed line itself is no contact; any other ink there
        // (another arrow, a charge ring, a letter) still is (check_rules.py exempts that one bond only)
        const crossing = (q: Pt, dd: number) => crossAt.some((c) => dist(q, c.x) <= c.r && dd >= segDist(q, c.p, c.q) - f.line / 2 - 1);
        // Measure the centerline once for both bounds and the final cost.
        // Save its soft penalties in path order: the edges are added first.
        const exempt = (p: Pt) => dist(p, s.p) < 0.17 * L || dist(p, e.p) < 0.17 * L;
        let lineWorst = 1e9, lineExact = 1e9, lineSoft = 0, exceeded = false;
        const penalties: number[] = [];
        for (const p of path) {
          const pd = at(p);
          clearRank(p, pd);
          if (!crossAt.length || !crossing(p, fusedDx)) {
            if (fusedDr < lineWorst) lineWorst = fusedDr;
            if (fusedDx < lineExact) lineExact = fusedDx;
            if (lineWorst < 5.5 && (5.5 - lineWorst) * 1e4 > lim) { exceeded = true; break; }
          }
          if (pd < 8 && !exempt(p)) {
            const penalty = (8 - pd) * 0.5;
            penalties.push(penalty);
            lineSoft += penalty;
          }
        }
        if (exceeded) continue;
        // an arc, not a loop: a route much longer than the distance between its ends reads as a loop (check_rules.py
        // arrows_shape allows 2.0 times); it is taken only when nothing else is left
        const loop = !wraps && len > ARC_MAX * chord ? 300 + (len / chord - ARC_MAX) * 200 : 0;
        // the same bound with what the centerline alone gives (its gaps and softness, the length terms), in the cost's order
        if (bestFree) {
          if (around + wrongW + (lineWorst < 5.5 ? (5.5 - lineWorst) * 1e4 : 0) + amb + loop + s.pen + e.pen + lineSoft * 20 + len * 0.04 + Math.max(0, wishLen - len) * 1.5
            + Math.max(0, wishChord - chord) * 2.5 + Math.abs(bend) * 18 + (s.ex + e.ex) * 1.2 + (Math.abs(s.t - s.tm) + Math.abs(e.t - e.tm)) * T_OFF > lim) continue;
        }
        // the head's clearance is its own term: a head on a bond (check_rules.py _head_on_bond) costs even where another
        // part of the arrow is already tight
        let worst = 1e9, headWorst = 1e9, soft = 0, worstExact = 1e9, headExact = 1e9;
        // every term of the cost is >= 0: the terms known before sampling, with the gaps and softness measured so far, are a
        // lower bound of it, and a route already past the best one (with a seat's full cost) is left as soon as it shows
        const known0 = crossCost + wrongW + around + amb + loop + s.pen + e.pen + len * 0.04 + Math.max(0, wishLen - len) * 1.5
          + Math.max(0, wishChord - chord) * 2.5 + Math.abs(bend) * 18 + (s.ex + e.ex) * 1.2 + (Math.abs(s.t - s.tm) + Math.abs(e.t - e.tm)) * T_OFF;
        const past = () => known0 + (worst < 5.5 ? (5.5 - worst) * 1e4 : 0) + (headWorst < 5.5 ? (5.5 - headWorst) * 1e4 : 0)
          + soft * 20 > (Math.min(worstExact, headExact) < 1 ? routeLimit(count + 1, bestFree, !!seatField) : lim);
        for (const poly of polys) for (let j = 0; j < poly.length; j++) {
          const p = poly[j] as Pt, q = poly[(j + 1) % poly.length] as Pt;
          // every edge every 2 px (1 px on the head): a corner-only sample misses a hydrogen bond's dot under an edge
          const count = Math.max(1, Math.ceil(dist(p, q) / (poly === headPoly ? 1 : 2)));
          for (let k = 0; k < count; k++) {
            const sample: Pt = [p[0] + (q[0] - p[0]) * k / count, p[1] + (q[1] - p[1]) * k / count];
            const pd = at(sample);
            clearRank(sample, pd);
            const dx = fusedDx, dr = fusedDr;
            if (poly === headPoly) { if (dr < headWorst) headWorst = dr; if (dx < headExact) headExact = dx; }
            else if ((dr < worst || dx < worstExact) && !(crossAt.length && crossing(sample, dx))) { if (dr < worst) worst = dr; if (dx < worstExact) worstExact = dx; }
            if (pd < 8 && !exempt(sample)) soft += (8 - pd) / count;
          }
        }
        if (lineWorst < worst) worst = lineWorst;
        if (lineExact < worstExact) worstExact = lineExact;
        for (const penalty of penalties) soft += penalty;
        if (bestFree && past()) continue;
        // ink under the body or inside the head, between their edges (a hydrogen bond's dot, 0.3 pt across), is missed
        // by the edge samples, but check_rules.py sees it: the centerline every 1 px less half the line (not its first
        // 3 px, at the arrow's own source) and the inside of the head every 1 px, against the drawn ink alone (letters
        // are boxes on the edge samples, so the set gap between a head and its atom's letter is not a contact)
        let gone = false;
        for (let k = 1; k < path.length && !gone; k++) {
          const p0 = path[k - 1], p1 = path[k], n = Math.ceil(dist(p0, p1));
          for (let j = 0; j < n; j++) {
            const qx = p0[0] + (p1[0] - p0[0]) * j / n, qy = p0[1] + (p1[1] - p0[1]) * j / n;
            if (Math.hypot(qx - path[0][0], qy - path[0][1]) < 3) continue;
            const dd = inkAtXY(qx, qy) - f.line / 2;
            if ((dd < worst || dd < worstExact) && !(crossAt.length && crossing([qx, qy], dd))) { if (dd < worst) worst = dd; if (dd < worstExact) worstExact = dd; }
          }
          if (bestFree && past()) gone = true;
        }
        if (gone) continue;
        if (headPoly) {
          const hx = headPoly.map((v) => v[0]), hy = headPoly.map((v) => v[1]), hx1 = Math.max(...hx), hy1 = Math.max(...hy), hy0 = Math.floor(Math.min(...hy));
          const hxa = Math.floor(Math.min(...hx)), nh = headPoly.length, xs: number[] = [];
          for (let y = hy0; y <= hy1; y++) {
            xs.length = 0;
            for (let a = 0, b = nh - 1; a < nh; b = a++) {
              const [xa, ya] = headPoly[a], [xb, yb] = headPoly[b];
              if ((ya > y) !== (yb > y)) xs.push(((xb - xa) * (y - ya)) / (yb - ya) + xa);
            }
            if (!xs.length) continue;
            xs.sort((u, v) => u - v);
            // pixel x is inside when an odd number of crossings lie past it (x < crossing)
            for (let x = hxa, k = 0; x <= hx1; x++) {
              while (k < xs.length && xs[k] <= x) k++;
              if ((xs.length - k) % 2 === 1) { const dd = inkAtXY(x, y); if (dd < headWorst) headWorst = dd; if (dd < headExact) headExact = dd; }
            }
          }
        }
        // the second fishhook of a forming bond does not touch the first, and its head faces the first's head
        const mateGap = gapToMate ? gapToMate(polys as Pt[][]) : mateClear;
        const nP = path.length, uIn = norm([path[nP - 1][0] - path[Math.max(0, nP - 3)][0], path[nP - 1][1] - path[Math.max(0, nP - 3)][1]]);
        const facing = mateDir ? Math.max(0, uIn[0] * mateDir[0] + uIn[1] * mateDir[1] + 0.5) * 400 : 0;
        const touchMate = (mateClear - mateGap) * 1e4;
        const headsGap = !headPoly ? headLimit : Math.min(gapToAny ? gapToAny([headPoly as Pt[]]) : headLimit,
          gapToShort && chord < R.SHORT_ARC_BONDS * L ? gapToShort([headPoly as Pt[]]) : headLimit);
        const crowdHeads = (headLimit - headsGap) * 1e4;
        // the end points must keep a visible gap (>= 5 px) to the nearest ink, and so must the rest
        const hard = (worst < 5.5 ? (5.5 - worst) * 1e4 : 0) + (headWorst < 5.5 ? (5.5 - headWorst) * 1e4 : 0);
        worst = Math.min(worst, headWorst);
        const prev = withEnds.get(key);
        // a number's seat costs only where the arrow's body crosses it, not near its ends (an arrow end never moves for a number)
        let seat = 0;
        if (seatField) { let m = 1e9; for (const poly of polys) for (const p of poly) if (dist(p as Pt, s.p) > 0.45 * L && dist(p as Pt, e.p) > 0.45 * L) m = Math.min(m, seatField.at(p as Pt)); if (m < 4) seat = 60 + (4 - m) * 10; }
        // the head points at its target (an atom's center, or the nearest point of a bond's axis) and the tail leaves its source
        const n = path.length, tEnd = norm([path[n - 1][0] - path[Math.max(0, n - 3)][0], path[n - 1][1] - path[Math.max(0, n - 3)][1]]), tStart = norm([path[Math.min(n - 1, 2)][0] - path[0][0], path[Math.min(n - 1, 2)][1] - path[0][1]]);
        const own = e.atom !== undefined ? pcs[e.atom].filter((q) => !q.sign && q.text === mol.atoms[e.atom].label) : [];
        const box = own.length ? own.reduce((a, b) => (boxDist(px[e.atom], a.ink) <= boxDist(px[e.atom], b.ink) ? a : b)).ink : e.atom !== undefined ? atomBox(e.atom) : null;   // the glyph ink, as check_rules.py measures it
        // the head's direction as drawn: from the middle of the head polygon's other corners to its tip (check_rules.py _head_dir)
        const head = polys.find((q) => q.length >= 3 && q.some((v) => dist(v as Pt, e.p) < 0.1));
        const rest = head ? head.filter((v) => dist(v as Pt, e.p) >= 0.1) : [];
        const uHead = rest.length ? norm([e.p[0] - rest.reduce((t, v) => t + v[0], 0) / rest.length, e.p[1] - rest.reduce((t, v) => t + v[1], 0) / rest.length]) : tEnd;
        // a head at an atom points, as drawn, at the middle of its symbol (check_rules.py _head_beside); elsewhere along the path
        const headDev = e.atom !== undefined ? angleBetween(uHead, norm(sub2(box ? [(box[0] + box[2]) / 2, (box[1] + box[3]) / 2] : px[e.atom], e.p)))
          : toward !== undefined ? angleBetween(uHead, norm(sub2(px[toward], e.p)))
          : angleBetween(tEnd, norm(sub2(targetPoint(req.snk, e.p), e.p))), tailDev = angleBetween(tStart, norm(sub2(s.p, targetPoint(req.src, s.p))));
        // A lone barb can point clear across the gap even with its tip
        // centered. Prefer a legible direction before optimizing whitespace.
        const missesPartner = toward !== undefined && headDev > R.HEAD_BESIDE_DEG;
        const aimDir = (missesPartner ? 1e5 : 0) + (headDev > HEAD_DEV ? (headDev - HEAD_DEV) * (e.atom !== undefined || toward !== undefined ? 15 : 6) : 0) + (tailDev > 75 ? (tailDev - 75) * 2 : 0);
        // a head beside a symbol whose line, carried on, misses the symbol and meets one of that atom's bonds within a bond
        // length reads as pointing at the bond (check_rules.py arrows_ends)
        let atBond = 0;
        if (box && rayBox(e.p, uHead, box) === null)
          for (const b of mol.bonds) {
            if (b.type === HBOND || !b.atoms.includes(e.atom) || b.atoms.some((x: number) => mol.atoms[x].hidden)) continue;
            const sl = raySeg(e.p, uHead, px[b.atoms[0]], px[b.atoms[1]]);
            if (sl !== null && sl <= L) { atBond = 700; break; }
          }
        // a short arrow (ends within 1.2 bonds) reads as a curve only with a clear bulge: at least 0.3 of its chord
        const shallow = !compactHook && !ownEndHook && chord < 1.2 * L && Math.abs(bend) < 0.3 ? (0.3 - Math.abs(bend)) * 400 : 0;
        const broken: string[] = [];
        if (Math.min(worstExact, headExact) < 1) broken.push('touches ink');                              // overlap_arrow_*
        if (gapToMate && mateGap === 0) broken.push('touches its partner');
        if (headsGap < headLimit) broken.push('head beside the head of another arrow');        // overlap_arrow_arrow
        if (misread)
          broken.push('end reads as another atom or bond');                                                 // arrows_ends
        if (apart) broken.push('fishhook heads apart');            // electron_flow
        if (offCenter) broken.push('end off the middle of its bond');                              // arrows_ends
        if (e.atom !== undefined && !ownHook && headDev > R.HEAD_BESIDE_DEG) broken.push('head beside its atom'); // _head_beside
        // a head that stops short of its atom's letters and points away from them reaches no atom, own hooks included
        if (e.atom !== undefined && box && pcs[e.atom].some((q) => !q.sign) && rayBox(e.p, uHead, box) === null
            && boxDist(e.p, box) > R.HEAD_AIM_REACH_PT * ctx.pt && headDev > R.HEAD_AIM_DEG) broken.push('head points away'); // arrows_ends
        if (e.atom !== undefined && !ownHook && headPoly && headOnBond(e.atom, headPoly as Pt[]))
          broken.push('head on a bond of its atom');
        if (e.atom !== undefined) {                                                         // _reads_as_bond (hooks too)
          // the head is nearer to the middle part (0.2-0.8) of a bond than to its atom's symbol (the vertex of a bare atom),
          // unless, carried on, it meets the symbol before that bond
          const reach = box ? boxDist(e.p, box) : dist(e.p, px[e.atom]);
          let near = -1, nd = 1e9;
          mol.bonds.forEach((b: any, bi: number) => {
            if (b.type === HBOND || b.atoms.some((x: number) => mol.atoms[x].hidden)) return;
            const a0 = px[b.atoms[0]], a1 = px[b.atoms[1]], dx = a1[0] - a0[0], dy = a1[1] - a0[1];
            const t = ((e.p[0] - a0[0]) * dx + (e.p[1] - a0[1]) * dy) / (dx * dx + dy * dy || 1);
            if (t > R.BOND_MIDDLE[0] && t < R.BOND_MIDDLE[1]) { const d = segDist(e.p, a0, a1); if (d < nd) { nd = d; near = bi; } }
          });
          if (near >= 0 && nd < reach) {
            const sb = box ? rayBox(e.p, uHead, box) : null, sl = raySeg(e.p, uHead, px[mol.bonds[near].atoms[0]], px[mol.bonds[near].atoms[1]]);
            if (!(sb !== null && (sl === null || sb < sl))) broken.push('head reads as pointing at a bond');
          } else if (atBond) broken.push('head points at a bond of its atom');
        }
        // a head at a bond that points away from it (more than HEAD_AIM_DEG from the nearest point of its drawn line) or
        // that, carried on, meets another bond's drawn line within a bond length before its own reads as pointing
        // elsewhere: a rule, measured as check_rules.py arrows_ends measures it
        let atOther = false;
        if (req.snk.kind === 'bond') {
          const [ta, tb] = req.snk.atoms, [da, db] = drawnAxis(bondIndex(ta, tb)), own = raySeg(e.p, uHead, da, db);
          const ex0 = db[0] - da[0], ey0 = db[1] - da[1], tn = Math.max(0, Math.min(1, ((e.p[0] - da[0]) * ex0 + (e.p[1] - da[1]) * ey0) / (ex0 * ex0 + ey0 * ey0 || 1)));
          const near: Pt = [da[0] + ex0 * tn, da[1] + ey0 * tn];
          if (dist(near, e.p) > 0.25 * ctx.pt && angleBetween(uHead, norm(sub2(near, e.p))) > R.HEAD_AIM_DEG) atOther = true;
          mol.bonds.forEach((b: any, bi: number) => {
            if (atOther || b.type === HBOND || b.atoms.some((x: number) => mol.atoms[x].hidden) || (b.atoms.includes(ta) && b.atoms.includes(tb))) return;
            const sl = raySeg(e.p, uHead, ...drawnAxis(bi));
            if (sl === null || sl > L || (own !== null && sl >= own)) return;
            const hit: Pt = [e.p[0] + uHead[0] * sl, e.p[1] + uHead[1] * sl];
            if (Math.min(dist(hit, px[ta]), dist(hit, px[tb])) >= R.HEAD_AT_ATOM * L) atOther = true;
          });
        }
        if (atOther) broken.push('head away from its bond');                                               // arrows_ends
        if (tailOut) broken.push('tail outside the angle');                                               // arrows_ends
        if (badHook) broken.push('hook past its atom');
        if (isLoop) broken.push('a loop');
        const cost = crossCost + wrongW + hard + touchMate + crowdHeads + facing + shallow + around + amb + aimDir + atBond + loop + s.pen + e.pen + soft * 20 + len * 0.04 + Math.max(0, wishLen - len) * 1.5 + Math.max(0, wishChord - chord) * 2.5 + Math.abs(bend) * 18 + (s.ex + e.ex) * 1.2 + (Math.abs(s.t - s.tm) + Math.abs(e.t - e.tm)) * T_OFF;
        const cand = {a, polys, cost, seat, worst, len, chord, s: s.tag, e: e.tag, hard, key, wrongSide: wrongW, broken};
        if (!betterRoute(cand, bestFree) && !betterRoute(cand, prev, true)) continue;
        broken.push(...moreBroken(req, polys as Pt[][], headPoly as Pt[] | undefined, e.p, broken.includes('touches ink')));
        consider(cand);
      }
    }
    // Keep a manual bend whose route keeps clear of the ink and, for a local arrow, bulges to its proper side; otherwise
    // the automatic bends are tried as well and the cheapest route wins.
    if (bestFree && !bestFree.hard && !bestFree.wrongSide && !bestFree.broken.length) break;
    }
    let best = bestFree ? withEnds.get(bestFree.key) : null;
    if (best && best.broken.length && !repair) { fallback = best; continue; }
    if (fallback && betterRoute(fallback, best, true)) best = fallback;
    if (!best) { if (repair) problems.push(`arrow ${req.id}: no route found`); continue; }
    if (best.hard > 0) problems.push(`arrow ${req.id}: best route comes within ${r2(best.worst)} px of other ink`);
    if (best.broken.length) problems.push(`arrow ${req.id}: no route keeps every rule (${best.broken.join(', ')})`);
    done.push({req, arrow: best.a, polys: best.polys, info: {start: best.s, end: best.e, bend: best.a.bend, length_bonds: r2(best.len / L, 1000), chord_bonds: r2(best.chord / L, 1000), min_gap_px: r2(best.worst), cost: r2(best.cost, 10), seat_cost: r2(best.seat, 10), bend_without_seats: bestFree?.a.bend ?? best.a.bend}});
    break;
    }
  }
  return {done, problems, ms: now() - t0};
}

// ---------------------------------------------------------------- boxes ---------
// TS hydrogen counts are explicit: the displayed dashed doubles do not have
// ordinary valence. Keep them in the native annotation and standard CDXML nodes.
function tsHydrogens(mol: any): Record<string, number> {
  return Object.assign({}, ...(mol.annotations ?? []).filter((a: any) => a.keyword === 'figure-ts-h')
    .map((a: any) => JSON.parse(a.content)));
}
function restoreTsHydrogens(mol: any, cdxml?: string) {
  const hs = tsHydrogens(mol), nodes = cdxml ? new DOMParser().parseFromString(cdxml, 'text/xml') : null;
  // CDXML's Dot with a covalent Order is a dotted covalent bond. Octet reads
  // every single Dot as HBOND; keep its actual order when adapting that reader.
  if (nodes) {
    const refs = new Map([...nodes.querySelectorAll('n')].map((n) => [n.getAttribute('id'), n.getAttribute('AtomNumber')]));
    for (const raw of nodes.querySelectorAll('b')) if (raw.getAttribute('Display') === 'Dot' && (raw.getAttribute('Order') ?? '1') === '1') {
      const ends = [raw.getAttribute('B'), raw.getAttribute('E')].map((id) => mol.atoms.findIndex((a: any) => a.hiddenNumber === refs.get(id)));
      const b = mol.bonds.find((b: any) => ends.every((i) => i >= 0 && b.atoms.includes(i)));
      if (b) { b.type = 1; b.display = 'dashed'; }
    }
  }
  for (const a of mol.atoms) if (Object.hasOwn(hs, a.hiddenNumber)) {
    const node = nodes ? [...nodes.querySelectorAll('n')].find((n) => n.getAttribute('AtomNumber') === a.hiddenNumber) : null;
    // A missing standard H count must stay missing and fail the H checker.
    a.implicitHCount = nodes ? (node?.hasAttribute('NumHydrogens') ? +node.getAttribute('NumHydrogens')! : -1) : hs[a.hiddenNumber];
  }
  if (nodes) for (const a of mol.atoms) {
    const n = [...nodes.querySelectorAll('n')].find((node) => node.getAttribute('AtomNumber') === a.hiddenNumber);
    if (!n) continue;
    // Octet's label parser can reinterpret a superscript 2H as a generic carbon
    // label. The standard CDXML Element/Isotope attributes are authoritative.
    if (n.hasAttribute('Isotope') && n.getAttribute('NodeType') !== 'Unspecified') {
      if (n.getAttribute('Element') === '1') { a.label = 'H'; delete a.text; delete a.runs; }
      a.isotope = +n.getAttribute('Isotope')!;
    }
    if (n.hasAttribute('Radical') && ['Triplet', 'Doublet'].includes(n.getAttribute('Radical')!)) {
      delete a.text; delete a.runs;
      if (n.hasAttribute('Element')) a.label = Array.from(ELEMENTS)[+n.getAttribute('Element')! - 1];
      if (n.hasAttribute('NumHydrogens')) a.implicitHCount = +n.getAttribute('NumHydrogens')!;
    }
  }
}
function tsCdxml(mol: any): string | undefined {
  const hs = tsHydrogens(mol);
  const dotted = new Set(mol.bonds.filter((b: any) => b.display === 'dashed' && [1, 2].includes(b.type) && !(mol.annotations ?? []).some((a: any) => a.keyword === 'figure-drawing' && JSON.parse(a.content).partial_bonds === 'dashed'))
    .map((b: any) => b.atoms.map((i: number) => mol.atoms[i].hiddenNumber).sort().join('|')));
  const display = radicalIonDisplay(mol);
  if (!Object.keys(hs).length && !dotted.size && display === mol) return undefined;
  const xml = toCdxml(display, mol.style), nodes = new DOMParser().parseFromString(xml, 'text/xml');
  const refs = new Map([...nodes.querySelectorAll('n')].map((n) => [n.getAttribute('id'), n.getAttribute('AtomNumber')]));
  return xml.replace(/<b\b[^>]*>/g, (tag: string) => {
    const ends = ['B', 'E'].map((key) => refs.get(new RegExp(`\\b${key}="([^"]+)"`).exec(tag)?.[1] ?? null));
    return dotted.has(ends.sort().join('|')) ? tag.replace(/\bDisplay(2)?="Dash"/g, 'Display$1="Dot"') : tag;
  }).replace(/<n\b[^>]*>/g, (tag: string) => {
    const key = /\bAtomNumber="([^"]+)"/.exec(tag)?.[1];
    const atom = mol.atoms.find((a: any) => a.hiddenNumber === key);
    if (atom && (atom.radical === 1 || atom.radical === 2)) {
      const symbols = Array.from(ELEMENTS);
      const element = symbols.indexOf(atom.label) + 1;
      const h = chemicalAnnotations(mol)[key!]?.h ?? 0;
      tag = tag.replace(/\s(Charge|Radical|NodeType|Element|NumHydrogens|Isotope)="[^"]*"/g, '').replace(/(\/?>)$/, ` Element="${element || 6}" NumHydrogens="${h}"${atom.isotope ? ` Isotope="${atom.isotope}"` : ''}${atom.charge ? ` Charge="${atom.charge}"` : ''} Radical="${atom.radical === 1 ? 'Doublet' : 'Triplet'}"$1`);
    }
    if (key === undefined || !Object.hasOwn(hs, key)) return tag;
    return tag.replace(/\sNumHydrogens="[^"]*"/, '')
      .replace(/(\/?>)$/, ` NumHydrogens="${hs[key]}"$1`);
  });
}

// Keep the page grid large enough for the existing object coordinates.
function fitChemDrawPages(cdxml: string): string {
  const doc = new DOMParser().parseFromString(cdxml, 'text/xml');
  const page = doc.querySelector('CDXML > page');
  const parseBox = (el: Element | null) =>
    (el?.getAttribute('BoundingBox') ?? '').trim().split(/\s+/).map(Number);
  const drawing = parseBox(doc.documentElement), sheet = parseBox(page);
  if (drawing.length !== 4 || sheet.length !== 4
      || ![...drawing, ...sheet].every(Number.isFinite)
      || drawing[0] < 0 || drawing[1] < 0 || sheet[0] !== 0 || sheet[1] !== 0
      || sheet[2] <= 0 || sheet[3] <= 0) return cdxml;
  // Use the smaller of Octet's page and the printable Letter page measured in ChemDraw 26 on Windows.
  const margin = 12, pageWidth = Math.min(sheet[2], 540), pageHeight = Math.min(sheet[3], 719.75);
  const widthPages = Math.max(1, Math.ceil((drawing[2] + margin) / pageWidth));
  const heightPages = Math.max(1, Math.ceil((drawing[3] + margin) / pageHeight));
  return cdxml.replace(/<page\b[^>]*>/, (tag) => tag
    .replace(/\bWidthPages="1"/, `WidthPages="${widthPages}"`)
    .replace(/\bHeightPages="1"/, `HeightPages="${heightPages}"`));
}

function placeTsMarks(mol: any, ctx: Ctx, frames: any[]) {
  for (const rq of frames ?? []) {
    const sh = mol.shapes[rq.shape], cap = mol.captions[rq.caption];
    const right = Math.max(sh.from[0], sh.to[0]), top = Math.min(-sh.from[1], -sh.to[1]);
    cap.x = +(right + .25).toFixed(4);
    cap.y = +(-(top - .2 + .716 * (cap.size ?? mol.style.captionSize) * ctx.pt / L / 2)).toFixed(4);
  }
}

// A label can be part of an atom or a separate caption that followed it
// when a bond grew. Measure both at their final coordinates.
function frameInk(inside: number[], pcs: {box: Box}[][], marks: {atom: number; box: Box}[], centers: Pt[]) {
  return union([...inside.flatMap(i => pcs[i].map(p => p.box)), ...marks.filter(q => inside.includes(q.atom)).map(q => q.box),
    ...(centers.length ? inside.map(i => [...centers[i], ...centers[i]] as Box) : [])]);
}

// A box keeps the letters, charges and marks of the atoms inside it (measured on Octet's glyphs) 2 pt inside its
// edges: it only grows.  The resolved figure cannot know a label's width.
function fitBoxes(mol: any, ctx: Ctx, job: any) {
  const tsFrames: any[] = job.tsFrames ?? [];
  const {f, measure, pt, ratio} = ctx, t0 = now(), rows: any[] = [];
  const kinds = new Set(['box', 'rounded', 'oval', 'brackets']);
  if (!(mol.shapes ?? []).some((s: any) => kinds.has(s.kind))) return {rows, ms: 0};
  const d = render(mol, f, measure, L), px = atomPxOf(mol), pcs = piecesOf(mol, d, ctx), m = 2 * pt;
  // (a charge written as text is a label piece; only a circled one is a mark)
  const marks = d.electrons.filter((e: any) => e.key && (e.key !== 'charge' || mol.atoms[e.atom].circled)).map((e: any) => {
    const z = f.size * ratio(mol.atoms[e.atom]), r = e.key === 'charge' ? 0.34 * z + f.line / 2 : e.key.startsWith('pair') ? 0.28 * z + f.line / 2 : 0.1 * z;
    return {atom: e.atom as number, box: [e.at[0] - r, e.at[1] - r, e.at[0] + r, e.at[1] + r] as Box};
  });
  // A free annotation near an atom can sit outside its frame.
  const attached = (job.attached ?? []).filter((t: any) => job.captionRoles?.[t.caption] !== 'text');
  if (attached.length) marks.push(...captionBoxes(mol, ctx, {...job, attached}).filter(c => c.atom >= 0));
  mol.shapes.forEach((s: any, k: number) => {
    if (!kinds.has(s.kind)) return;
    const b: Box = [Math.min(s.from[0], s.to[0]) * L, Math.min(-s.from[1], -s.to[1]) * L, Math.max(s.from[0], s.to[0]) * L, Math.max(-s.from[1], -s.to[1]) * L];
    const ts = tsFrames.find((rq) => rq.shape === k);
    const inside = ts ? ts.atoms : px.map((_, i) => i).filter((i) => px[i][0] > b[0] && px[i][0] < b[2] && px[i][1] > b[1] && px[i][1] < b[3]);
    const ink = frameInk(inside, pcs, marks, ts ? px : []);
    if (!ink) return;
    const margin = ts ? Math.max(m, .4 * L) : m;
    const nb: Box = [Math.min(b[0], ink[0] - margin), Math.min(b[1], ink[1] - margin), Math.max(b[2], ink[2] + margin), Math.max(b[3], ink[3] + margin)];
    const grown = [b[0] - nb[0], b[1] - nb[1], nb[2] - b[2], nb[3] - b[3]];
    if (grown.every((g) => g < 0.01)) return;
    s.from = [+(nb[0] / L).toFixed(4), +(-nb[1] / L).toFixed(4)]; s.to = [+(nb[2] / L).toFixed(4), +(-nb[3] / L).toFixed(4)];
    rows.push({shape: k, atoms_inside: inside.length, grown_pt: grown.map((g) => r2(g / pt, 1000))});
  });
  return {rows, ms: now() - t0};
}

// ---------------------------------------------------------------- 4. atom numbers ---------
// Each number goes to the free spot nearest its atom: candidates on a ring of directions and distances around the atom,
// scored by room (bonds, rings, letters, arrows, captions, numbers placed before), by the free sectors around the atom
// (between its bonds, label and marks), and by the rules: on the side of the atom's own symbol (for CH3 next to the C,
// never after the H3), clearly nearer its own atom than anything else, never between two labels.
// dry: only find the places (the seats the curved arrows are asked to leave free), do not move the captions.
function placeNumbers(mol: any, ctx: Ctx, job: any, curvedPolys: number[][][], dry = false, optimistic?: Set<number>) {
  const {f, measure, pt, style, capWidth} = ctx, t0 = now(), opts = job.options ?? {};
  const reqs: NumberReq[] = job.numbers ?? [];
  if (!reqs.length) return {rows: [], problems: [], seats: [] as Box[], ms: 0, stuck: [] as number[], costs: [] as number[]};
  const d0 = render(mol, f, measure, L), px = atomPxOf(mol), pcs = piecesOf(mol, d0, ctx);
  const straight = fittedArrows(mol, ctx), caps0 = placed(mol, d0, ctx, straight);
  const otherCaps = obstacleCaps(mol, caps0, job);
  const rings = d0.electrons.filter((e: any) => e.key === 'charge' && mol.atoms[e.atom].circled).map((e: any) => ({atom: e.atom as number, c: e.at as Pt, R: 0.34 * f.size * ctx.ratio(mol.atoms[e.atom]) + f.line / 2}));
  const marks = d0.electrons.filter((e: any) => e.key && e.key !== 'charge').map((e: any) => ({atom: e.atom as number, c: e.at as Pt}));
  // the shared ink with the routed curved arrows; letters and captions are measured below against the number's glyphs
  const ink = inkOf(mol, ctx, job, d0, {curved: curvedPolys, fixed: fixedInkOf(mol, ctx, job, caps0, straight)});
  const bb = union([...px.map((p) => [p[0], p[1], p[0], p[1]] as Box), ...pcs.flat().map((p) => p.box), ...otherCaps.map((c: any) => c.box)]) ?? [0, 0, 1, 1];
  const field = inkField(ink, pad(bb, 2 * L), (x) => x.poly !== undefined && !(optimistic && x.kind === 'mark'));
  // The field is sampled every few px and can miss the corner of a thin stroke inside a number's box: near a stroke,
  // measure the outlines themselves, keeping one px for the glyphs' rounding on reload.
  const outlines = partnerGap(ink.filter((x) => x.poly !== undefined && !(optimistic && x.kind === 'mark')).map((x) => x.poly as Pt[]), 4);
  // an SVG text's line box reaches 0.189 em above a capital's top and 0.212 em below the baseline
  const lineBoxes: Box[] = [...d0.labels.map((l: any) => { const m = measure(l.text), s = l.size / f.size; return [l.x, l.y - m.ascent * s - 0.189 * l.size, l.x + m.width * s, l.y + 0.212 * l.size] as Box; }), ...otherCaps.map((c: any) => c.box)];
  // px (4.03 px = 1 pt), between the number's glyph ink and the rest: own gap at least 6 and about 8; the nearest other
  // atom, number or circle at least 6.5 (1.6 pt) farther than the own atom; other atoms' letters at least 12.5 (3.1 pt)
  // away, 27 wished
  // the H written with its own atom at least 14 (3.5 pt): check_rules.py measures it from the number's box, about 1 px
  // nearer than the glyph ink; a redraw after a failed number check asks for more
  const OWN_MIN = 6, OWN_WISH = 8, OWN_MARGIN = opts.ownMarginPx ?? Math.max(6.5, job.rules.NUMBER_OWN_MARGIN_PT * pt), LETTER_MIN = Math.max(12.5, job.rules.NUMBER_LETTER_CLEAR_PT * pt), LETTER_CLEAR = 27,
    OWN_H_MIN = opts.ownHMinPx ?? Math.max(14, job.rules.NUMBER_LETTER_CLEAR_PT * pt);
  const rows: any[] = [], problems: string[] = [];
  const symOf = (i: number) => {
    // the element's own letter first (the C of a CH2 centred on its atom, whose point lies under the H), then the nearest
    const own = (p: any) => (p.text === mol.atoms[i].label ? 0 : 1);
    const ps = pcs[i].filter((p) => !p.sign).sort((x, y) => own(x) - own(y) || boxDist(px[i], x.box) - boxDist(px[i], y.box));
    if (!ps.length) return null;
    const sym = ps[0].box, symInk = ps[0].ink, tails = ps.slice(1).map((p) => p.box);
    let dir = tails.length ? Math.sign(tails.reduce((s, t) => s + (t[0] + t[2]) / 2, 0) / tails.length - (sym[0] + sym[2]) / 2) : 0, vdir = 0;
    // the side of the written H, from the H itself (an H2 under the symbol reaches right with its 2): beside the symbol
    // (dir), else above or below it (vdir, -1 above)
    const h = ps.slice(1).find((p) => p.text === 'H');
    if (h) {
      const hx = (h.box[0] + h.box[2]) / 2, hy = (h.box[1] + h.box[3]) / 2;
      dir = hx > sym[2] ? 1 : hx < sym[0] ? -1 : 0;
      vdir = dir ? 0 : hy < sym[1] ? -1 : hy > sym[3] ? 1 : 0;
    }
    // the H written with the atom and its count: a number close beside them reads as the H's (H4, 2H)
    const hInks = ps.slice(1).filter((p) => /^(H|\d+)$/.test(p.text)).map((p) => p.ink);
    return {sym, symInk, tails, dir, vdir, hInks};
  };
  // what each number needs: its atom, size, the free sectors around its atom (between its bonds, the rest of its label, its marks)
  const preps: any[] = [];
  for (const rq of reqs) {
    if (optimistic && !optimistic.has(rq.atom)) continue;
    const i = rq.atom, cap = mol.captions[rq.caption], a = mol.atoms[i];
    if (!cap) continue;
    if (a.label === 'H' && !a.text && pcs[i].length) { problems.push(`number ${cap.text} on an H drawn as a letter: not placed (numbers never go on an H)`); rows.push({caption: rq.caption, atom: i, text: cap.text, refused: 'H'}); continue; }
    const sizePx = (cap.size ?? style.captionSize) * pt, w = capWidth(cap.text, cap), asc = 0.716 * sizePx, si = symOf(i);
    // the glyphs' ink from the caption's anchor (the middle of its advance, on the baseline), from Octet's measurer
    const mm = measure(cap.text, cap.font ? {font: cap.font} : undefined), sc = sizePx / f.size;
    let il = Infinity, it = Infinity, ir = -Infinity, ib = -Infinity;
    for (const q of mm.outline) { il = Math.min(il, q[0]); ir = Math.max(ir, q[0]); it = Math.min(it, q[1]); ib = Math.max(ib, q[1]); }
    const ink: Box = Number.isFinite(il) ? [il * sc - (mm.width * sc) / 2, it * sc, ir * sc - (mm.width * sc) / 2, ib * sc] : [-w / 2, -asc, w / 2, 0];
    const taken: number[] = mol.bonds.filter((b: any) => b.atoms.includes(i)).map((b: any) => pageDeg(px[i], px[b.atoms[0] === i ? b.atoms[1] : b.atoms[0]]));
    if (si) for (const t of si.tails) taken.push(pageDeg(px[i], [(t[0] + t[2]) / 2, (t[1] + t[3]) / 2]));
    for (const r of rings) if (r.atom === i) taken.push(pageDeg(px[i], r.c));
    for (const m of marks) if (m.atom === i) taken.push(pageDeg(px[i], m.c));
    const sorted = [...taken].sort((x, y) => x - y), gaps: {mid: number; size: number}[] = [];
    sorted.forEach((t, k) => { const next = k + 1 < sorted.length ? sorted[k + 1] : sorted[0] + 360, size = next - t || 360; gaps.push({mid: (t + size / 2) % 360, size}); });
    preps.push({rq, i, cap, sizePx, w, asc, ink, si, gaps, maxGap: Math.max(0, ...gaps.map((g) => g.size)), r0: si ? 0.62 : 0.6, ownSet: new Set(pcs[i].map((p) => p.k))});
  }
  // the best place for one number, the other numbers' boxes given; fine: on the repair grid (2.5 degrees, 0.0125 bonds)
  // Only the other numbers move between passes. Keep the padded obstacles
  // separate from the glyph ink used to determine number ownership.
  const captions = otherCaps.map(c => pad(c.box, 0.5));
  const obstacles = pcs.flat().map(p => ({key: p.k, box: pad(p.box, 0.5)}));
  for (const P of preps) {
    P.obstacles = captions.concat(obstacles.filter(p => !P.ownSet.has(p.key)).map(p => p.box));
    P.letters = pcs.flatMap((ps, j) => j === P.i ? [] : ps.map(p => p.ink));
    P.bare = px.filter((_, j) => j !== P.i && !pcs[j].length);
  }
  const search = (P: any, others: Box[], fine = !!opts.repairNumbers) => {
    const {i, w, asc, ink, si, gaps, maxGap, r0, sizePx} = P;
    const put = others.map((b) => pad(b, 0.5)), lbs = [...lineBoxes, ...others.map((b) => [b[0], b[1] - 0.189 * sizePx, b[2], b[3] + 0.212 * sizePx] as Box)];
    let best: any = null;
    const fixed = opts.fixedNumbers?.[job.refs?.[i]];
    if (fixed) {
      const cx = fixed.x * L, base = fixed.y * L, cy = base - asc / 2;
      const box: Box = [cx + ink[0], base + ink[1], cx + ink[2], base + ink[3]];
      return {cost: 0, deg: pageDeg(px[i], [cx, cy]), r: dist(px[i], [cx, cy]) / L, cx, cy, box, clear: 100, own: 0, nearestOther: 100, nearestLetter: 100, terms: {fixed: true, measured: false}};
    }
    for (let deg = 0; deg < 360; deg += fine ? 2.5 : 5) {
    const ang = !optimistic && gaps.length ? Math.min(...gaps.map((g: any) => (angDiff(deg, g.mid) / 30) ** 2 + 3 * (1 - g.size / maxGap))) : 0;
    for (let r = r0 - (fine ? 0.4 : 0.25); r <= r0 + (fine ? 0.9 : 0.6) + 1e-9; r += fine ? 0.0125 : 0.025) {
      const th = (deg * Math.PI) / 180, cx = px[i][0] + r * L * Math.cos(th), cy = px[i][1] - r * L * Math.sin(th), base = cy + asc / 2;
      const adv: Box = [cx - w / 2, cy - asc / 2, cx + w / 2, base], box: Box = [cx + ink[0], base + ink[1], cx + ink[2], base + ink[3]];
      const rad = ((r - r0) / 0.15) ** 2 * 0.5;
      const own = si ? boxGap(box, si.symInk) : boxDist(px[i], box);
      const onSymbol = si && own === 0;
      const limit = optimistic ? 100 : best?.cost ?? Infinity;
      if (ang + rad + (onSymbol ? 2e5 : 0) > limit) continue;
      let clear = field.overBox(box);
      if (clear < 4) clear = Math.min(clear, outlines([[[box[0], box[1]], [box[2], box[1]], [box[2], box[3]], [box[0], box[3]]]]) - 1);
      for (const b of P.obstacles) clear = nearerBox(clear, box, b);
      for (const b of put) clear = nearerBox(clear, box, b);
      const clr = (clear >= 12 ? 0 : ((12 - clear) / 4) ** 2) + (clear < 6.5 ? 100 + (6.5 - clear) * 50 : 0);
      const lb: Box = [adv[0], adv[1] - 0.189 * sizePx, adv[2], adv[3] + 0.212 * sizePx];
      const lineHit = lbs.some((o) => lb[0] < o[2] + 0.5 && lb[2] > o[0] - 0.5 && lb[1] < o[3] + 0.5 && lb[3] > o[1] - 0.5) ? 200 : 0;
      if (ang + rad + clr + lineHit + (clear <= 0 ? 1e5 : 0) > limit) continue;
      const gapB = (b: Box) => boxGap(box, b);
      // gaps to letters are taken between glyph inks (the number's and the letter's), as a reader sees them
      let nearestLetter = 1e9;
      for (const b of P.letters) nearestLetter = nearerBox(nearestLetter, box, b);
      // The nearest competing atom is a letter or a bare vertex.
      let nearestOther = nearestLetter;
      for (const q of P.bare) if (!beyond(q, box, nearestOther)) nearestOther = Math.min(nearestOther, boxDist(q, box));
      for (const b of put) nearestOther = nearerBox(nearestOther, box, b);
      // another atom's charge circle is kept clear (clearance above) but does not take the number: it is not an atom
      const assoc = own + OWN_MARGIN > nearestOther ? 150 + (own + OWN_MARGIN - nearestOther) * 5 : 0;
      // never between two labels: the letters of every other atom stay LETTER_MIN away (a rule), LETTER_CLEAR if there is
      // room; the H written with its own atom and its count OWN_H_MIN away (a rule)
      const ownH = si && si.hInks.length ? Math.min(...si.hInks.map(gapB)) : 1e9;
      const between = (nearestLetter < LETTER_MIN ? 150 + (LETTER_MIN - nearestLetter) * 5 : 0) + (nearestLetter < LETTER_CLEAR ? ((LETTER_CLEAR - nearestLetter) / 4) ** 2 * 0.6 : 0)
        + (ownH < OWN_H_MIN ? 150 + (OWN_H_MIN - ownH) * 5 : 0);
      // on the side of the symbol: not past it toward the rest of the label (after the H3 of CH3, above the H over a C)
      // (judged at the middle of the glyphs' ink, as check_rules.py does, with 1 px to spare)
      const ix = (box[0] + box[2]) / 2, iy = (box[1] + box[3]) / 2;
      const side = si && si.tails.length && ((si.dir > 0 && ix > si.sym[2] - 1) || (si.dir < 0 && ix < si.sym[0] + 1)
        || (si.vdir < 0 && iy < si.sym[1] + 1) || (si.vdir > 0 && iy > si.sym[3] - 1)) ? 300 : 0;
      const ownTerm = si ? (own < OWN_MIN ? 100 + (OWN_MIN - own) * 50 : ((own - OWN_WISH) / 4) ** 2 * 0.6) : 0;
      // Infeasible seats never win by buying more whitespace elsewhere.
      // Positions round to device pixels on reload. Prefer a seat with
      // one pixel of reserve over a tie between two owners.
      const violations = Number(nearestOther < own + 1) + Number(ownH < job.rules.NUMBER_LETTER_CLEAR_PT * pt)
        + Number(side > 0) + Number(clear <= 0) + (onSymbol ? 2 : 0);
      const cost = violations * 1e5 + ang + rad + clr + lineHit + assoc + between + side + ownTerm;
      const terms = {angle: r2(ang), radius: r2(rad), clearance: r2(clr), line_box: lineHit, ownership: r2(assoc), between_labels: r2(between), symbol_side: side, own_gap: r2(ownTerm)};
      if (optimistic && cost < 100) return {cost};
      if (!best || cost < best.cost) best = {cost, deg, r, cx, cy, box, clear, own, nearestOther, nearestLetter, terms};
    }
    }
    return best;
  };
  if (optimistic) {
    const stuck = preps.filter((p) => (search(p, [], true)?.cost ?? Infinity) >= 100).map((p) => p.i as number);
    return {rows, problems, seats: [] as Box[], ms: now() - t0, stuck, costs: [] as number[]};
  }
  // first in order, each with the numbers placed before it; then again, each with all the others, until nothing moves
  const state: any[] = [];
  preps.forEach((P, k) => { state[k] = search(P, state.slice(0, k).map((s) => s.box)); });
  let passes = 1;
  for (; passes < 4; passes++) {
    let moved = false;
    preps.forEach((P, k) => {
      const s = search(P, state.filter((_, j) => j !== k).map((x) => x.box));
      if (s.deg !== state[k].deg || Math.abs(s.r - state[k].r) > 1e-6) moved = true;
      state[k] = s;
    });
    if (!moved) break;
  }
  // a number that breaks a rule because of another number nearby: place the two the other way round, keep the better
  for (let k = 0; k < preps.length; k++) {
    if (state[k].cost < 100) continue;
    let j = -1, dj = 1e9;
    state.forEach((s, m) => { if (m !== k) { const g = boxGap(s.box, state[k].box); if (g < dj) { dj = g; j = m; } } });
    if (j < 0 || dj > 1.2 * L) continue;
    const rest = state.filter((_, m) => m !== k && m !== j).map((x) => x.box);
    const sk = search(preps[k], rest), sj = search(preps[j], [...rest, sk.box]), sk2 = search(preps[k], [...rest, sj.box]);
    if (sk2.cost + sj.cost < state[k].cost + state[j].cost - 1) { state[k] = sk2; state[j] = sj; }
  }
  // a number whose best place on the coarse grid breaks a rule searches the repair grid too, the others placed
  if (!opts.repairNumbers) preps.forEach((P, k) => {
    if (state[k].cost < 100) return;
    const s = search(P, state.filter((_, j) => j !== k).map((x) => x.box), true);
    if (s.cost < state[k].cost) state[k] = s;
  });
  // seats for the arrow router: only places that keep every rule (a number without one must not bend arrows into loops)
  if (dry) return {rows: [], problems: [], seats: state.filter((s) => s.cost < 100).map((s) => s.box as Box), ms: now() - t0,
    stuck: preps.filter((_, k) => state[k].cost >= 100).map((P) => P.i as number), costs: state.map((s) => s.cost as number)};
  preps.forEach((P, k) => {
    const best = state[k], cap = P.cap;
    cap.x = +(best.cx / L).toFixed(4); cap.y = +(-(best.cy + P.asc / 2) / L).toFixed(4); cap.align = 'centre';
    if (best.cost >= 100) problems.push(`number ${cap.text}: the best place breaks a rule (cost ${r2(best.cost)})`);
    rows.push({caption: P.rq.caption, atom: P.i, text: cap.text, deg: best.deg, r_bonds: r2(best.r, 1000), clearance_px: r2(best.clear), own_gap_px: r2(best.own), nearest_other_gap_px: r2(best.nearestOther), nearest_other_letter_px: r2(best.nearestLetter), cost: r2(best.cost), terms: best.terms});
  });
  return {rows, problems, passes, seats: state.map((s) => s.box as Box), ms: now() - t0};
}

// ---------------------------------------------------------------- 5. titles ---------
function frameBottom(mol: any, frames: any[], atoms: number[]) {
  return Math.max(...frames.filter(frame => frame.atoms.some((i: number) => atoms.includes(i))).map(frame => {
    const shape = mol.shapes[frame.shape];
    return -Math.min(shape.from[1], shape.to[1]) * L;
  }));
}

function placeTitles(mol: any, ctx: Ctx, job: any, curvedPolys: number[][][]) {
  const reqs: TitleReq[] = (job.titles ?? []).filter((t: TitleReq) => t.autoX || t.autoY || t.generated);
  if (!reqs.length) return [];
  const {f, measure, pt} = ctx, d = render(mol, f, measure, L), arrows = fittedArrows(mol, ctx), caps = placed(mol, d, ctx, arrows);
  const titleIds = new Set(reqs.map((t) => mol.captions[t.caption]?.id));
  const byId = new Map(caps.map((c: any) => [c.id, c]));
  const curvedBoxes = curvedPolys.map((poly) => union(poly.map(([x, y]) => [x, y, x, y] as Box))!);
  const rows = reqs.map((t) => {
    const ink = union(t.atoms.flatMap((i) => [d.ink[i], d.label[i]].filter(Boolean) as Box[])) ?? [0, 0, 0, 0];
    // captions and curved arrows that sit within the panel's columns count too (numbers, residue labels, conditions)
    const extra = [...caps.filter((c: any) => !titleIds.has(c.id) && c.box[2] > ink[0] && c.box[0] < ink[2] && c.box[1] < ink[3] + 2 * L && c.box[3] > ink[1]).map((c: any) => c.box as Box),
      ...curvedBoxes.filter((b) => b[2] > ink[0] && b[0] < ink[2] && b[3] > ink[1] && b[1] < ink[3] + L)];
    const all = union([ink, ...extra])!;
    const frame = frameBottom(mol, job.tsFrames ?? [], t.atoms);
    const title = byId.get(mol.captions[t.caption]?.id)?.box;
    return {t, ink, bottom: Math.max(all[3], frame), top: ink[1], cx: (ink[0] + ink[2]) / 2,
      blocked: title && (frame + ctx.pt > title[1] || t.atoms.some(i => d.label[i] && boxGap(title, d.label[i]) < ctx.pt))};
  });
  // a row: panels whose atoms overlap vertically; their titles share one baseline
  for (const r of rows) {
    const row = rows.filter((o) => o.ink[1] < r.ink[3] && o.ink[3] > r.ink[1]);
    const base = Math.max(...row.map((o) => o.bottom)) + GAP_PT * pt;
    const cap = mol.captions[r.t.caption];
    if (!cap) continue;
    if (r.t.autoY || (r.t.generated && row.some(o => o.t.generated && o.blocked))) cap.y = +(-base / L).toFixed(4);
    if (r.t.autoX) cap.x = +(r.cx / L).toFixed(4);
    cap.align = 'centre';
    delete cap.under;
  }
  return rows.map((r) => ({caption: r.t.caption, x: mol.captions[r.t.caption]?.x, y: mol.captions[r.t.caption]?.y}));
}

// ---------------------------------------------------------------- drawing and export ---------
// Draw a document on the page's <svg> the way Octet's editor does: boxes, the structure's ink (one path per kind and
// color: bonds, hydrogen bonds, marks), atom label pieces, arrows (fitted to their conditions, as the editor shows
// them) and captions placed by Octet's placeCaptions. Roles are written as element ids (standaloneSvg removes data-*
// attributes) and turned into data-role afterwards.
// An arrow that crosses a hydrogen bond's dotted line passes through a gap in it: the dots (at most two per crossing)
// that would touch the arrow, or come within a line width of it, are left out.
function crossingDots(mol: any, d: any, cls: string[], arrows: any[], f: any): Set<number> {
  const skip = new Set<number>(), px = atomPxOf(mol), hw = f.line / 2;
  const hbonds = mol.bonds.filter((b: any) => b.type === HBOND);
  if (!hbonds.length || !arrows.length) return skip;
  const side = (a: Pt, b: Pt, c: Pt) => Math.sign((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]));
  const cross = (a: Pt, b: Pt, p: Pt, q: Pt) => side(a, b, p) * side(a, b, q) < 0 && side(p, q, a) * side(p, q, b) < 0;
  const centerOf = (poly: number[][]): Pt => [poly.reduce((s, v) => s + v[0], 0) / poly.length, poly.reduce((s, v) => s + v[1], 0) / poly.length];
  const near = (poly: number[][], shapes: number[][][]) => shapes.some((sh) => sh.some((e, k) => {
    const n = sh[(k + 1) % sh.length];
    return poly.some((v) => segDist(v as Pt, e as Pt, n as Pt) <= f.line);
  }));
  for (const a of arrows) {
    const path = arrowPath(a, L) as Pt[], shapes = drawnShapes(a, f, L);
    for (const b of hbonds) {
      const p = px[b.atoms[0]], q = px[b.atoms[1]];
      if (!path.slice(1).some((v, k) => cross(path[k], v, p, q))) continue;
      const dots = d.polygons.map((_: any, k: number) => k).filter((k: number) => cls[k] === 'hbond'
        && segDist(centerOf(d.polygons[k]), p, q) <= hw + 0.5 && near(d.polygons[k], shapes));
      if (dots.length <= 2) dots.forEach((k: number) => skip.add(k));
    }
  }
  return skip;
}

// A number written after its atom's symbol (the 3 of O3, a caption that moves with the atom) reads with the symbol as
// one label: the dots of the atom's own hydrogen bonds stop a label margin short of it, as they stop short of the symbol.
// numbered: the label-number captions (indices into mol.captions) with their atoms.
function labelNumberDots(mol: any, d: any, cls: string[], ctx: Ctx, arrows: any[], numbered: {caption: number; atom: number}[]): Set<number> {
  const skip = new Set<number>();
  if (!numbered.length) return skip;
  const px = atomPxOf(mol), hw = ctx.f.line / 2;
  const boxOf = new Map(placed(mol, d, ctx, arrows).map((c: any) => [c.id, c.box as Box]));
  for (const t of numbered) {
    const box = boxOf.get(mol.captions?.[t.caption]?.id);
    if (!box) continue;
    for (const b of mol.bonds) {
      if (b.type !== HBOND || !b.atoms.includes(t.atom)) continue;
      const p = px[b.atoms[0]], q = px[b.atoms[1]];
      d.polygons.forEach((poly: number[][], k: number) => {
        if (cls[k] === 'hbond' && poly.every(([x, y]) => segDist([x, y], p, q) <= hw + 0.5)
          && poly.some((v) => boxDist(v as Pt, box) <= ctx.f.margin)) skip.add(k);
      });
    }
  }
  return skip;
}

function measureScene(mol: any, ctx: Ctx, planning: boolean, names: string[], numbered: {caption: number; atom: number}[] = []) {
  const {style, f, pt, measure, capWidth} = ctx;
  const d = render(mol, f, measure, L), cls = classify(mol, d, ctx), arrows = fittedArrows(mol, ctx);
  const gapDots = crossingDots(mol, d, cls, arrows, f);
  labelNumberDots(mol, d, cls, ctx, arrows, numbered).forEach((k) => gapDots.add(k));
  const canvas = document.querySelector('svg')! as SVGSVGElement;
  canvas.replaceChildren();
  for (const a of ['width', 'height', 'viewBox']) canvas.removeAttribute(a);
  // During layout only the font metrics need the browser. Keep the bond,
  // mark and arrow polygons in memory. Never paint or export a candidate.
  const g = node('g', planning ? {visibility: 'hidden'} : {}, canvas);
  const geometry: any[] = [];
  const path = (role: string, polys: number[][][], fill: string, index?: number) => {
    if (planning) {
      const kind = role === 'arrow' || role === 'mark' ? role : 'bond';
      geometry.push([kind, index == null ? null : names[index], polys]);
    } else {
      node('path', {d: toPath(polys), fill, id: index == null ? id(role) : 'role-arrow-' + index}, g);
    }
  };
  const ids = new Map<string, number>(), id = (role: string) => { const k = ids.get(role) ?? 0; ids.set(role, k + 1); return `role-${role}-${k}`; };
  (mol.shapes ?? []).forEach((s: any) => path('box', shapeInk(s, f, L), s.colour ?? '#000000'));
  const groups = new Map<string, number[][][]>();
  d.polygons.forEach((poly: number[][], i: number) => {
    if (gapDots.has(i)) return;
    const key = `${cls[i]}|${(d.colours[i] ?? '#000000').toLowerCase()}`;
    if (!groups.has(key)) groups.set(key, []);
    groups.get(key)!.push(poly);
  });
  if (![...groups.keys()].some((k) => k.startsWith('bond|'))) groups.set('bond|#000000', []);
  for (const [key, polys] of groups) { const [role, color] = key.split('|'); path(role, polys, color); }
  d.labels.forEach((l: any) => node('text', {x: l.x, y: l.y, transform: labelTurn(l), 'font-family': fontStack(l.font ?? style.labelFont), 'font-size': l.size, 'font-weight': l.bold ? 'bold' : undefined, 'font-style': l.italic ? 'italic' : undefined, fill: l.colour ?? '#000000'}, g, l.text));
  const delocalized = new Set((mol.annotations ?? []).filter((a: any) => a.keyword === 'figure-arrow-groups').flatMap((a: any) => JSON.parse(a.content)).filter((a: any) => a.kind === 'delocalization' || a.kind === 'newman').flatMap((a: any) => a.indices));
  arrows.forEach((a: any, i: number) => path(delocalized.has(i) ? 'bond' : 'arrow', drawnShapes(a, f, L), a.colour ?? '#000000', delocalized.has(i) ? undefined : i));
  const caps = placed(mol, d, ctx, arrows);
  const capOf = new Map((mol.captions ?? []).map((c: any) => [c.id, c]));
  for (const c of caps) {
    const src: any = capOf.get(c.id) ?? {};
    const t = node('text', {'text-anchor': c.anchor, 'font-family': fontStack(c.font ?? style.captionFont), 'font-size': c.size, 'font-weight': c.bold ? 'bold' : undefined, 'font-style': c.italic ? 'italic' : undefined, fill: c.colour ?? '#000000', id: `role-caption-${c.id}`}, g) as SVGTextElement;
    for (const l of c.lines) {
      const ts = node('tspan', {x: l.x, y: l.y}, t);
      // conditions on an arrow without runs of their own are drawn as a formula (their counts as subscripts), as the editor does
      const runs = l.runs ?? (formulaCaption(src) && formulaRuns(l.text).some((r: any) => r.sub) ? formulaRuns(l.text).map((r: any) => (r.sub ? {text: r.text, script: 'sub'} : {text: r.text})) : undefined);
      if (runs) { let shift = 0; for (const r of runs) { const to = r.script === 'sub' ? 0.212 * c.size : r.script === 'super' ? -0.33 * c.size : 0, dy = to - shift; shift = to; const sz = r.size ? r.size * pt : c.size; node('tspan', {dy: dy || undefined, 'font-size': r.script ? sz * 0.75 : sz}, ts, r.text); } }
      else ts.textContent = l.text;
    }
  }
  const bb = g.getBBox(), bounds: Box = [bb.x - 14, bb.y - 14, bb.x + bb.width + 14, bb.y + bb.height + 14];
  if (planning) return {d, cls, canvas, g, bounds, geometry};
  // attribute order width, height, viewBox: export.ts's withMargin matches the standalone SVG header in that order
  canvas.setAttribute('width', String(bounds[2] - bounds[0])); canvas.setAttribute('height', String(bounds[3] - bounds[1]));
  canvas.setAttribute('viewBox', `${bounds[0]} ${bounds[1]} ${bounds[2] - bounds[0]} ${bounds[3] - bounds[1]}`);
  return {d, cls, canvas, g, bounds, geometry};
}

// Octet's standalone SVG with a 6 pt margin; paths and texts get data-role (bond, mark, arrow, caption) for the checks.
function exportSvg(canvas: SVGSVGElement, bounds: Box, pt: number, names: string[]) {
  const svg0 = standaloneSvg(canvas, bounds, 1 / pt), svg = withMargin(svg0, 6);
  if (svg === svg0) throw new Error('withMargin did not apply (SVG header order differs from export.ts expectation)');
  const clean = (s: string) => s.replace(/[^\w.:-]/g, '_');
  return svg.replace(/ id="role-(\w+)-(\d+)"/g, (_m: string, role: string, k: string) => {
    if (role === 'arrow') return ` data-role="arrow" data-id="${clean(names[+k] ?? `arrow${k}`)}"`;
    if (role === 'caption') return ' data-role="caption"';
    if (role === 'hbond') return ' data-role="bond" data-kind="hbond"';
    if (role === 'box') return ' data-role="bond" data-kind="box"';
    return ` data-role="${role}"`;
  });
}

// What a saved drawing holds, read back: atoms (with the ref each one had, from hiddenNumber), bonds, hydrogen bonds,
// arrows, captions, boxes and numbers, in the resolved frame (bond lengths, y down).
function viewOf(m: any, refs: string[], numberReqs: NumberReq[], placedIds: string[], captionRoles: string[] = []) {
  const numberCaps = new Set(numberReqs.map((n) => n.caption)), roleOf = (k: number) => captionRoles[k] ?? 'text';
  const mp = atomPxOf(m), used = (i: number) => m.bonds.filter((b: any) => b.atoms.includes(i)).reduce((n: number, b: any) => n + orderOf(b.type), 0);
  const ref = (i: number) => refs[+(m.atoms[i].hiddenNumber ?? -1)] ?? `#${i}`;
  const chemistry = chemicalAnnotations(m);
  return {
    atoms: m.atoms.map((a: any, i: number) => ({ref: ref(i), hidden: a.hiddenNumber ?? null, el: a.label, text: a.text ?? null, shown: !!a.shown, chemical: a.chemical !== false, charge: a.charge ?? 0, circled: !!a.circled,
      h: a.implicitHCount ?? (a.text ? null : hydrogens(a.label, a.charge || 0, used(i), a.radical || 0)), pairs: a.pairs ?? 0, color: a.colour ? a.colour.toLowerCase() : null, align: a.align ?? null,
      isotope: a.isotope ?? 0, radical: a.radical ?? 0, hidden_h: !!a.hidden, center: a.centre?.atoms.map(ref) ?? null, oxidation: chemistry[a.hiddenNumber]?.oxidation ?? null,
      charge_angle: a.angles?.charge ?? null, x: r2(a.location[0], 1e4), y: r2(-a.location[1], 1e4)})),
    bonds: m.bonds.filter((b: any) => b.type !== HBOND).map((b: any) => ({a: ref(b.atoms[0]), b: ref(b.atoms[1]), order: b.type === 4 ? 1.5 : b.type, style: b.stereo === 1 ? 'wedge' : b.stereo === 6 ? 'hash' : b.display === 'bold' ? 'bold' : b.display ?? 'plain', color: b.colour ? b.colour.toLowerCase() : null})),
    hbonds: m.bonds.filter((b: any) => b.type === HBOND).map((b: any) => [ref(b.atoms[0]), ref(b.atoms[1])]),
    curved: (m.arrows ?? []).filter((a: any) => a.kind === 'curved' || a.kind === 'fishhook').map((a: any, k: number) => ({id: placedIds[k] ?? null, kind: a.kind, from: [r2(a.from[0], 1e4), r2(-a.from[1], 1e4)], to: [r2(a.to[0], 1e4), r2(-a.to[1], 1e4)], bend: a.bend ?? 0, color: (a.colour ?? '#000000').toLowerCase(), start: a.start ?? null, end: a.end ?? null})),
    straight: logicalStraight(m, (m.arrows ?? []).filter((a: any) => !(a.kind === 'curved' || a.kind === 'fishhook')).map((a: any) => ({kind: a.kind, x1: r2(a.from[0], 1e4), y1: r2(-a.from[1], 1e4), x2: r2(a.to[0], 1e4), y2: r2(-a.to[1], 1e4), color: (a.colour ?? '#000000').toLowerCase(), head: a.end ?? (['cut', 'line', 'curve'].includes(a.kind) ? 'none' : 'full'), tail: a.start ?? (a.kind === 'resonance' ? 'full' : 'none')}))),      captions: (m.captions ?? []).map((c: any, k: number) => ({text: c.text, role: numberCaps.has(k) ? 'number' : roleOf(k), x: r2(c.x, 1e4), y: r2(-c.y, 1e4), size: c.size ?? null, align: c.align ?? null, color: c.colour ? c.colour.toLowerCase() : null, on: c.on ? {arrow: (m.arrows ?? []).findIndex((a: any) => a.id === c.on.arrow), side: c.on.side} : null})),
    boxes: (m.shapes ?? []).map((s: any) => ({kind: s.kind, x1: r2(s.from[0], 1e4), y1: r2(-s.from[1], 1e4), x2: r2(s.to[0], 1e4), y2: r2(-s.to[1], 1e4)})),
    numbers: numberReqs.map((n: NumberReq) => { const c = m.captions?.[n.caption]; return {ref: refs[n.atom] ?? null, text: c?.text ?? null, x: c ? r2(c.x, 1e4) : null, y: c ? r2(-c.y, 1e4) : null, size: c?.size ?? null}; }),
    annotations: m.annotations ?? [],
    delocalized: (m.annotations ?? []).filter((a: any) => a.keyword === 'figure-arrow-groups').flatMap((a: any) => JSON.parse(a.content)).filter((g: any) => g.kind === 'delocalization').map((g: any) => {
      const a = m.arrows?.[g.indices[0]]; return {center: g.center, kind: a?.kind, points: a?.curve?.points.length ?? 0,
        path: a?.curve?.points.map((p: any) => [p.at[0], -p.at[1]]), head: a?.end ?? 'none', tail: a?.start ?? 'none'};
    }),
    newman: (m.annotations ?? []).filter((a: any) => a.keyword === 'figure-arrow-groups').flatMap((a: any) => JSON.parse(a.content)).filter((g: any) => g.kind === 'newman').map((g: any) => {
      return g.indices.map((i: number, k: number) => {
        const a = m.arrows?.[i];
        return a && {ref: g.refs?.[k], from: [a.from[0], -a.from[1]], to: [a.to[0], -a.to[1]], head: a.end, tail: a.start};
      });
    }),
    style: m.style ? {preset: m.style.preset, bond: m.style.bond, line: m.style.line, labelFont: m.style.labelFont, labelSize: m.style.labelSize, captionFont: m.style.captionFont, captionSize: m.style.captionSize} : null,
  };
}

// A fresh page: a .cdxml file (CDXML alone, no Octet JSON) read with Octet's own CDXML reader, as ChemDraw users get it.
(window as any).readCdxml = async (text: string, refs: string[] = [], numberReqs: NumberReq[] = [], ids: string[] = [], roles: string[] = []) => {
  const r = readOct(text);
  restoreTsHydrogens(r.mol, text);
  return {...viewOf(r.mol, refs, numberReqs, ids, roles), lost: r.lost, foreign: !!r.foreign};
};

// ---------------------------------------------------------------- main ---------
function placeFigure(mol: any, ctx: Ctx, job: any, T: Record<string, number>) {
  const before = atomPxOf(mol);

  // 1. label-label bonds (after the folded hydrogens have their side: it decides how much line shows)
  let t = now();
  placeFoldedHydrogens(mol, ctx, job);
  keepHydrogenSides(mol, ctx, job);
  T.labels = now() - t;
  const lengthen = lengthenLabelBonds(mol, ctx, job);
  const stretched = stretchArrowBonds(mol, job);
  T.lengthen = lengthen.ms;
  // captions tied to an atom (residue labels) move with it
  const followCaptions = (was: Pt[]) => {
    const after = atomPxOf(mol);
    for (const t of (job.attached ?? []) as {caption: number; atom: number}[]) {
      const c = mol.captions[t.caption];
      if (!c) continue;
      c.x = +(c.x + (after[t.atom][0] - was[t.atom][0]) / L).toFixed(4); c.y = +(c.y - (after[t.atom][1] - was[t.atom][1]) / L).toFixed(4);
    }
  };
  followCaptions(before);
  t = now();
  placeDoubleBondSides(mol, ctx, job);
  fitShortHashes(mol, ctx);
  placeLonePairs(mol, ctx, job);
  // placeLonePairs handles atom, bond and forming-bond targets together.
  placeRadicals(mol, ctx, job);
  placeOxidation(mol, ctx, job);
  T.pairs = now() - t;
  // 2. circled charges
  const charges = placeCharges(mol, ctx, job);
  // a ring squeezed against a bonded label: show LINE_SHOW of the line between them; the ring keeps its seat at its
  // own atom and moves away with it
  const squeezed = new Set<number>([...charges.rows, ...squeezedFixed(mol, ctx, job)].flatMap((r: any) => (r.squeezed ?? []).map((j: number) =>
    mol.bonds.findIndex((b: any) => b.type !== HBOND && b.atoms.includes(r.atom) && b.atoms.includes(j)))).filter((bi: number) => bi >= 0));
  if (squeezed.size) {
    const was = atomPxOf(mol), more = lengthenLabelBonds(mol, ctx, job, squeezed);
    followCaptions(was);
    lengthen.rows.push(...more.rows);
  }
  T.charges = charges.ms;
  // a number with no seat that keeps every rule beside its atom's ring: the ring and the number are seated together
  const joint = seatWithNumbers(mol, ctx, job);
  T.joint = joint.ms;
  // boxes around their atoms' letters and marks
  const boxed = fitBoxes(mol, ctx, job);
  placeTsMarks(mol, ctx, job.tsFrames);
  T.boxes = boxed.ms;
  // 3. curved arrows (first, leaving the numbers' seats free where they can), 4. numbers (after the arrows), 5. titles
  const seats = placeNumbers(mol, ctx, job, [], true).seats;
  const routed = routeArrows(mol, ctx, job, seats);
  T.arrows = routed.ms;
  const curvedPolys = routed.done.flatMap((p) => p.polys);
  const numbers = placeNumbers(mol, ctx, job, curvedPolys);
  T.numbers = numbers.ms;
  for (const p of routed.done) mol.arrows!.push(p.arrow);
  t = now();
  const titles = placeTitles(mol, ctx, job, curvedPolys);
  T.titles = now() - t;
  const names: string[] = [...(job.straightNames ?? []).slice(0, mol.arrows!.length - routed.done.length), ...routed.done.map((p) => p.req.id)];
  while (names.length < mol.arrows!.length) names.push(`arrow${names.length}`);

  return {mol, before, lengthen, stretched, charges, joint, boxed, numbers, titles, names,
          routed: {problems: routed.problems, done: routed.done.map(({req, info}) => ({req, info}))}};
}

function restorePlacement(prepared: any, signature: string) {
  if (!prepared || prepared.signature !== signature) return null;
  const placed: ReturnType<typeof placeFigure> = JSON.parse(prepared.data);
  // Placement can refine the stroke pitch. Rebuild all derived metrics from
  // the selected style, including the pitch of short hashed wedges.
  return {placed, ctx: makeCtx(placed.mol)};
}

function layoutFigure(input: any, planning: boolean) {
  const {prepared, ...job} = input;
  if (!job.rules) throw new Error('job.rules missing: the page reads the rules the checks judge from rules.py (octet_draw.py build_job)');
  R = job.rules;
  const T: Record<string, number> = {}, tAll = now();
  const style = {...DEFAULT_STYLE, ...(job.style ?? {})};
  const initial = makeCtx({style});
  const refs: string[] = job.refs ?? [];
  // A snapshot is private to a measured job. A different page instruction
  // or font metric invalidates it. No live page or DOM nodes are retained.
  const signature = JSON.stringify([job, fontCheck(initial)]);
  const saved = planning ? null : restorePlacement(prepared, signature);
  const ctx = saved?.ctx ?? initial;
  const {f, pt, measure} = ctx;
  let placed: ReturnType<typeof placeFigure>;
  if (saved) {
    placed = saved.placed;
  } else {
    const source = parse(job.doc);
    restoreTsHydrogens(source);
    source.style = style;
    source.arrows ??= [];
    source.captions ??= [];
    placed = placeFigure(source, ctx, job, T);
  }
  const {mol, before, lengthen, stretched, charges, joint, boxed, numbers, titles, names, routed} = placed;
  const snapshot = planning ? {signature, data: JSON.stringify(placed)} : undefined;
  let t = now();
  // Only the selected layout crosses the file boundary.
  let M = mol, oct = '', cdxmlText = '', lost = {}, foreign = false;
  if (!planning) {
    t = now();
    oct = writeOct(mol, mol.style, {}, tsCdxml(mol));
    const re = readOct(oct);
    M = re.mol;
    lost = re.lost;
    foreign = !!re.foreign;
    restoreTsHydrogens(M);
    cdxmlText = fitChemDrawPages(oct.slice(0, oct.lastIndexOf('<!--Octet 1 ')));
    T.save_reload = now() - t;
  }
  t = now();
  const {d, cls, canvas, g, bounds, geometry} = measureScene(M, ctx, planning, names,
    ((job.attached ?? []) as {caption: number; atom: number}[]).filter((t) => job.captionRoles?.[t.caption] === 'label_number'));
  const svg = planning ? undefined : exportSvg(canvas, bounds, pt, names);
  T[planning ? 'geometry' : 'draw_export'] = now() - t;

  // ---- measurements on the live canvas (the browser's own font metrics) ----
  t = now();
  const P = (v: number) => r2(v / pt, 1000), PB = (b: Box | null | undefined) => (b ? [P(b[0]), P(b[1]), P(b[2]), P(b[3])] : null), PP = (p: Pt) => [P(p[0]), P(p[1])];
  const px = atomPxOf(M);
  const refOf = (i: number) => refs[+(M.atoms[i].hiddenNumber ?? -1)] ?? `#${i}`;
  const texts = [...g.querySelectorAll('text')].map((el: any) => {
    const b = el.getBBox(), k = inkOfText(el, glyphInk), id = el.getAttribute('id') ?? '';
    return {el, caption: id.startsWith('role-caption-') ? +id.slice(13) : null, text: el.textContent as string, ink: (k ? [k[0], k[1], k[2], k[3]] : [b.x, b.y, b.x + b.width, b.y + b.height]) as Box, line: [b.x, b.y, b.x + b.width, b.y + b.height] as Box};
  });
  const labelTexts = texts.filter((x) => x.caption === null);          // the label pieces, in d.labels order
  const pcs = piecesOf(M, d, ctx), pieceAtom = new Map<number, number>();
  pcs.forEach((list, i) => list.forEach((p) => pieceAtom.set(p.k, i)));
  const curvedM: any[] = (M.arrows ?? []).filter((a: any) => a.kind === 'curved' || a.kind === 'fishhook');     // (a file without arrows reads back with none)
  const straightM: any[] = (M.arrows ?? []).filter((a: any) => !(a.kind === 'curved' || a.kind === 'fishhook'));
  const rq: CurvedReq[] = job.curved ?? [];
  const placedIds = routed.done.map((p) => p.req.id);
  const numberCaps = new Set((job.numbers ?? []).map((n: NumberReq) => n.caption));
  const capIndex = new Map<number, number>((M.captions ?? []).map((c: any, k: number) => [c.id, k]));
  const roleOf = (k: number) => job.captionRoles?.[k] ?? 'text';

  // atoms
  const atomsOut: Record<string, any> = {};
  M.atoms.forEach((a: any, i: number) => { atomsOut[refOf(i)] = {x_pt: P(px[i][0]), y_pt: P(px[i][1]), label_box_pt: PB(d.label[i] as Box), moved_pt: [P(px[i][0] - before[i][0]), P(px[i][1] - before[i][1])]}; });
  const pairsOut = d.electrons.filter((e: any) => e.key?.startsWith('pair')).map((e: any) => {
    const z = f.size * ctx.ratio(M.atoms[e.atom]);
    return {ref: refOf(e.atom), key: e.key, center_pt: PP(e.at), radius_pt: P(0.09 * z),
      dots_pt: pairDots(px[e.atom], e.at, z).map(PP)};
  });
  const radicalsOut = d.electrons.filter((e: any) => e.key?.startsWith('radical')).map((e: any) => ({ref: refOf(e.atom), key: e.key, center_pt: PP(e.at), multiplier: e.multiplier ?? 1, radius_pt: P(.1 * f.size * ctx.ratio(M.atoms[e.atom]))}));
  // bonds: atom-to-atom length, visible line, labels at the ends, lengthened or not
  const lengthened = new Map<number, any>(lengthen.rows.map((r: any) => [r.bond, r]));
  const stretchedBy = new Map<number, any>(stretched.map((r: any) => [r.bond, r]));
  const bondsOut = M.bonds.map((b: any, bi: number) => {
    const v = bondVisible(M, d, ctx, cls, bi), labels = (d.label[b.atoms[0]] ? 1 : 0) + (d.label[b.atoms[1]] ? 1 : 0), lr = lengthened.get(bi);
    return {a: refOf(b.atoms[0]), b: refOf(b.atoms[1]), order: b.type === HBOND ? 0 : b.type, hbond: b.type === HBOND || undefined, length_pt: P(dist(px[b.atoms[0]], px[b.atoms[1]])), visible_line_pt: v ? P(v.visible) : null,
      ...(stretchedBy.has(bi) ? {stretched_for: stretchedBy.get(bi).arrow, stretch_ratio: stretchedBy.get(bi).ratio} : {}),
      labels, hidden_h: b.atoms.some((i: number) => M.atoms[i].hidden), lengthened: !!lr && lr.moved_px > 0.05, ...(lr ? {length_before_pt: P(lr.length_before_px), target_pt: lr.target_px === null ? null : P(lr.target_px)} : {})};
  });
  // curved arrows: ends, and what each end reads as (readEnd: an atom's symbol letters or bare vertex, or a bond's axis)
  const symbolBox = (j: number): Box | null => ownSymbol(M, pcs, px, j);
  const nearestTarget = (p: Pt, pairRef?: string) => {
    if (pairRef) {
      const pair = d.electrons.find((e: any) => e.key?.startsWith('pair') && refOf(e.atom) === pairRef && dist(p, e.at) <= PAIR_GAP + .2);
      if (pair) return {kind: 'atom', refs: [pairRef], distance_pt: P(dist(p, pair.at))};
    }
    const r = readEnd(M, px, symbolBox, p, d, cls);
    if (r.kind === 'bond') { const b = M.bonds[r.bond]; return {kind: 'bond', refs: [refOf(b.atoms[0]), refOf(b.atoms[1])], distance_pt: P(r.dB)}; }
    return {kind: 'atom', refs: [refOf(r.atom)], distance_pt: P(r.dA)};
  };
  const curvedOut = curvedM.map((a: any, k: number) => {
    const request = routed.done[k]?.req;
    const sourcePairRef = request?.src.kind === 'atom' && request.electrons !== 1 ? refs[request.src.atoms[0]] : undefined;
    const s: Pt = [a.from[0] * L, -a.from[1] * L], e: Pt = [a.to[0] * L, -a.to[1] * L];
    const path = arrowPath(a, L) as Pt[];
    let len = 0; for (let q = 1; q < path.length; q++) len += dist(path[q - 1], path[q]);
    const id = placedIds[k] ?? `curved${k}`, req = rq.find((r) => r.id === id);
    return {id, kind: a.kind, electrons: a.kind === 'fishhook' ? 1 : 2, color: (a.colour ?? '#000000').toLowerCase(), start_head: a.start ?? 'none', end_head: a.end ?? (a.kind === 'fishhook' ? 'half' : 'full'),
      start_pt: PP(s), end_pt: PP(e), start_ref: req?.src.kind === 'atom' && d.electrons.some((m: any) => m.atom === req.src.atoms[0] && m.key?.startsWith(req.electrons === 1 ? 'radical' : 'pair') && dist(m.at, s) / pt <= 2)
        ? {kind: 'atom', refs: [refOf(req.src.atoms[0])]} : nearestTarget(s, sourcePairRef), end_ref: nearestTarget(e), bend: a.bend ?? 0, length_pt: P(len),
      requested: req ? {from: req.src, to: req.snk} : null};
  });
  // numbers: the glyph ink of each number and its room
  const numbersOut = (job.numbers ?? []).map((n: NumberReq) => {
    const c = M.captions?.[n.caption], tx = c ? texts.find((x) => x.caption === c.id) : undefined, row = numbers.rows.find((r: any) => r.caption === n.caption);
    if (!c || !tx) return {ref: refOf(n.atom), text: c?.text ?? null, box_pt: null, size_pt: c?.size ?? null, placed: false, refused: row?.refused ?? null};
    return {ref: refOf(n.atom), text: c.text, box_pt: PB(tx.ink), size_pt: c.size ?? M.style!.captionSize, placed: !row?.refused,
      own_gap_pt: row?.own_gap_px !== undefined ? P(row.own_gap_px) : null, nearest_other_gap_pt: row?.nearest_other_gap_px !== undefined ? P(row.nearest_other_gap_px) : null, direction_deg: row?.deg ?? null};
  });
  // charges: circles (center and outer diameter from the ring's polygons) and charges written as text
  const chargesOut: any[] = [];
  M.atoms.forEach((a: any, i: number) => {
    if (!a.charge) return;
    const ring = d.electrons.find((e: any) => e.atom === i && e.key === 'charge' && a.circled);
    if (ring) {
      const c = ring.at as Pt, z = f.size * ctx.ratio(a), R = 0.34 * z + f.line / 2;
      const own = d.polygons.filter((poly: number[][], k: number) => cls[k] === 'mark' && poly.every(([x, y]) => Math.hypot(x - c[0], y - c[1]) <= R + 0.6));
      const outer = Math.max(0, ...own.flat().map(([x, y]: number[]) => Math.hypot(x - c[0], y - c[1])));
      const bars = own.length - 40;
      chargesOut.push({ref: refOf(i), charge: a.charge, kind: 'circle', center_pt: PP(c), outer_d_pt: P(2 * outer), default_outer_d_pt: P(2 * R), sign_bars: bars,
        center_to_atom_bonds: r2(dist(c, px[i]) / L, 1000), angle_deg: a.angles?.charge ?? null});
    } else {
      const signs = pcs[i].filter((p) => p.sign), sb = union(signs.map((p) => p.box));
      chargesOut.push({ref: refOf(i), charge: a.charge, kind: 'text', text: signs.map((p) => p.text).join('') || null, center_pt: sb ? PP([(sb[0] + sb[2]) / 2, (sb[1] + sb[3]) / 2]) : null, outer_d_pt: null, box_pt: PB(sb),
        size_pt: signs.length ? r2(d.labels[signs[0].k].size / pt, 100) : null});
    }
  });
  // captions: titles, texts, residue labels, conditions, numbers (glyph ink boxes)
  // (the numbers are listed under "numbers" only)
  const textsOut = texts.filter((x) => x.caption !== null && !numberCaps.has(capIndex.get(x.caption!) ?? -1)).map((x) => {
    const k = capIndex.get(x.caption!) ?? -1;
    const number = roleOf(k) === 'label_number' && job.attached?.find((t: any) => t.caption === k);
    return {text: x.text, role: roleOf(k), caption: k, box_pt: PB(x.ink), size_pt: r2((M.captions![k]?.size ?? M.style!.captionSize), 100),
      ...(number ? {numbered_atom: refOf(number.atom)} : {})};
  });
  const piecesOut = labelTexts.map((x, k) => ({ref: pieceAtom.has(k) ? refOf(pieceAtom.get(k)!) : null, text: x.text, box_pt: PB(x.ink), size_pt: r2(d.labels[k]?.size / pt, 100)}));
  const font = fontCheck(ctx), fontProblems: string[] = [];
  if (font.checked && Math.abs(font.ratio - 1) > FONT_WIDTH_TOL)
    fontProblems.push(`font: the browser has no ${font.font} or a font with its widths (Liberation Sans, Arimo): text is ${r2(Math.abs(font.ratio - 1) * 100, 10)} % ${font.ratio > 1 ? 'wider' : 'narrower'} than ${font.font}, so labels, gaps and visible lines are measured, and the PNG drawn, in another font (install Arial or Liberation Sans, for example the package fonts-liberation)`);
  T.measure = now() - t;

  // ---- what the saved file holds, read back (the reloaded drawing and its CDXML part alone) ----
  const view = (m: any) => viewOf(m, refs, job.numbers ?? [], placedIds, job.captionRoles ?? []);
  const reload = {...view(M), lost, foreign};
  T.total_page = now() - tAll;
  return {
    ...(planning ? {geometry, prepared: snapshot} : {oct, cdxml: cdxmlText, svg}), names, reload, meta: {refs, numbers: job.numbers ?? [], curvedIds: placedIds, captionRoles: job.captionRoles ?? []},
    report: {
      units: 'pt, the SVG frame (x right, y down)', px_per_pt: pt, svg_bounds_pt: PB(bounds),
      atoms: atomsOut, bonds: bondsOut, curved: curvedOut, numbers: numbersOut, charges: chargesOut, lone_pairs: pairsOut, radicals: radicalsOut, texts: textsOut, label_pieces: piecesOut,
      straight_arrows: straightM.map((a: any) => ({kind: a.kind, from_pt: PP([a.from[0] * L, -a.from[1] * L]), to_pt: PP([a.to[0] * L, -a.to[1] * L]), color: (a.colour ?? '#000000').toLowerCase()})),
      lengthening: {target_visible_line_pt: lengthen.target_px === null ? null : P(lengthen.target_px), target_estimated: lengthen.target_estimated, reference_bonds: lengthen.reference_bonds, skipped: lengthen.skipped.map((s: any) => ({...s, a: refOf(M.bonds[s.bond].atoms[0]), b: refOf(M.bonds[s.bond].atoms[1])})),
        bonds: lengthen.rows.map((r: any) => ({a: refOf(M.bonds[r.bond].atoms[0]), b: refOf(M.bonds[r.bond].atoms[1]), moved: refOf(r.moving), moved_end_named: r.named, branch_atoms: r.branch.length, moved_pt: P(r.moved_px), length_before_pt: P(r.length_before_px), length_pt: P(r.length_px),
          length_bonds: r2(r.length_px / L, 1000), visible_before_pt: r.visible_before_px === null ? null : P(r.visible_before_px), visible_pt: r.visible_px === null ? null : P(r.visible_px), target_pt: r.target_px === null ? null : P(r.target_px)}))},
      charge_placement: charges.rows.map((r: any) => ({...r, ref: refOf(r.atom)})),
      joint_seats: joint.rows.map((r: any) => (r.atom === undefined ? {stuck: r.stuck.map(refOf)} : {ref: refOf(r.atom), rings: r.rings.map(refOf), kept: r.kept && {ring: refOf(r.kept.ring), angle: r.kept.angle}})),
      boxes_grown: boxed.rows,
      routes: routed.done.map((p) => ({id: p.req.id, ...p.info})),
      number_placement: numbers.rows.map((r: any) => ({...r, ref: refOf(r.atom)})),
      titles,
      font_check: font,
      problems: [...routed.problems, ...numbers.problems, ...fontProblems],
      // a bond between two labels in a ring keeps its length (a ring cannot be lengthened on one side)
      notes: lengthen.skipped.map((s: any) => `bond ${refOf(M.bonds[s.bond].atoms[0])}-${refOf(M.bonds[s.bond].atoms[1])} between two labels is a ring bond: not lengthened (a ring cannot be lengthened on one side); visible line ${bondsOut[s.bond]?.visible_line_pt ?? '?'} pt`),
      reload: {lost, foreign},
      timings_ms: T,
    },
  };
};

(window as any).drawFigure = (job: any) => layoutFigure(job, false);
(window as any).measureLayouts = (jobs: any[]) => jobs.map(job => layoutFigure(job, true));
