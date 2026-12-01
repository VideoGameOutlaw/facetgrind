// Pure drawing functions: state in, SVG markup out.

import { polygon, type Facet, type Run, type TreeNode } from './planar.ts';
import { Q } from './rational.ts';

export const SIZE = 10; // the plate shows 0..SIZE in both directions
const X0 = 40;
const Y0 = 440;
const UNIT = 42;

export const px = (x: number): number => X0 + x * UNIT;
export const py = (y: number): number => Y0 - y * UNIT;
export const fromPx = (x: number): number => (x - X0) / UNIT;
export const fromPy = (y: number): number => (Y0 - y) / UNIT;

const f1 = (v: number): string => v.toFixed(1);
type P = readonly [number, number];

function points(p: readonly P[]): string {
  return p.map(([x, y]) => `${f1(px(x))},${f1(py(y))}`).join(' ');
}

// A brilliant seen from above: girdle, crown facets and table, lit from the upper left.
export function gem(poly: readonly P[]): string {
  if (poly.length < 3) return poly.length === 2 ? `<polyline class="girdle" points="${points(poly)}"/>` : '';
  const cx = poly.reduce((s, p) => s + p[0], 0) / poly.length;
  const cy = poly.reduce((s, p) => s + p[1], 0) / poly.length;
  const mid = poly.map((p, i): P => {
    const q = poly[(i + 1) % poly.length]!;
    return [(p[0] + q[0]) / 2, (p[1] + q[1]) / 2];
  });
  const table = mid.map((p): P => [cx + (p[0] - cx) * 0.56, cy + (p[1] - cy) * 0.56]);
  let s = `<polygon class="body" points="${points(poly)}"/>`;
  const shade = (pts: P[], alpha: number): string => `<polygon class="shade" style="fill:rgba(var(--gem),${alpha.toFixed(2)})" points="${points(pts)}"/>`;
  poly.forEach((p, i) => {
    const prev = (i + poly.length - 1) % poly.length;
    const light = (x: number, y: number): number => {
      const dx = x - cx;
      const dy = y - cy;
      const r = Math.hypot(dx, dy) || 1;
      return 0.36 + (0.24 * (dx * 0.6 - dy * 0.8)) / r;
    };
    s += shade([p, mid[i]!, table[i]!], light((p[0] + mid[i]![0]) / 2, (p[1] + mid[i]![1]) / 2) + 0.05);
    s += shade([p, table[i]!, table[prev]!], light(p[0], p[1]) - 0.1);
    s += shade([p, table[prev]!, mid[prev]!], light((p[0] + mid[prev]![0]) / 2, (p[1] + mid[prev]![1]) / 2));
  });
  s += shade(table, 0.16);
  return s + `<polygon class="girdle" points="${points(poly)}"/>`;
}

// The part of a facet's line inside the frame.
export function segment(f: { a: Q[]; b: Q }): [P, P] | null {
  const [a, b, c] = [f.a[0]!.num(), f.a[1]!.num(), f.b.num()];
  const hits: P[] = [];
  const push = (x: number, y: number): void => {
    if (x < -1e-9 || x > SIZE + 1e-9 || y < -1e-9 || y > SIZE + 1e-9) return;
    if (hits.every((h) => Math.hypot(h[0] - x, h[1] - y) > 1e-6)) hits.push([x, y]);
  };
  if (b !== 0) {
    push(0, c / b);
    push(SIZE, (c - a * SIZE) / b);
  }
  if (a !== 0) {
    push(c / a, 0);
    push((c - b * SIZE) / a, SIZE);
  }
  return hits.length >= 2 ? [hits[0]!, hits[1]!] : null;
}

function line(f: { a: Q[]; b: Q }, cls: string): string {
  const s = segment(f);
  if (!s) return '';
  return `<line class="${cls}" x1="${f1(px(s[0][0]))}" y1="${f1(py(s[0][1]))}" x2="${f1(px(s[1][0]))}" y2="${f1(py(s[1][1]))}"/>`;
}

export interface Scene {
  given: Facet[]; // the user's facets, without the frame
  frame: Facet[];
  cuts: Facet[];
  lastCut: boolean; // the newest cut was made in this very step
  path: P[];
  removed: P | null;
  pieces: { facets: Facet[]; status: TreeNode['status'] }[];
  best: P | null;
  objective: P;
  level: Q | null;
}

export function sceneAt(run: Run, t: number, given: Facet[], frame: Facet[], objective: P): Scene {
  const cuts: Facet[] = [];
  const path: P[] = [[0, 0]];
  let lastCut = false;
  let removed: P | null = null;
  let best: P | null = null;
  let level: Q | null = null;
  const num = (p: readonly Q[]): P => [p[0]!.num(), p[1]!.num()];
  run.events.slice(0, t + 1).forEach((e, i) => {
    if (e.kind === 'pivot') path.push(num(e.to));
    if (e.kind === 'cut') {
      cuts.push(e.facet);
      lastCut = i === t;
      removed = i === t ? num(e.point) : null;
    }
    if (e.kind === 'node' && e.node.status === 'integral') best = num(e.node.point!);
    if (e.kind === 'end') {
      best = e.point ? num(e.point) : best;
      level = e.value;
    }
  });
  const pieces = visibleNodes(run, t)
    .filter((n) => n.status !== 'split')
    .map((n) => ({ facets: n.facets, status: n.status }));
  return { given, frame, cuts, lastCut, path, removed, pieces: run.tree.length > 0 ? pieces : [], best, objective, level };
}

// The tree as it was known after event t.
export function visibleNodes(run: Run, t: number): TreeNode[] {
  if (run.tree.length === 0) return [];
  const seen = new Map<number, TreeNode>();
  for (const e of run.events.slice(0, t + 1)) if (e.kind === 'node') seen.set(e.node.id, e.node);
  return run.tree
    .filter((n) => n.parent < 0 || seen.get(n.parent)?.status === 'split')
    .map((n) => seen.get(n.id) ?? { ...n, status: n.status === 'infeasible' ? 'infeasible' : 'open' });
}

export function drawScene(s: Scene): string {
  let o = `<rect class="rough" fill="url(#hatch)" x="${px(0)}" y="${py(SIZE)}" width="${SIZE * UNIT}" height="${SIZE * UNIT}"/>`;
  const base = [...s.given, ...s.frame];
  o += '<g clip-path="url(#frame)">';
  const rough = polygon(base);
  const now = polygon([...base, ...s.cuts]);
  if (s.cuts.length > 0 && rough.length > 2) o += `<polygon class="body" points="${points(rough)}"/><polygon class="ground" fill="url(#hatch2)" points="${points(rough)}"/>`;
  if (s.pieces.length > 1) {
    if (rough.length > 2) o += `<polygon class="body" points="${points(rough)}"/><polygon class="ground" fill="url(#hatch2)" points="${points(rough)}"/>`;
    for (const p of s.pieces) {
      const poly = polygon(p.facets);
      const alpha = p.status === 'integral' ? 0.75 : p.status === 'bounded' ? 0.14 : 0.42;
      if (poly.length > 2) o += `<polygon class="piece" style="fill:rgba(var(--gem),${alpha})" points="${points(poly)}"/>`;
      else if (poly.length > 0) o += poly.map((q) => `<circle class="tip" r="3" cx="${f1(px(q[0]))}" cy="${f1(py(q[1]))}"/>`).join('');
    }
  } else {
    o += gem(now);
    if (now.length > 0 && now.length < 3) o += now.map((q) => `<circle class="tip" r="3" cx="${f1(px(q[0]))}" cy="${f1(py(q[1]))}"/>`).join('');
  }
  for (const f of s.given) o += line(f, 'given');
  s.cuts.forEach((f, i) => {
    if (i >= s.cuts.length - 6) o += line(f, 'cutline');
  });
  o += '</g>';
  // The lattice, as drilled holes.
  const all = [...base, ...s.cuts];
  for (let x = 0; x <= SIZE; ++x)
    for (let y = 0; y <= SIZE; ++y) {
      const inside = all.every((f) => f.a[0]!.num() * x + f.a[1]!.num() * y <= f.b.num() + 1e-9);
      o += `<circle class="hole${inside ? ' in' : ''}" r="${inside ? 2.6 : 2}" cx="${px(x)}" cy="${py(y)}"/>`;
    }
  if (s.level !== null && (s.objective[0] !== 0 || s.objective[1] !== 0))
    o += `<g clip-path="url(#frame)">${line({ a: [Q.of(s.objective[0]), Q.of(s.objective[1])], b: s.level }, 'level')}</g>`;
  if (s.path.length > 1) o += `<polyline class="path" points="${points(s.path)}"/>`;
  const tip = s.path[s.path.length - 1]!;
  const onBest = s.best !== null && Math.hypot(s.best[0] - tip[0], s.best[1] - tip[1]) < 1e-9;
  if (s.best !== null) o += `<circle class="hole best" r="7" cx="${f1(px(s.best[0]))}" cy="${f1(py(s.best[1]))}"/>`;
  if (!onBest) o += `<circle class="tip" r="6" cx="${f1(px(tip[0]))}" cy="${f1(py(tip[1]))}"/>`;
  if (s.removed) {
    const [x, y] = [px(s.removed[0]), py(s.removed[1])];
    o += `<path class="gone" d="M${f1(x - 7)} ${f1(y - 7)}l14 14m0 -14l-14 14"/>`;
  }
  // Scale along the frame.
  o += `<rect class="frame" x="${px(0)}" y="${py(SIZE)}" width="${SIZE * UNIT}" height="${SIZE * UNIT}"/>`;
  for (let k = 0; k <= SIZE; ++k) {
    o += `<line class="tick" x1="${px(k)}" y1="${py(0)}" x2="${px(k)}" y2="${py(0) + 6}"/><line class="tick" x1="${px(0)}" y1="${py(k)}" x2="${px(0) - 6}" y2="${py(k)}"/>`;
    if (k % 2 === 0) o += `<text class="axis" x="${px(k)}" y="${py(0) + 21}">${k}</text><text class="axis" x="${px(0) - 17}" y="${py(k) + 4.5}">${k}</text>`;
  }
  return o;
}

const MARK: Record<TreeNode['status'], string> = { open: 'open', split: '', integral: 'whole', infeasible: 'empty', bounded: 'no better' };

export function drawTree(nodes: TreeNode[]): { markup: string; width: number; height: number } {
  if (nodes.length === 0) return { markup: '', width: 480, height: 40 };
  const kids = new Map<number, TreeNode[]>();
  for (const n of nodes) kids.set(n.parent, [...(kids.get(n.parent) ?? []), n]);
  const pos = new Map<number, P>();
  let leaf = 0;
  let deep = 0;
  const place = (n: TreeNode, depth: number): number => {
    deep = Math.max(deep, depth);
    const c = kids.get(n.id) ?? [];
    const x = c.length === 0 ? leaf++ : c.map((k) => place(k, depth + 1)).reduce((s, v) => s + v, 0) / c.length;
    pos.set(n.id, [x, depth]);
    return x;
  };
  place(nodes[0]!, 0);
  const gap = leaf <= 1 ? 160 : Math.max(58, Math.min(110, 440 / leaf));
  const width = Math.max(480, leaf * gap + 30);
  const left = (width - leaf * gap) / 2;
  const at = (id: number): P => {
    const [x, d] = pos.get(id)!;
    return [left + (x + 0.5) * gap, 24 + d * 62];
  };
  let o = '';
  for (const n of nodes)
    if (n.parent >= 0) {
      const [x1, y1] = at(n.parent);
      const [x2, y2] = at(n.id);
      o += `<path class="branch" d="M${f1(x1)} ${y1 + 9}L${f1(x2)} ${y2 - 9}"/>`;
    }
  const labels = leaf <= 8;
  for (const n of nodes) {
    const [x, y] = at(n.id);
    const fill = n.status === 'integral' ? 'var(--lap)' : n.status === 'infeasible' ? 'var(--paper2)' : n.status === 'bounded' ? 'rgba(var(--gem),.2)' : 'rgba(var(--gem),.65)';
    o += `<path class="branch" style="fill:${fill}" d="M${f1(x)} ${y - 9}l9 9l-9 9l-9 -9z"><title>${n.label}${n.value ? ', ' + n.value.toString() : ''}</title></path>`;
    if (n.status === 'infeasible') o += `<path class="gone" d="M${f1(x - 4)} ${y - 4}l8 8m0 -8l-8 8"/>`;
    if (labels) {
      const value = n.value && n.value.toString().length <= 8 ? n.value.toString() : n.value ? n.value.num().toFixed(2) : '';
      o += `<text class="tlabel" x="${f1(x)}" y="${y + 25}">${n.parent < 0 ? value : n.label}</text>`;
      if (n.parent >= 0 && n.status !== 'split') o += `<text class="tlabel small" x="${f1(x)}" y="${y + 40}">${n.status === 'infeasible' ? 'empty' : value || MARK[n.status]}</text>`;
    }
  }
  return { markup: o, width, height: 76 + deep * 62 };
}

// The index wheel: 96 teeth, needle along the objective.
export function drawDial(c: P): string {
  let o = '<circle r="52" fill="none" class="frame"/><circle r="40" fill="none" class="frame"/>';
  for (let k = 0; k < 96; ++k) {
    const a = (k * Math.PI) / 48;
    const r = k % 12 === 0 ? 42 : k % 4 === 0 ? 45 : 48;
    o += `<line class="tick" x1="${f1(r * Math.cos(a))}" y1="${f1(r * Math.sin(a))}" x2="${f1(52 * Math.cos(a))}" y2="${f1(52 * Math.sin(a))}"/>`;
  }
  const len = Math.hypot(c[0], c[1]) || 1;
  const [x, y] = [(c[0] / len) * 36, (-c[1] / len) * 36];
  const [nx, ny] = [-y / 36, x / 36];
  o += `<line class="needle" x1="${f1(-x * 0.5)}" y1="${f1(-y * 0.5)}" x2="${f1(x)}" y2="${f1(y)}"/>`;
  o += `<path class="needle" d="M${f1(x)} ${f1(y)}L${f1(x * 0.7 + nx * 6)} ${f1(y * 0.7 + ny * 6)}L${f1(x * 0.7 - nx * 6)} ${f1(y * 0.7 - ny * 6)}z"/>`;
  return o + '<circle r="4" class="grip"/>';
}
