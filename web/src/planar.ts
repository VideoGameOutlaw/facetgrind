// A small exact solver for the plate: dictionary simplex (primal and dual), rounded cuts read off
// the dictionary, and branch and bound. Everything is rational; nothing is shared with the C++ code.

import { ONE, Q, ZERO } from './rational.ts';

export interface Facet {
  a: Q[]; // a . x <= b
  b: Q;
  kind: 'given' | 'cut' | 'branch';
}

export interface Plan {
  c: Q[]; // maximise c . x over x >= 0
  facets: Facet[];
}

export type LpStatus = 'optimal' | 'infeasible' | 'unbounded';

// basic_i = b_i - sum_j a_ij nonbasic_j,  z = z0 + sum_j d_j nonbasic_j.
// Variables 0..n-1 are the x, n+i is the slack of row i.
export class Dictionary {
  readonly n: number;
  private rows: Q[][] = [];
  private rhs: Q[] = [];
  private basic: number[] = [];
  private nonbasic: number[];
  private d: Q[];
  private z = ZERO;
  private slacks = 0;
  readonly path: Q[][] = []; // the point after every pivot
  pivots = 0;

  constructor(c: Q[]) {
    this.n = c.length;
    this.d = [...c];
    this.nonbasic = c.map((_, j) => j);
  }

  clone(): Dictionary {
    const o = new Dictionary(new Array<Q>(this.n).fill(ZERO));
    o.rows = this.rows.map((r) => [...r]);
    o.rhs = [...this.rhs];
    o.basic = [...this.basic];
    o.nonbasic = [...this.nonbasic];
    o.d = [...this.d];
    o.z = this.z;
    o.slacks = this.slacks;
    return o;
  }

  add(f: { a: Q[]; b: Q }): void {
    const row = new Array<Q>(this.nonbasic.length).fill(ZERO);
    let b = f.b;
    f.a.forEach((v, j) => {
      if (v.sign() === 0) return;
      const at = this.nonbasic.indexOf(j);
      if (at >= 0) {
        row[at] = row[at]!.add(v);
        return;
      }
      const i = this.basic.indexOf(j);
      b = b.sub(v.mul(this.rhs[i]!));
      this.rows[i]!.forEach((w, k) => {
        row[k] = row[k]!.sub(v.mul(w));
      });
    });
    this.rows.push(row);
    this.rhs.push(b);
    this.basic.push(this.n + this.slacks++);
  }

  point(): Q[] {
    const x = new Array<Q>(this.n).fill(ZERO);
    this.basic.forEach((v, i) => {
      if (v < this.n) x[v] = this.rhs[i]!;
    });
    return x;
  }
  value(): Q {
    return this.z;
  }

  private pivot(r: number, s: number): void {
    const row = this.rows[r]!;
    const p = row[s]!;
    const inv = ONE.div(p);
    const b = this.rhs[r]!.mul(inv);
    const fresh = row.map((v, k) => (k === s ? inv : v.mul(inv)));
    this.rows.forEach((o, i) => {
      if (i === r) return;
      const f = o[s]!;
      if (f.sign() === 0) return;
      this.rhs[i] = this.rhs[i]!.sub(f.mul(b));
      this.rows[i] = o.map((v, k) => (k === s ? f.mul(inv).neg() : v.sub(f.mul(fresh[k]!))));
    });
    const f = this.d[s]!;
    if (f.sign() !== 0) {
      this.z = this.z.add(f.mul(b));
      this.d = this.d.map((v, k) => (k === s ? f.mul(inv).neg() : v.sub(f.mul(fresh[k]!))));
    }
    this.rows[r] = fresh;
    this.rhs[r] = b;
    [this.basic[r], this.nonbasic[s]] = [this.nonbasic[s]!, this.basic[r]!];
    ++this.pivots;
    this.path.push(this.point());
  }

  // Primal simplex from a feasible dictionary, smallest index rule.
  primal(): LpStatus {
    for (;;) {
      let s = -1;
      this.d.forEach((v, k) => {
        if (v.sign() > 0 && (s < 0 || this.nonbasic[k]! < this.nonbasic[s]!)) s = k;
      });
      if (s < 0) return 'optimal';
      let r = -1;
      let best = ZERO;
      this.rows.forEach((row, i) => {
        if (row[s]!.sign() <= 0) return;
        const t = this.rhs[i]!.div(row[s]!);
        const c = r < 0 ? -1 : t.cmp(best);
        if (c < 0 || (c === 0 && this.basic[i]! < this.basic[r]!)) {
          r = i;
          best = t;
        }
      });
      if (r < 0) return 'unbounded';
      this.pivot(r, s);
    }
  }

  // Dual simplex from a dual feasible dictionary.
  dual(): LpStatus {
    for (;;) {
      let r = -1;
      this.rhs.forEach((b, i) => {
        if (b.sign() < 0 && (r < 0 || this.basic[i]! < this.basic[r]!)) r = i;
      });
      if (r < 0) return 'optimal';
      let s = -1;
      let best = ZERO;
      this.rows[r]!.forEach((v, k) => {
        if (v.sign() >= 0) return;
        const t = this.d[k]!.div(v);
        const c = s < 0 ? -1 : t.cmp(best);
        if (c < 0 || (c === 0 && this.nonbasic[k]! < this.nonbasic[s]!)) {
          s = k;
          best = t;
        }
      });
      if (s < 0) return 'infeasible';
      this.pivot(r, s);
    }
  }

  // From any dictionary: dual simplex on a zero objective reaches feasibility, then primal.
  solve(): LpStatus {
    if (this.rhs.some((b) => b.sign() < 0)) {
      const d = this.d;
      const n = this.nonbasic.slice();
      const z = this.z;
      this.d = d.map(() => ZERO);
      this.z = ZERO;
      // Remember the objective in terms of the original nonbasic variables.
      const obj = new Map<number, Q>();
      n.forEach((v, k) => obj.set(v, d[k]!));
      if (this.dual() === 'infeasible') return 'infeasible';
      this.d = this.d.map(() => ZERO);
      this.z = z;
      for (const [v, c] of obj) {
        if (c.sign() === 0) continue;
        const at = this.nonbasic.indexOf(v);
        if (at >= 0) {
          this.d[at] = this.d[at]!.add(c);
          continue;
        }
        const i = this.basic.indexOf(v);
        this.z = this.z.add(c.mul(this.rhs[i]!));
        this.rows[i]!.forEach((w, k) => {
          this.d[k] = this.d[k]!.sub(c.mul(w));
        });
      }
    }
    return this.primal();
  }

  // The rounded row of a fractional basic variable, translated back to x. Valid because every
  // slack is integral when the data are.
  roundedCut(facets: readonly Facet[]): Facet | null {
    let r = -1;
    let score = ZERO;
    this.basic.forEach((v, i) => {
      if (v >= this.n || this.rhs[i]!.isInt()) return;
      const f = this.rhs[i]!.sub(this.rhs[i]!.floor());
      const m = f.cmp(ONE.sub(f)) < 0 ? f : ONE.sub(f);
      if (r < 0 || m.cmp(score) > 0) {
        r = i;
        score = m;
      }
    });
    if (r < 0) return null;
    // x_B + sum floor(a_j) x_j <= floor(b)
    const a = new Array<Q>(this.n).fill(ZERO);
    let b = this.rhs[r]!.floor();
    a[this.basic[r]!] = ONE;
    this.rows[r]!.forEach((v, k) => {
      const f = v.floor();
      if (f.sign() === 0) return;
      const j = this.nonbasic[k]!;
      if (j < this.n) {
        a[j] = a[j]!.add(f);
        return;
      }
      const g = facets[j - this.n]!; // slack = g.b - g.a x
      g.a.forEach((w, t) => {
        a[t] = a[t]!.sub(f.mul(w));
      });
      b = b.sub(f.mul(g.b));
    });
    return { a, b, kind: 'cut' };
  }
}

export interface TreeNode {
  id: number;
  parent: number;
  label: string;
  facets: Facet[]; // all facets in force
  status: 'open' | 'split' | 'integral' | 'infeasible' | 'bounded';
  value: Q | null;
  point: Q[] | null;
}

export type Event =
  | { kind: 'start'; text: string }
  | { kind: 'pivot'; text: string; from: Q[]; to: Q[] }
  | { kind: 'cut'; text: string; facet: Facet; point: Q[] }
  | { kind: 'node'; text: string; node: TreeNode }
  | { kind: 'end'; text: string; value: Q | null; point: Q[] | null };

export interface Run {
  events: Event[];
  facets: Facet[]; // given facets and cuts, in order
  tree: TreeNode[];
  value: Q | null;
  point: Q[] | null;
  status: LpStatus;
}

export type Method = 'simplex' | 'cuts' | 'branch';

function show(p: readonly Q[]): string {
  return `(${p.map((v) => v.toString()).join(',\u00a0')})`;
}

export function showFacet(f: { a: Q[]; b: Q }): string {
  const names = ['x', 'y', 'z'];
  const parts: string[] = [];
  f.a.forEach((v, j) => {
    if (v.sign() === 0) return;
    const m = v.sign() < 0 ? v.neg() : v;
    parts.push(`${v.sign() < 0 ? '− ' : parts.length > 0 ? '+ ' : ''}${m.eq(ONE) ? '' : m + ' '}${names[j] ?? 'x' + j}`);
  });
  return `${parts.join(' ') || '0'} ≤ ${f.b}`;
}

// Solves the plan and records every step. cutLimit bounds the rounds of cutting.
export function run(plan: Plan, method: Method, cutLimit = 40, nodeLimit = 200): Run {
  const events: Event[] = [{ kind: 'start', text: 'The rough stone: all facets in place.' }];
  const facets = [...plan.facets];
  const dict = new Dictionary(plan.c);
  for (const f of facets) dict.add(f);
  const pivots = (d: Dictionary, from: Q[]): Q[] => {
    let at = from;
    for (const p of d.path) {
      const still = p.every((v, j) => v.eq(at[j]!));
      events.push({ kind: 'pivot', text: still ? `Degenerate pivot at ${show(p)}.` : `Pivot to ${show(p)}.`, from: at, to: p });
      at = p;
    }
    d.path.length = 0;
    return at;
  };
  let at: Q[] = plan.c.map(() => ZERO);
  let status = dict.solve();
  at = pivots(dict, at);
  const result = (value: Q | null, point: Q[] | null, text: string, tree: TreeNode[]): Run => {
    events.push({ kind: 'end', text, value, point });
    return { events, facets, tree, value, point, status };
  };
  if (status !== 'optimal') return result(null, null, status === 'infeasible' ? 'The stone is empty: the facets exclude every point.' : 'The stone has no end in this direction.', []);
  if (method === 'simplex') return result(dict.value(), dict.point(), `Optimum ${dict.value()} at ${show(dict.point())}.`, []);

  if (method === 'cuts') {
    for (let k = 0; k < cutLimit; ++k) {
      const cut = dict.roundedCut(facets);
      if (!cut) return result(dict.value(), dict.point(), `Integer optimum ${dict.value()} at ${show(dict.point())} after ${k} ${k === 1 ? 'cut' : 'cuts'}.`, []);
      events.push({ kind: 'cut', text: `Grind ${showFacet(cut)}, which removes ${show(dict.point())}.`, facet: cut, point: dict.point() });
      facets.push(cut);
      dict.add(cut);
      status = dict.dual();
      at = pivots(dict, at);
      if (status !== 'optimal') return result(null, null, 'Nothing is left: no integer point.', []);
    }
    return result(dict.value(), null, `Stopped after ${cutLimit} cuts at ${dict.value()}.`, []);
  }

  const tree: TreeNode[] = [];
  const open: { node: TreeNode; dict: Dictionary }[] = [];
  let best: Q | null = null;
  let bestPoint: Q[] | null = null;
  const push = (parent: number, label: string, fs: Facet[], d: Dictionary, st: LpStatus): void => {
    const node: TreeNode = { id: tree.length, parent, label, facets: fs, status: st === 'optimal' ? 'open' : 'infeasible', value: st === 'optimal' ? d.value() : null, point: st === 'optimal' ? d.point() : null };
    tree.push(node);
    if (st === 'optimal') open.push({ node, dict: d });
    else events.push({ kind: 'node', text: `${label}: no point left.`, node: { ...node } });
  };
  push(-1, 'whole stone', facets, dict, 'optimal');
  while (open.length > 0 && tree.length < nodeLimit) {
    let k = 0;
    open.forEach((o, i) => {
      if (o.node.value!.cmp(open[k]!.node.value!) > 0) k = i;
    });
    const { node, dict: d } = open.splice(k, 1)[0]!;
    const p = node.point!;
    if (best && node.value!.cmp(best) <= 0) {
      node.status = 'bounded';
      events.push({ kind: 'node', text: `${node.label}: ${node.value} cannot beat ${best}.`, node: { ...node } });
      continue;
    }
    const j = p.findIndex((v) => !v.isInt());
    if (j < 0) {
      node.status = 'integral';
      best = node.value!;
      bestPoint = p;
      events.push({ kind: 'node', text: `${node.label}: integer point ${show(p)}, value ${best}.`, node: { ...node } });
      continue;
    }
    node.status = 'split';
    const name = ['x', 'y', 'z'][j] ?? `x${j}`;
    const fl = p[j]!.floor();
    events.push({ kind: 'node', text: `${node.label}: ${node.value} at ${show(p)}. Cleave on ${name} = ${p[j]}.`, node: { ...node } });
    for (const up of [false, true]) {
      const a = plan.c.map((_, t) => (t === j ? (up ? ONE.neg() : ONE) : ZERO));
      const f: Facet = { a, b: up ? fl.add(ONE).neg() : fl, kind: 'branch' };
      const child = d.clone();
      child.add(f);
      const st = child.dual();
      push(node.id, up ? `${name} ≥ ${fl.add(ONE)}` : `${name} ≤ ${fl}`, [...node.facets, f], child, st);
    }
  }
  if (open.length > 0) return result(best, bestPoint, `Stopped after ${tree.length} pieces.`, tree);
  return result(best, bestPoint, best ? `Integer optimum ${best} at ${show(bestPoint!)}.` : 'No integer point in the stone.', tree);
}

// Vertices of the feasible region in order, by clipping a large box. Plane only.
export function polygon(facets: readonly { a: Q[]; b: Q }[], size = 12): [number, number][] {
  let pts: [number, number][] = [[0, 0], [size, 0], [size, size], [0, size]];
  for (const f of facets) {
    const [a, b, c] = [f.a[0]!.num(), f.a[1]!.num(), f.b.num()];
    const out: [number, number][] = [];
    pts.forEach((p, i) => {
      const q = pts[(i + 1) % pts.length]!;
      const u = a * p[0] + b * p[1] - c;
      const v = a * q[0] + b * q[1] - c;
      if (u <= 1e-9) out.push(p);
      if ((u < -1e-9 && v > 1e-9) || (u > 1e-9 && v < -1e-9)) {
        const t = u / (u - v);
        out.push([p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])]);
      }
    });
    pts = out;
    if (pts.length === 0) break;
  }
  return pts;
}
