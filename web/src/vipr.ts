// Checker for VIPR-style certificates, independent of the C++ one. Every number is a rational.

import { ONE, Q, ZERO } from './rational.ts';

export type Sense = 'G' | 'L' | 'E';
type Terms = Map<number, Q>;

export interface Line {
  name: string;
  sense: Sense;
  rhs: Q;
  terms: Terms;
  assumptions: ReadonlySet<number>;
  isAssumption: boolean;
}

export interface Header {
  names: string[];
  integer: boolean[];
  minimise: boolean;
  objective: Terms;
  givens: number;
  claim: { kind: 'infeasible' } | { kind: 'range'; lower: Q | null; upper: Q | null };
  solutions: Terms[];
  derivations: number;
}

export interface Progress {
  index: number; // number of the line, counted from the first constraint
  reason: string;
  line: Line;
}

export class Rejected extends Error {
  readonly at: number;
  constructor(message: string, at: number) {
    super(message);
    this.at = at;
  }
}

const NONE: ReadonlySet<number> = new Set();

export function absurd(l: { terms: Terms; rhs: Q; sense: Sense }): boolean {
  if (l.terms.size > 0) return false;
  const s = l.rhs.sign();
  return l.sense === 'G' ? s > 0 : l.sense === 'L' ? s < 0 : s !== 0;
}

function sameTerms(a: Terms, b: Terms): boolean {
  if (a.size !== b.size) return false;
  for (const [j, v] of a) {
    const w = b.get(j);
    if (!w || !w.eq(v)) return false;
  }
  return true;
}

// Does a imply b, comparing them coefficient by coefficient?
export function dominates(a: { terms: Terms; rhs: Q; sense: Sense }, b: { terms: Terms; rhs: Q; sense: Sense }): boolean {
  if (absurd(a)) return true;
  if (!sameTerms(a.terms, b.terms)) return false;
  if (b.sense === 'E') return a.sense === 'E' && a.rhs.eq(b.rhs);
  if (a.sense !== 'E' && a.sense !== b.sense) return false;
  const c = a.rhs.cmp(b.rhs);
  return b.sense === 'G' ? c >= 0 : c <= 0;
}

export class Checker {
  readonly header: Header;
  readonly lines: Line[] = [];
  private readonly words: string[];
  private at = 0;
  private done = 0;

  constructor(text: string) {
    this.words = text.replace(/%[^\n]*/g, ' ').split(/\s+/).filter((w) => w !== '');
    this.header = this.readHeader();
  }

  private fail(message: string): never {
    throw new Rejected(message, this.lines.length);
  }
  private word(): string {
    const w = this.words[this.at++];
    if (w === undefined) this.fail('unexpected end of the certificate');
    return w;
  }
  private expect(w: string): void {
    const got = this.word();
    if (got !== w) this.fail(`expected ${w}, found ${got}`);
  }
  private number(w = this.word()): Q {
    try {
      return Q.parse(w);
    } catch {
      this.fail(`'${w}' is not a number`);
    }
  }
  private count(w = this.word()): number {
    if (!/^\d{1,8}$/.test(w)) this.fail(`'${w}' is not a count`);
    return Number(w);
  }
  private index(limit: number): number {
    const k = this.count();
    if (k >= limit) this.fail('index out of range');
    return k;
  }
  private terms(n: number, first = this.word()): Terms {
    const t: Terms = new Map();
    for (let k = this.count(first); k > 0; --k) {
      const j = this.index(n);
      const v = this.number();
      if (t.has(j)) this.fail('repeated variable in a constraint');
      if (v.sign() !== 0) t.set(j, v);
    }
    return t;
  }
  private constraint(n: number, objective: Terms): { name: string; sense: Sense; rhs: Q; terms: Terms } {
    const name = this.word();
    const sense = this.word();
    if (sense !== 'G' && sense !== 'L' && sense !== 'E') this.fail('sense must be G, L or E');
    const rhs = this.number();
    const first = this.word();
    return { name, sense, rhs, terms: first === 'OBJ' ? objective : this.terms(n, first) };
  }

  private readHeader(): Header {
    this.expect('VER');
    this.word();
    this.expect('VAR');
    const n = this.count();
    const names: string[] = [];
    for (let i = 0; i < n; ++i) names.push(this.word());
    const integer = new Array<boolean>(n).fill(false);
    this.expect('INT');
    for (let k = this.count(); k > 0; --k) integer[this.index(n)] = true;
    this.expect('OBJ');
    const sense = this.word();
    if (sense !== 'min' && sense !== 'max') this.fail('objective must be min or max');
    const objective = this.terms(n);
    this.expect('CON');
    const givens = this.count();
    this.count();
    for (let i = 0; i < givens; ++i) this.lines.push({ ...this.constraint(n, objective), assumptions: NONE, isAssumption: false });
    this.expect('RTP');
    const what = this.word();
    let claim: Header['claim'];
    if (what === 'infeas') {
      claim = { kind: 'infeasible' };
    } else if (what === 'range') {
      const a = this.word();
      const b = this.word();
      claim = { kind: 'range', lower: a === '-inf' ? null : this.number(a), upper: b === 'inf' ? null : this.number(b) };
    } else {
      this.fail(`unknown relation to prove '${what}'`);
    }
    this.expect('SOL');
    const solutions: Terms[] = [];
    for (let k = this.count(); k > 0; --k) {
      this.word();
      solutions.push(this.terms(n));
    }
    this.expect('DER');
    return { names, integer, minimise: sense === 'min', objective, givens, claim, solutions, derivations: this.count() };
  }

  get finished(): boolean {
    return this.done === this.header.derivations;
  }

  private combine(sense: Sense, assumptions: Set<number>): { terms: Terms; rhs: Q; sense: Sense } {
    const terms: Terms = new Map();
    let rhs = ZERO;
    for (let k = this.count(); k > 0; --k) {
      const p = this.lines[this.index(this.lines.length)]!;
      const m = this.number();
      if (m.sign() === 0) continue;
      if (p.sense !== 'E') {
        if (sense === 'E') this.fail('an equation needs equations as parents');
        if ((p.sense === sense) !== m.sign() > 0) this.fail('multiplier with the wrong sign');
      }
      for (const [j, v] of p.terms) {
        const t = (terms.get(j) ?? ZERO).add(m.mul(v));
        if (t.sign() === 0) terms.delete(j);
        else terms.set(j, t);
      }
      rhs = rhs.add(m.mul(p.rhs));
      for (const a of p.assumptions) assumptions.add(a);
    }
    return { terms, rhs, sense };
  }

  // Checks the next derivation.
  step(): Progress {
    const h = this.header;
    const c = this.constraint(h.names.length, h.objective);
    const assumptions = new Set<number>();
    let isAssumption = false;
    const integral = (t: Terms): boolean => [...t].every(([j, v]) => h.integer[j] === true && v.isInt());
    this.expect('{');
    const reason = this.word();
    if (reason === 'asm') {
      isAssumption = true;
      assumptions.add(this.lines.length);
    } else if (reason === 'lin') {
      if (!dominates(this.combine(c.sense, assumptions), c)) this.fail(`${c.name}: the combination does not imply the constraint`);
    } else if (reason === 'rnd') {
      if (c.sense === 'E') this.fail(`${c.name}: an equation cannot be rounded`);
      const r = this.combine(c.sense, assumptions);
      if (!integral(r.terms)) this.fail(`${c.name}: rounding needs integral coefficients`);
      if (!dominates({ ...r, rhs: c.sense === 'G' ? r.rhs.ceil() : r.rhs.floor() }, c)) this.fail(`${c.name}: the rounded combination does not imply the constraint`);
    } else if (reason === 'uns') {
      const n = this.lines.length;
      const [i1, l1, i2, l2] = [this.index(n), this.index(n), this.index(n), this.index(n)];
      const a = this.lines[l1]!;
      const b = this.lines[l2]!;
      if (!a.isAssumption || !b.isAssumption) this.fail(`${c.name}: unsplitting needs two assumptions`);
      if (!sameTerms(a.terms, b.terms) || !integral(a.terms)) this.fail(`${c.name}: the split is not on one integral form`);
      const [le, ge] = a.sense === 'L' ? [a, b] : [b, a];
      if (le.sense !== 'L' || ge.sense !== 'G' || !le.rhs.isInt() || !ge.rhs.eq(le.rhs.add(ONE))) this.fail(`${c.name}: the assumptions leave a gap`);
      const p = this.lines[i1]!;
      const q = this.lines[i2]!;
      if (!dominates(p, c) || !dominates(q, c)) this.fail(`${c.name}: a branch does not imply the constraint`);
      for (const t of p.assumptions) if (t !== l1) assumptions.add(t);
      for (const t of q.assumptions) if (t !== l2) assumptions.add(t);
    } else {
      this.fail(`unknown reason '${reason}'`);
    }
    this.expect('}');
    this.word();
    const line: Line = { ...c, assumptions, isAssumption };
    this.lines.push(line);
    ++this.done;
    return { index: this.lines.length - 1, reason, line };
  }

  // After the last step: is the claim proved? Returns a sentence.
  conclude(): string {
    const h = this.header;
    if (!this.finished) this.fail('derivations are missing');
    if (this.at !== this.words.length) this.fail('text after the last derivation');
    let best: Q | null = null;
    for (const s of h.solutions) {
      for (const [j, v] of s) if (h.integer[j] && !v.isInt()) this.fail('a solution is not integral');
      for (let i = 0; i < h.givens; ++i) {
        const l = this.lines[i]!;
        let a = ZERO;
        for (const [j, v] of l.terms) {
          const x = s.get(j);
          if (x) a = a.add(v.mul(x));
        }
        const c = a.cmp(l.rhs);
        if (l.sense === 'G' ? c < 0 : l.sense === 'L' ? c > 0 : c !== 0) this.fail(`a solution violates ${l.name}`);
      }
      let o = ZERO;
      for (const [j, v] of h.objective) o = o.add(v.mul(s.get(j) ?? ZERO));
      if (best === null || (h.minimise ? o.cmp(best) < 0 : o.cmp(best) > 0)) best = o;
    }
    const proved = (goal: { terms: Terms; rhs: Q; sense: Sense }): boolean => this.lines.some((l) => l.assumptions.size === 0 && dominates(l, goal));
    if (h.claim.kind === 'infeasible') {
      if (best !== null) this.fail('claims infeasibility but lists a solution');
      if (!proved({ terms: new Map(), rhs: ONE, sense: 'G' })) this.fail('no unconditional contradiction was derived');
      return 'No integer point exists.';
    }
    const { lower, upper } = h.claim;
    const bound = h.minimise ? lower : upper;
    const reached = h.minimise ? upper : lower;
    if (bound && !proved({ terms: h.objective, rhs: bound, sense: h.minimise ? 'G' : 'L' })) this.fail('the bound on the objective was not derived');
    if (reached) {
      if (best === null) this.fail('no solution reaches the claimed value');
      if (h.minimise ? best.cmp(reached) > 0 : best.cmp(reached) < 0) this.fail('the solutions do not reach the claimed value');
    }
    if (lower && upper && lower.eq(upper)) return `The optimum is exactly ${lower}.`;
    return `The optimum lies between ${lower ?? 'minus infinity'} and ${upper ?? 'infinity'}.`;
  }
}

// Writes a constraint the way a person would.
export function showLine(l: { terms: Terms; rhs: Q; sense: Sense }, names: string[], limit = 4): string {
  const parts: string[] = [];
  for (const [j, v] of l.terms) {
    if (parts.length === limit) {
      parts.push(`and ${l.terms.size - limit} more`);
      break;
    }
    const a = v.sign() < 0 ? v.neg() : v;
    const sign = v.sign() < 0 ? '− ' : parts.length > 0 ? '+ ' : '';
    parts.push(`${sign}${a.eq(ONE) ? '' : short(a) + ' '}${names[j] ?? '?'}`);
  }
  return `${parts.length > 0 ? parts.join(' ') : '0'} ${l.sense === 'G' ? '≥' : l.sense === 'L' ? '≤' : '='} ${short(l.rhs)}`;
}

function short(q: Q): string {
  const s = q.toString();
  return s.length <= 12 ? s : `≈${Number(q.num().toPrecision(6))}`;
}
