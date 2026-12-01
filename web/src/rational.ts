// Exact rationals on BigInt.

function gcd(a: bigint, b: bigint): bigint {
  if (a < 0n) a = -a;
  if (b < 0n) b = -b;
  while (b) [a, b] = [b, a % b];
  return a;
}

export class Q {
  readonly n: bigint;
  readonly d: bigint;

  private constructor(n: bigint, d: bigint) {
    this.n = n;
    this.d = d;
  }

  static of(n: bigint | number, d: bigint | number = 1n): Q {
    let a = BigInt(n);
    let b = BigInt(d);
    if (b === 0n) throw new RangeError('zero denominator');
    if (b < 0n) {
      a = -a;
      b = -b;
    }
    if (b !== 1n) {
      const g = gcd(a, b);
      if (g > 1n) {
        a /= g;
        b /= g;
      }
    }
    return new Q(a, b);
  }

  static parse(text: string): Q {
    const m = /^([+-]?\d+)(?:\/(\d+))?$/.exec(text);
    if (m) return Q.of(BigInt(m[1]!), m[2] === undefined ? 1n : BigInt(m[2]));
    const dec = /^([+-]?)(\d*)\.(\d*)$/.exec(text);
    if (!dec || dec[2]! + dec[3]! === '') throw new SyntaxError(`'${text}' is not a number`);
    const v = Q.of(BigInt(dec[2]! + dec[3]!), 10n ** BigInt(dec[3]!.length));
    return dec[1] === '-' ? v.neg() : v;
  }

  add(o: Q): Q {
    return this.d === o.d ? Q.of(this.n + o.n, this.d) : Q.of(this.n * o.d + o.n * this.d, this.d * o.d);
  }
  sub(o: Q): Q {
    return this.add(o.neg());
  }
  mul(o: Q): Q {
    return Q.of(this.n * o.n, this.d * o.d);
  }
  div(o: Q): Q {
    return Q.of(this.n * o.d, this.d * o.n);
  }
  neg(): Q {
    return new Q(-this.n, this.d);
  }
  sign(): number {
    return this.n > 0n ? 1 : this.n < 0n ? -1 : 0;
  }
  cmp(o: Q): number {
    const l = this.n * o.d;
    const r = o.n * this.d;
    return l > r ? 1 : l < r ? -1 : 0;
  }
  eq(o: Q): boolean {
    return this.n === o.n && this.d === o.d;
  }
  isInt(): boolean {
    return this.d === 1n;
  }
  floor(): Q {
    let q = this.n / this.d;
    if (this.n < 0n && q * this.d !== this.n) q -= 1n;
    return new Q(q, 1n);
  }
  ceil(): Q {
    return this.neg().floor().neg();
  }
  num(): number {
    const a = Number(this.n);
    const b = Number(this.d);
    if (Number.isFinite(a) && Number.isFinite(b)) return a / b;
    const shift = BigInt(Math.max(0, Math.min(this.n.toString(2).length, this.d.toString(2).length) - 64));
    return Number(this.n >> shift) / Number(this.d >> shift);
  }
  toString(): string {
    return this.d === 1n ? this.n.toString() : `${this.n}/${this.d}`;
  }
}

export const ZERO = Q.of(0);
export const ONE = Q.of(1);
