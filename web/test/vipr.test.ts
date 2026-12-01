import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { test } from 'node:test';
import { Checker, Rejected } from '../src/vipr.ts';

const dir = new URL('../public/proofs/', import.meta.url);
const list = JSON.parse(readFileSync(new URL('index.json', dir), 'utf8')) as { file: string; answer: string }[];
const load = (f: string): string => readFileSync(new URL(f, dir), 'utf8');

function check(text: string): string {
  const c = new Checker(text);
  while (!c.finished) c.step();
  return c.conclude();
}

test('every recorded certificate is accepted with the recorded answer', () => {
  assert.ok(list.length >= 5);
  for (const { file, answer } of list) {
    const want = answer === 'infeasible' ? 'No integer point exists.' : `The optimum is exactly ${answer}.`;
    assert.equal(check(load(file)), want, file);
  }
});

const TINY = `VER 1.0
VAR 2
x
y
INT 2
0
1
OBJ min
2 0 1 1 1
CON 3 3
c G 3 2 0 2 1 2
lx G 0 1 0 1
ly G 0 1 1 1
RTP range 2 2
SOL 1
s 1 0 2
DER 1
d G 2 2 0 1 1 1 { rnd 1 0 1/2 } -1
`;

test('a rounding proof by hand', () => {
  assert.equal(check(TINY), 'The optimum is exactly 2.');
});

test('each rule rejects what it must', () => {
  const reject = (from: string | RegExp, to: string, why: RegExp): void => {
    const text = TINY.replace(from, to);
    assert.notEqual(text, TINY);
    assert.throws(() => check(text), (e: unknown) => e instanceof Rejected && why.test(e.message));
  };
  reject('rnd 1 0 1/2', 'lin 1 0 1/2', /does not imply/);
  reject('rnd 1 0 1/2', 'rnd 1 0 -1/2', /wrong sign/);
  reject('rnd 1 0 1/2', 'rnd 1 0 1/3', /integral coefficients/);
  reject('INT 2\n0\n1', 'INT 1\n0', /integral coefficients/);
  reject('d G 2 2', 'd G 3 2', /does not imply/);
  reject('RTP range 2 2', 'RTP range 3 3', /was not derived/);
  reject('RTP range 2 2', 'RTP range 2 1', /do not reach/);
  reject('s 1 0 2', 's 1 0 1', /violates c/);
  reject('s 1 0 2', 's 1 0 3/2', /not integral/);
  reject('SOL 1\ns 1 0 2', 'SOL 0', /no solution/);
  reject('RTP range 2 2', 'RTP infeas', /lists a solution/);
  reject('-1\n', '-1 extra\n', /after the last/);
  reject('{ rnd 1 0 1/2 } -1', '{ rnd 1 7 1/2 } -1', /out of range/);
  reject('{ rnd 1 0 1/2 } -1', '{ asm } -1', /was not derived/);
  reject('DER 1', 'DER 2', /unexpected end/);
});

const SPLIT = `VER 1.0
VAR 1
x
INT 1
0
OBJ min
0
CON 2 2
a G 1/3 1 0 1
b L 2/3 1 0 1
RTP infeas
SOL 0
DER 5
l L 0 1 0 1 { asm } -1
g G 1 1 0 1 { asm } -1
e1 G 1/3 0 { lin 2 0 1 2 -1 } -1
e2 G 1/3 0 { lin 2 3 1 1 -1 } -1
end G 1 0 { uns 4 2 5 3 } -1
`;

test('splits must cover all integers and discharge only their own assumptions', () => {
  assert.equal(check(SPLIT), 'No integer point exists.');
  const bad = (from: string, to: string, why: RegExp): void => {
    const text = SPLIT.replace(from, to);
    assert.notEqual(text, SPLIT);
    assert.throws(() => check(text), (e: unknown) => e instanceof Rejected && why.test(e.message));
  };
  bad('g G 1 1 0 1', 'g G 2 1 0 1', /gap/);
  bad('uns 4 2 5 3', 'uns 4 2 4 3', /unconditional|does not imply/);
  bad('uns 4 2 5 3', 'uns 4 0 5 1', /assumptions/);
  bad('INT 1\n0', 'INT 0', /integral form/);
});

test('changing any single number of a proof never produces a wrong answer', () => {
  // A changed certificate may still be valid, but then for the same claim about the same problem.
  for (const { file } of list.filter((l) => ['covering.vipr', 'parity.vipr', 'timetable.vipr'].includes(l.file))) {
    const text = load(file);
    const truth = check(text);
    const der = text.indexOf('DER ');
    const sites = [...text.slice(der).matchAll(/-?\d+(\/\d+)?/g)].map((m) => [der + m.index, m[0]] as const);
    let rejected = 0;
    let tried = 0;
    for (let k = 1; k < sites.length; k += Math.max(1, Math.floor(sites.length / 150))) {
      const [at, w] = sites[k]!;
      const changed = text.slice(0, at) + (w.includes('/') ? '1/' + w.split('/')[1] + '7' : String(Number(w) + 1)) + text.slice(at + w.length);
      ++tried;
      try {
        assert.equal(check(changed), truth);
      } catch (e) {
        assert.ok(e instanceof Rejected);
        ++rejected;
      }
    }
    assert.ok(rejected > tried * 0.4, `${file}: ${rejected} of ${tried} rejected`);
  }
});
