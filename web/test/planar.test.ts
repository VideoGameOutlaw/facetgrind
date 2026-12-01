import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { test } from 'node:test';
import { polygon, run, type Facet, type Plan } from '../src/planar.ts';
import { Q } from '../src/rational.ts';

interface Case {
  c: number[];
  rows: [number[], number][];
  lp: string;
  ip: string;
}
const cases = JSON.parse(readFileSync(new URL('fixtures.json', import.meta.url), 'utf8')) as Case[];

function plan(k: Case): Plan {
  return { c: k.c.map((v) => Q.of(v)), facets: k.rows.map(([a, b]): Facet => ({ a: a.map((v) => Q.of(v)), b: Q.of(b), kind: 'given' })) };
}

test('the linear optimum agrees with the C++ solver', () => {
  let solved = 0;
  for (const k of cases) {
    const r = run(plan(k), 'simplex');
    assert.equal(r.value ? r.value.toString() : r.status, k.lp, JSON.stringify(k));
    if (r.value) ++solved;
  }
  assert.ok(solved > 200);
});

test('branch and bound agrees with the C++ solver', () => {
  for (const k of cases) {
    const r = run(plan(k), 'branch', 40, 3000);
    assert.equal(r.value ? r.value.toString() : 'infeasible', k.ip, JSON.stringify(k));
    if (r.point) {
      assert.ok(r.point.every((v) => v.isInt()));
      for (const f of plan(k).facets) assert.ok(f.a.reduce((s, v, j) => s.add(v.mul(r.point![j]!)), Q.of(0)).cmp(f.b) <= 0);
    }
  }
});

test('cuts never remove an integer point and always remove the vertex they were made for', () => {
  let cuts = 0;
  let closed = 0;
  for (const k of cases.filter((v) => v.c.length === 2)) {
    const p = plan(k);
    const r = run(p, 'cuts', 60);
    const inside = (x: number, y: number, fs: Facet[]): boolean => fs.every((f) => f.a[0]!.mul(Q.of(x)).add(f.a[1]!.mul(Q.of(y))).cmp(f.b) <= 0);
    for (const e of r.events) {
      if (e.kind !== 'cut') continue;
      ++cuts;
      assert.ok(e.facet.a.every((v) => v.isInt()) && e.facet.b.isInt());
      assert.ok(e.facet.a.reduce((s, v, j) => s.add(v.mul(e.point[j]!)), Q.of(0)).cmp(e.facet.b) > 0);
      for (let x = 0; x <= 9; ++x)
        for (let y = 0; y <= 9; ++y) if (inside(x, y, p.facets)) assert.ok(inside(x, y, [e.facet]));
    }
    if (r.point) {
      ++closed;
      assert.equal(r.value!.toString(), k.ip);
    }
  }
  assert.ok(cuts > 50 && closed > 100, `${cuts} cuts, ${closed} closed`);
});

test('the simplex path walks along feasible points with rising objective once feasible', () => {
  for (const k of cases.filter((v) => v.c.length === 2 && v.rows.every(([, b]) => b >= 0))) {
    const p = plan(k);
    const r = run(p, 'simplex');
    let last: Q | null = null;
    for (const e of r.events) {
      if (e.kind !== 'pivot') continue;
      for (const f of p.facets) assert.ok(f.a[0]!.mul(e.to[0]!).add(f.a[1]!.mul(e.to[1]!)).cmp(f.b) <= 0);
      const v: Q = p.c[0]!.mul(e.to[0]!).add(p.c[1]!.mul(e.to[1]!));
      if (last) assert.ok(v.cmp(last) >= 0);
      last = v;
    }
  }
});

test('clipping', () => {
  const tri = polygon([{ a: [Q.of(1), Q.of(1)], b: Q.of(4) }]);
  assert.deepEqual(new Set(tri.map((p) => p.map((v) => v.toFixed(6)).join())), new Set(['0.000000,0.000000', '4.000000,0.000000', '0.000000,4.000000']));
  assert.equal(polygon([{ a: [Q.of(1), Q.of(0)], b: Q.of(-1) }]).length, 0);
});
