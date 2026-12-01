import assert from 'node:assert/strict';
import { test } from 'node:test';
import { Q } from '../src/rational.ts';

test('arithmetic keeps lowest terms', () => {
  assert.equal(Q.of(6, -4).toString(), '-3/2');
  assert.equal(Q.of(1, 3).add(Q.of(1, 6)).toString(), '1/2');
  assert.equal(Q.of(2, 3).div(Q.of(-4, 9)).toString(), '-3/2');
  let h = Q.of(0);
  for (let i = 1; i <= 60; ++i) h = h.add(Q.of(1, i));
  assert.equal(h.toString(), '15117092380124150817026911/3230237388259077233637600');
});

test('floor and ceil on both sides of zero', () => {
  for (const [n, f, c] of [[7, 3, 4], [-7, -4, -3], [8, 4, 4], [-8, -4, -4]] as const) {
    assert.equal(Q.of(n, 2).floor().toString(), String(f));
    assert.equal(Q.of(n, 2).ceil().toString(), String(c));
  }
});

test('parsing', () => {
  assert.equal(Q.parse('-12/8').toString(), '-3/2');
  assert.equal(Q.parse('-0.125').toString(), '-1/8');
  for (const bad of ['', '1/', 'x', '1.2.3', '.', '1e5']) assert.throws(() => Q.parse(bad));
  assert.throws(() => Q.parse('1/0'));
});

test('conversion of very long fractions', () => {
  const big = 10n ** 400n;
  assert.ok(Math.abs(Q.of(big + 1n, 3n * big).num() - 1 / 3) < 1e-12);
});
