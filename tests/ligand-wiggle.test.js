import { test } from 'node:test';
import assert from 'node:assert/strict';
import { wiggleLigand } from '../src/ligand-wiggle.js';

const distance = (a, b) => Math.hypot(...a.map((value, i) => value - b[i]));
const random = () => {
  let seed = 8;
  return () => (seed = Math.imul(seed, 1664525) + 1013904223 >>> 0) / 2 ** 32;
};

test('wiggle samples a nearby conformation while preserving bonds and angles', () => {
  const points = [[0, 0, 0], [1.5, 0, 0], [2, 1.4, 0], [3.4, 1.8, 1]];
  const atoms = points.map(([x, y, z]) => ({ x, y, z, element: 'C' }));
  const result = wiggleLigand(atoms, [[0, 1, 1], [1, 2, 1], [2, 3, 1]],
    [{ x: 0, y: 0, z: 3, element: 'C' }], random());
  assert.ok(result);
  assert.ok(result.accepted > 0);
  assert.equal(result.clashes, 0);
  assert.ok(Math.max(...result.positions.map((point, i) => distance(point, points[i]))) > 0.1);
  for (const [i, j] of [[0, 1], [1, 2], [2, 3], [0, 2], [1, 3]])
    assert.ok(Math.abs(distance(result.positions[i], result.positions[j]) - distance(points[i], points[j])) < 1e-6);
});

test('wiggle keeps a ring rigid', () => {
  const points = Array.from({ length: 6 }, (_, i) => [Math.cos(i * Math.PI / 3) * 1.4, Math.sin(i * Math.PI / 3) * 1.4, 0]);
  const atoms = points.map(([x, y, z]) => ({ x, y, z, element: 'C' }));
  const bonds = points.map((_, i) => [i, (i + 1) % points.length, 1]);
  const result = wiggleLigand(atoms, bonds, [], random());
  assert.ok(result);
  for (let i = 0; i < points.length; i++) for (let j = i + 1; j < points.length; j++)
    assert.ok(Math.abs(distance(result.positions[i], result.positions[j]) - distance(points[i], points[j])) < 1e-6);
});
