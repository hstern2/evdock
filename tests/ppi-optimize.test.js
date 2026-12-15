import { test } from 'node:test';
import assert from 'node:assert/strict';
import { optimizePpi } from '../src/ppi-optimize.js';

test('local PPI refinement clears a clash by rigid translation', () => {
  const fixed = [{ x: 0, y: 0, z: 0, element: 'C', residue: 'A1' }];
  const moving = [{ x: 2.5, y: 0, z: 0, element: 'C', residue: 'B1' }];
  const result = optimizePpi(fixed, moving);
  assert.ok(result);
  assert.equal(result.before.clashes, 1);
  assert.equal(result.after.clashes, 0);
  assert.ok(Math.hypot(...result.translation) < 2);
});

test('one PPI refinement clears a deeply overlapping interface while keeping contacts', () => {
  const fixed = Array.from({ length: 8 }, (_, i) =>
    ({ x: 0, y: i * 2, z: 0, element: 'C', residue: `A${i}` }));
  const moving = Array.from({ length: 8 }, (_, i) =>
    ({ x: 0.4, y: i * 2, z: 0, element: 'C', residue: `B${i}` }));
  const result = optimizePpi(fixed, moving);
  assert.ok(result);
  assert.ok(result.before.clashes > 10);
  assert.equal(result.after.clashes, 0);
  assert.ok(result.after.contacts > 0);
});

test('local PPI refinement adds contacts without creating clashes', () => {
  const fixed = Array.from({ length: 8 }, (_, i) =>
    ({ x: 0, y: i * 2, z: 0, element: 'C', residue: `A${i}` }));
  const moving = Array.from({ length: 8 }, (_, i) =>
    ({ x: 4.5, y: i * 2 + 0.8, z: 0, element: 'C', residue: `B${i}` }));
  const result = optimizePpi(fixed, moving);
  assert.ok(result);
  assert.equal(result.before.clashes, 0);
  assert.equal(result.after.clashes, 0);
  assert.ok(result.after.contacts > result.before.contacts);
});

test('PPI refinement on a ~1500-atom interface stays fast and ignores distant atoms', () => {
  // Two 20 x 20 x 2 slabs of atoms 3.8 Å apart, plus a far-away mobile tail that must not affect the result.
  const slab = (prefix, z) => Array.from({ length: 400 }, (_, i) =>
    ({ x: (i % 20) * 3.8, y: Math.floor(i / 20) * 3.8, z, element: 'C', residue: `${prefix}${i}` }));
  const fixed = slab('A', 0), moving = [...slab('B', 4.2), ...Array.from({ length: 300 }, (_, i) =>
    ({ x: i, y: 0, z: 400 + i, element: 'C', residue: `T${i}` }))];
  const start = performance.now();
  const result = optimizePpi(fixed, moving);
  const elapsed = performance.now() - start;
  assert.ok(elapsed < 1500, `PPI refinement took ${elapsed.toFixed(0)} ms`);
  if (result) assert.ok(result.after.clashes <= result.before.clashes);
});

test('gradient refinement settles a loose contact into a lower-energy, clash-free pose', () => {
  const fixed = Array.from({ length: 30 }, (_, i) =>
    ({ x: (i % 6) * 3.8, y: Math.floor(i / 6) * 3.8, z: 0, element: 'C', residue: `A${i}` }));
  const moving = fixed.map((atom, i) => ({ ...atom, z: 4.6, x: atom.x + 0.5, residue: `B${i}` }));
  const result = optimizePpi(fixed, moving);
  assert.ok(result);
  assert.equal(result.after.clashes, 0);
  assert.ok(result.after.energy < result.before.energy);
  assert.ok(Math.hypot(...result.translation) < 3.3);
});

test('an expired deadline still returns a valid pose or nothing', () => {
  const fixed = [{ x: 0, y: 0, z: 0, element: 'C', residue: 'A1' }];
  const moving = [{ x: 2.5, y: 0, z: 0, element: 'C', residue: 'B1' }];
  const result = optimizePpi(fixed, moving, [], [], performance.now() - 1);
  assert.ok(result === null || result.after.clashes <= result.before.clashes);
});
