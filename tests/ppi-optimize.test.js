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
