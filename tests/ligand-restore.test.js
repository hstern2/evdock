import { test } from 'node:test';
import assert from 'node:assert/strict';
import { Quaternion, Vector3 } from 'three';
import { restoreLigandPose } from '../src/ligand-restore.js';

const distance = (a, b) => Math.hypot(...a.map((value, i) => value - b[i]));

test('PDB ligand geometry is restored at its current rigid pose', () => {
  const original = [[0, 0, 0], [1.5, 0, 0], [0, 2, 0], [0, 0, 2.5]];
  const turn = new Quaternion().setFromAxisAngle(new Vector3(1, 2, 3).normalize(), 0.8);
  const placed = original.map(point => new Vector3(...point).applyQuaternion(turn)
    .add(new Vector3(8, -3, 5)).toArray());
  const deformed = placed.map(point => [...point]);
  deformed[3][0] += 0.4;
  const restored = restoreLigandPose(original, deformed);
  assert.ok(restored);
  for (let i = 0; i < original.length; i++) for (let j = i + 1; j < original.length; j++)
    assert.ok(Math.abs(distance(restored[i], restored[j]) - distance(original[i], original[j])) < 1e-6);
  const center = points => points[0].map((_, axis) => points.reduce((sum, point) => sum + point[axis], 0) / points.length);
  assert.ok(distance(center(restored), center(deformed)) < 1e-6);
  assert.ok(restored.every((point, i) => distance(point, placed[i]) < 0.3));
});
