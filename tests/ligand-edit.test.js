import { test } from 'node:test';
import assert from 'node:assert/strict';
import { addAtomPosition, canGrow, ligandSdf } from '../src/ligand-edit.js';

const atom = (x, y, z, element = 'C') => ({ x, y, z, element });

test('added atom follows bond and angle terms with existing atoms fixed', () => {
  const atoms = [atom(0, 0, 0), atom(1.54, 0, 0)];
  const point = addAtomPosition(atoms, [[0, 1, 1]], 1, 'C');
  const bond = Math.hypot(point[0] - 1.54, point[1], point[2]);
  const angle = Math.acos((point[0] - 1.54) * -1 / bond) * 180 / Math.PI;
  assert.ok(Math.abs(bond - 1.54) < 0.02);
  assert.ok(Math.abs(angle - 109.5) < 1);
  assert.deepEqual(atoms[1], atom(1.54, 0, 0));
});

test('fixed surroundings steer the new atom away from a crowded direction', () => {
  const atoms = [atom(0, 0, 0), atom(1.54, 0, 0)];
  const point = addAtomPosition(atoms, [[0, 1, 1]], 1, 'C', [atom(2.05, 1.45, 0)]);
  assert.ok(Math.hypot(point[0] - 2.05, point[1] - 1.45, point[2]) > 2.7);
});

test('valence and SDF bond records stay consistent', () => {
  const atoms = [atom(0, 0, 0), atom(1.54, 0, 0)];
  assert.equal(canGrow(atoms, [[0, 1, 1]], 0), true);
  assert.equal(canGrow([atom(0, 0, 0, 'F'), atoms[1]], [[0, 1, 1]], 0), false);
  const sdf = ligandSdf(atoms, [[0, 1, 1]]);
  assert.match(sdf, /  2  1  0  0  0  0            999 V2000/);
  assert.match(sdf, /  1  2  1  0  0  0  0/);
  assert.equal(canGrow([atom(0, 0, 0), atoms[1]], [[0, 1, 4]], 0), true);
  assert.match(ligandSdf([{ ...atoms[0], formalCharge: -1 }, atoms[1]], [[0, 1, 1]]), /M  CHG  1   1  -1/);
});
