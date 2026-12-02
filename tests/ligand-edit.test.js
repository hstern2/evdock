import { test } from 'node:test';
import assert from 'node:assert/strict';
import { addAtomPosition, canCloseRing, canGrow, canSetBondOrder, closeRingGeometry, ligandSdf, removeAtomComponents } from '../src/ligand-edit.js';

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

test('a drawn molecule can grow from its first atom', () => {
  const point = addAtomPosition([atom(0, 0, 0)], [], 0, 'N');
  assert.ok(point.every(Number.isFinite));
  assert.ok(Math.abs(Math.hypot(...point) - 1.48) < 0.03);
  const guided = addAtomPosition([atom(0, 0, 0)], [], 0, 'N', [], 1, [0, 1, 0]);
  assert.ok(guided[1] > 1.4);
  assert.ok(Math.abs(Math.hypot(...guided) - 1.48) < 0.03);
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

test('bond order controls added atom geometry and valence', () => {
  const atoms = [atom(0, 0, 0), atom(1.54, 0, 0)];
  const double = addAtomPosition(atoms, [[0, 1, 1]], 1, 'O', [], 2);
  const triple = addAtomPosition(atoms, [[0, 1, 1]], 1, 'N', [], 3);
  assert.ok(Math.abs(Math.hypot(double[0] - 1.54, double[1], double[2]) - 1.31) < 0.03);
  assert.ok(Math.abs(Math.hypot(triple[0] - 1.54, triple[1], triple[2]) - 1.25) < 0.03);
  assert.ok(Math.abs(triple[1]) < 0.03 && Math.abs(triple[2]) < 0.03);
  assert.equal(canGrow(atoms, [[0, 1, 1]], 1, 2, 'F'), false);
  assert.equal(canGrow(atoms, [[0, 1, 1]], 1, 3, 'N'), true);
  assert.equal(canGrow(atoms, [[0, 1, 2]], 1, 3, 'N'), false);
});

test('bond click can increase order while keeping valid valence and geometry', () => {
  const atoms = [atom(0, 0, 0), atom(1.54, 0, 0)];
  const bonds = [[0, 1, 1]];
  assert.equal(canSetBondOrder(atoms, bonds, 0, 1, 2), true);
  const positions = closeRingGeometry(atoms, bonds, 0, 1, 2, [], true);
  assert.ok(positions);
  assert.ok(Math.abs(Math.hypot(...positions[0].map((v, i) => v - positions[1][i])) - 1.42) < 0.15);
  assert.equal(canSetBondOrder([atom(0, 0, 0, 'O'), atoms[1]], bonds, 0, 1, 3), false);
});

test('erasing an atom keeps connected pieces and remaps their bonds', () => {
  const graph = { atoms: [atom(0, 0, 0), atom(1.54, 0, 0), atom(2.9, 0, 0)],
    lines: ['a', 'b', 'c'], bonds: [[0, 1, 1], [1, 2, 2]] };
  const pieces = removeAtomComponents(graph, 1);
  assert.deepEqual(pieces.map(piece => piece.lines), [['a'], ['c']]);
  const [trimmed] = removeAtomComponents(graph, 0);
  assert.deepEqual(trimmed.atoms, [graph.atoms[1], graph.atoms[2]]);
  assert.deepEqual(trimmed.lines, ['b', 'c']);
  assert.deepEqual(trimmed.bonds, [[0, 1, 2]]);
  assert.deepEqual(removeAtomComponents({ atoms: [graph.atoms[0]], lines: ['a'], bonds: [] }, 0), []);
  assert.equal(removeAtomComponents(graph, 3), null);
  assert.equal(graph.atoms.length, 3);
});

test('ring closure joins two nonbonded atoms with a local geometry relaxation', () => {
  const radius = 1.54 / (2 * Math.sin(Math.PI / 5));
  const atoms = Array.from({ length: 5 }, (_, i) => atom(radius * Math.cos(i * 2 * Math.PI / 5),
    radius * Math.sin(i * 2 * Math.PI / 5), i % 2 ? 0.1 : -0.1));
  const bonds = [[0, 1, 1], [1, 2, 1], [2, 3, 1], [3, 4, 1]];
  assert.equal(canCloseRing(atoms, bonds, 0, 4), true);
  assert.equal(canCloseRing(atoms, bonds, 0, 1), false);
  const positions = closeRingGeometry(atoms, bonds, 0, 4);
  assert.equal(positions.length, 5);
  assert.ok(Math.abs(Math.hypot(...positions[0].map((v, i) => v - positions[4][i])) - 1.54) < 0.15);
  assert.deepEqual(atoms[0], atom(radius, 0, -0.1));
});
