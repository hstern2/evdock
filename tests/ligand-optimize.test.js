import { test } from 'node:test';
import assert from 'node:assert/strict';
import { optimizeLigand, refineLigand } from '../src/ligand-optimize.js';
import { fuseRing, standaloneRing } from '../src/ligand-fragments.js';

const distance = (a, b) => Math.hypot(...a.map((value, i) => value - b[i]));

test('a bondless oxygen moves clear of another oxygen in one optimization', () => {
  const atoms = [{ x: 0, y: 0, z: 0, element: 'O', residue: 'HOH' }];
  const environment = [{ x: 0, y: 0, z: 0, element: 'O', residue: 'HOH',
    groupId: 2, groupType: 'ligand' }];
  const result = refineLigand(atoms, [], environment, null, 'mixed');
  assert.ok(result);
  assert.equal(result.before, 1);
  assert.equal(result.after, 0);
  assert.ok(distance(result.positions[0], [0, 0, 0]) > 2.44);
});

test('local ligand relaxation clears receptor overlap without stretching bonds', () => {
  const atoms = [0, 1.5, 3].map(x => ({ x, y: 0, z: 0, element: 'C' }));
  const result = optimizeLigand(atoms, [[0, 1], [1, 2]], [{ x: 0, y: 0, z: 1.5, element: 'C' }]);
  assert.ok(result);
  assert.equal(result.before, 2);
  assert.equal(result.after, 0);
  assert.ok(Math.abs(distance(result.positions[0], result.positions[1]) - 1.5) < 0.03);
  assert.ok(Math.abs(distance(result.positions[1], result.positions[2]) - 1.5) < 0.03);
});

test('local ligand relaxation preserves a tetrahedral stereocenter', () => {
  const atoms = [
    { x: 0, y: 0, z: 0, element: 'C' },
    { x: 0.9, y: 0.9, z: 0.9, element: 'N' },
    { x: -0.9, y: -0.9, z: 0.9, element: 'O' },
    { x: -0.9, y: 0.9, z: -0.9, element: 'F' },
    { x: 0.9, y: -0.9, z: -0.9, element: 'C' }
  ];
  const result = optimizeLigand(atoms, [[0, 1], [0, 2], [0, 3], [0, 4]],
    [{ x: 1.5, y: 1.5, z: 1.5, element: 'C' }]);
  assert.ok(result);
  assert.equal(result.after, 0);
  function volume(points) {
    const [center, a, b, c] = points;
    const u = a.map((value, i) => value - center[i]);
    const v = b.map((value, i) => value - center[i]);
    const w = c.map((value, i) => value - center[i]);
    return u[0] * (v[1] * w[2] - v[2] * w[1]) + u[1] * (v[2] * w[0] - v[0] * w[2]) +
      u[2] * (v[0] * w[1] - v[1] * w[0]);
  }
  const before = volume(atoms.slice(0, 4).map(atom => [atom.x, atom.y, atom.z]));
  const after = volume(result.positions.slice(0, 4));
  assert.ok(before * after > 0);
});

test('one ligand optimization clears exact overlaps without deforming the ligand', () => {
  const atoms = [0, 1.5, 3].map(x => ({ x, y: 0, z: 0, element: 'C' }));
  const environment = [0, 1.5, 3, 4.5, 6].map((x, i) =>
    ({ x, y: 0, z: 0, element: 'C', groupId: 1, residue: `R${i}` }));
  const result = optimizeLigand(atoms, [[0, 1], [1, 2]], environment, 1);
  assert.ok(result);
  assert.ok(result.before > 0);
  assert.equal(result.after, 0);
  assert.ok(Math.abs(distance(result.positions[0], result.positions[1]) - 1.5) < 0.15);
  assert.ok(Math.abs(distance(result.positions[1], result.positions[2]) - 1.5) < 0.15);
});

test('ligand refinement settles in one click and preserves bond geometry', () => {
  const atoms = [0, 1.5, 3].map(x => ({ x, y: 0, z: 0, element: 'C', residue: 'L' }));
  const bonds = [[0, 1], [1, 2]];
  const environment = [0, 1.5, 3, 4.5, 6].map((x, i) =>
    ({ x, y: 0, z: 0, element: 'C', groupId: 1, residue: `R${i}` }));
  const first = refineLigand(atoms, bonds, environment, 1);
  assert.ok(first);
  assert.equal(first.before, 8);
  assert.equal(first.after, 0);
  const settled = atoms.map((atom, i) => ({ ...atom, x: first.positions[i][0],
    y: first.positions[i][1], z: first.positions[i][2] }));
  assert.equal(refineLigand(settled, bonds, environment, 1), null);
  assert.ok(Math.abs(distance(first.positions[0], first.positions[1]) - 1.5) < 0.15);
  assert.ok(Math.abs(distance(first.positions[1], first.positions[2]) - 1.5) < 0.15);
});

test('a fused ligand settles after clash removal and contact gain in one click', () => {
  let seed = 123456;
  const random = () => ((seed = (1664525 * seed + 1013904223) >>> 0) / 2 ** 32);
  let environment;
  for (let sample = 0; sample <= 9; sample++)
    environment = Array.from({ length: 35 }, (_, i) => ({
      x: (random() - 0.5) * 13, y: (random() - 0.5) * 13, z: (random() - 0.5) * 7,
      element: i % 4 ? 'C' : 'O', groupId: 1, groupType: 'protein', residue: `R${i}`
    }));
  const ring = standaloneRing('phenyl', [0, 0, 0], [1, 0, 0], [0, 1, 0]);
  const ligand = fuseRing(ring.atoms, ring.bonds, 0, 1, 'cyclopentyl');
  const first = refineLigand(ligand.atoms, ligand.bonds, environment, null, 'mixed', Infinity);
  assert.ok(first);
  assert.equal(first.after, 0);
  const settled = ligand.atoms.map((atom, i) => ({ ...atom,
    x: first.positions[i][0], y: first.positions[i][1], z: first.positions[i][2] }));
  assert.equal(refineLigand(settled, ligand.bonds, environment, null, 'mixed', Infinity), null);
});

test('ligand pair refinement increases atom contacts and then settles', () => {
  const atoms = [0, 1.5].map(x => ({ x, y: 0, z: 0, element: 'C', residue: 'A' }));
  const environment = [1.5, 3].map(x =>
    ({ x, y: 5.4, z: 0, element: 'C', groupId: 2, residue: 'B' }));
  const contacts = points => points.reduce((total, atom) => total + environment.filter(other =>
    (atom.x - other.x) ** 2 + (atom.y - other.y) ** 2 < 5.5 ** 2).length, 0);
  const first = refineLigand(atoms, [[0, 1]], environment, 2, 'ligand');
  assert.ok(first);
  const moved = atoms.map((atom, i) => ({ ...atom, x: first.positions[i][0],
    y: first.positions[i][1], z: first.positions[i][2] }));
  assert.equal(contacts(atoms), 1);
  assert.ok(contacts(moved) > contacts(atoms));
  assert.equal(first.after, 0);
  assert.ok(Math.abs(distance(first.positions[0], first.positions[1]) - 1.5) < 0.15);
  assert.equal(refineLigand(moved, [[0, 1]], environment, 2, 'ligand'), null);
});

test('one ligand refinement considers clashes from multiple protein chains', () => {
  const atoms = [0, 1.5, 3].map(x => ({ x, y: 0, z: 0, element: 'C', residue: 'L' }));
  const bonds = [[0, 1], [1, 2]];
  const environment = [
    { x: 0, y: 0, z: 1.5, element: 'C', residue: 'A', groupId: 1, groupType: 'protein' },
    { x: 3, y: 0, z: 1.5, element: 'C', residue: 'B', groupId: 2, groupType: 'protein' }
  ];
  const first = refineLigand(atoms, bonds, environment, null, 'mixed');
  assert.ok(first);
  assert.equal(first.before, 4);
  assert.equal(first.after, 0);
  const settled = atoms.map((atom, i) => ({ ...atom, x: first.positions[i][0],
    y: first.positions[i][1], z: first.positions[i][2] }));
  assert.equal(refineLigand(settled, bonds, environment, null, 'mixed'), null);
});
