import { test } from 'node:test';
import assert from 'node:assert/strict';
import { standaloneRing, fuseRing, buildFragment } from '../src/ligand-fragments.js';
import { relaxAddedGeometry, relaxLigandGeometry } from '../src/ligand-geometry.js';

const distance = (a, b) => Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z);
function angle(atoms, a, center, b) {
  const first = [atoms[a].x - atoms[center].x, atoms[a].y - atoms[center].y, atoms[a].z - atoms[center].z];
  const second = [atoms[b].x - atoms[center].x, atoms[b].y - atoms[center].y, atoms[b].z - atoms[center].z];
  const cosine = first.reduce((sum, value, axis) => sum + value * second[axis], 0) /
    (Math.hypot(...first) * Math.hypot(...second));
  return Math.acos(Math.max(-1, Math.min(1, cosine))) * 180 / Math.PI;
}

test('saturated rings relax to bonded lengths and tetrahedral angles on placement', () => {
  const placed = standaloneRing('cyclohexyl', [0, 0, 0], [1, 0, 0], [0, 1, 0]);
  const atoms = relaxAddedGeometry(placed.atoms, placed.bonds, 0, [],
    { size: 6, aromatic: false, start: 0 });
  for (const [a, b] of placed.bonds) assert.ok(Math.abs(distance(atoms[a], atoms[b]) - 1.54) < 0.05);
  for (let i = 0; i < 6; i++)
    assert.ok(Math.abs(angle(atoms, (i + 5) % 6, i, (i + 1) % 6) - 109.5) < 4);
});

test('cyclopentane keeps a puckered envelope after relaxation', () => {
  const placed = standaloneRing('cyclopentyl', [0, 0, 0], [1, 0, 0], [0, 1, 0]);
  const atoms = relaxAddedGeometry(placed.atoms, placed.bonds, 0, [],
    { size: 5, aromatic: false, start: 0 });
  const depths = atoms.map(atom => atom.z);
  assert.ok(Math.max(...depths) - Math.min(...depths) > 0.3);
  assert.ok(placed.bonds.every(([a, b]) => Math.abs(distance(atoms[a], atoms[b]) - 1.54) < 0.05));
});

test('phenyl stays planar during local and full geometry optimization', () => {
  const ring = standaloneRing('phenyl', [0, 0, 0], [1, 0, 0], [0, 1, 0]);
  ring.atoms[2].z += 0.65;
  for (const optimized of [
    relaxAddedGeometry(ring.atoms, ring.bonds, 0, [], { size: 6, aromatic: true, start: 0 }),
    relaxLigandGeometry(ring.atoms, ring.bonds)
  ]) {
    const a = optimized[0], b = optimized[1], c = optimized[2];
    const ab = [b.x - a.x, b.y - a.y, b.z - a.z];
    const ac = [c.x - a.x, c.y - a.y, c.z - a.z];
    const normal = [ab[1] * ac[2] - ab[2] * ac[1],
      ab[2] * ac[0] - ab[0] * ac[2], ab[0] * ac[1] - ab[1] * ac[0]];
    const norm = Math.hypot(...normal);
    assert.ok(optimized.every(atom => Math.abs(
      ((atom.x - a.x) * normal[0] + (atom.y - a.y) * normal[1] +
        (atom.z - a.z) * normal[2]) / norm) < 0.01));
    assert.ok(ring.bonds.every(([i, j]) => Math.abs(distance(optimized[i], optimized[j]) - 1.4) < 0.08));
  }
});

test('fused saturated rings relax on entry with local junction motion', () => {
  const placed = standaloneRing('cyclohexyl', [0, 0, 0], [1, 0, 0], [0, 1, 0]);
  placed.atoms = relaxAddedGeometry(placed.atoms, placed.bonds, 0, [],
    { size: 6, aromatic: false, start: 0 });
  const fused = fuseRing(placed.atoms, placed.bonds, 0, 1, 'cyclohexyl');
  assert.ok(fused);
  const atoms = relaxAddedGeometry(fused.atoms, fused.bonds, 6, [],
    { size: 6, aromatic: false, fused: true, a: 0, b: 1 });
  assert.ok(atoms.slice(0, 6).every((atom, i) => distance(atom, placed.atoms[i]) < 0.12));
  assert.ok(atoms.slice(0, 6).some((atom, i) => distance(atom, placed.atoms[i]) > 0.01));
  for (const [a, b] of fused.bonds.slice(6))
    assert.ok(Math.abs(distance(atoms[a], atoms[b]) - 1.54) < 0.06);
  for (const [a, center, b] of [[1, 6, 7], [6, 7, 8], [7, 8, 9], [8, 9, 0]])
    assert.ok(Math.abs(angle(atoms, a, center, b) - 109.5) < 6);
  const next = fuseRing(atoms, fused.bonds, 6, 7, 'cyclohexyl');
  assert.ok(next);
  const extended = relaxAddedGeometry(next.atoms, next.bonds, 10, [],
    { size: 6, aromatic: false, fused: true, a: 6, b: 7 });
  assert.ok(next.bonds.slice(11).every(([a, b]) => Math.abs(distance(extended[a], extended[b]) - 1.54) < 0.06));
});

test('three fused rings meet at a valid carbon junction', () => {
  const first = standaloneRing('cyclohexyl', [0, 0, 0], [1, 0, 0], [0, 1, 0]);
  first.atoms = relaxAddedGeometry(first.atoms, first.bonds, 0, [],
    { size: 6, aromatic: false, start: 0 });
  const second = fuseRing(first.atoms, first.bonds, 0, 1, 'cyclohexyl');
  second.atoms = relaxAddedGeometry(second.atoms, second.bonds, 6, [],
    { size: 6, aromatic: false, fused: true, a: 0, b: 1 });
  const third = fuseRing(second.atoms, second.bonds, 1, 2, 'cyclohexyl');
  assert.ok(third);
  const atoms = relaxAddedGeometry(third.atoms, third.bonds, 10, [],
    { size: 6, aromatic: false, fused: true, a: 1, b: 2 });
  const degree = atoms.map(() => 0);
  for (const [a, b] of third.bonds) { degree[a]++; degree[b]++; }
  assert.equal(degree[1], 4);
  assert.ok(degree.every(value => value <= 4));
  assert.ok(third.bonds.every(([a, b]) => Math.abs(distance(atoms[a], atoms[b]) - 1.54) < 0.07));
});

test('new functional groups relax with typed root fixed', () => {
  const root = { x: 0, y: 0, z: 0, element: 'C' };
  const group = buildFragment([root], [], 0, 'cf3', [], null, true);
  const atoms = relaxAddedGeometry(group.atoms, group.bonds, 1);
  assert.deepEqual([atoms[0].x, atoms[0].y, atoms[0].z, atoms[0].element], [0, 0, 0, 'C']);
  for (let i = 1; i < atoms.length; i++)
    assert.ok(Math.abs(distance(atoms[0], atoms[i]) - 1.34) < 0.06);
  for (let i = 1; i < atoms.length; i++) for (let j = i + 1; j < atoms.length; j++)
    assert.ok(Math.abs(angle(atoms, i, 0, j) - 109.5) < 7);
});

test('changing atom identity relaxes its nearby bond geometry', () => {
  const atoms = [{ x: 0, y: 0, z: 0, element: 'C' },
    { x: 1.54, y: 0, z: 0, element: 'O' }];
  const changed = relaxAddedGeometry(atoms, [[0, 1, 1]], atoms.length, [], { editedAtom: 1 });
  assert.ok(Math.abs(distance(changed[0], changed[1]) - 1.43) < 0.03);
  assert.ok(distance(changed[0], atoms[0]) < 0.1);
});

test('atom growth relaxes the new bond and its neighboring bonds', () => {
  const atoms = [0, 1.8, 3.6, 5.14].map(x => ({ x, y: 0, z: 0, element: 'C' }));
  const relaxed = relaxAddedGeometry(atoms, [[0, 1, 1], [1, 2, 1], [2, 3, 1]], 3,
    [], { editedAtom: 2 });
  assert.ok(Math.abs(distance(relaxed[1], relaxed[2]) - 1.54) <
    Math.abs(distance(atoms[1], atoms[2]) - 1.54));
  assert.ok(Math.abs(distance(relaxed[2], relaxed[3]) - 1.54) < 0.08);
});

test('ring closure relaxes both ends of the new bond', () => {
  const atoms = [0, 1, 2, 3, 4].map(i => ({
    x: 1.45 * Math.cos(i * 2 * Math.PI / 5),
    y: 1.45 * Math.sin(i * 2 * Math.PI / 5), z: i % 2 ? 0.2 : -0.2, element: 'C'
  }));
  const bonds = [[0, 1, 1], [1, 2, 1], [2, 3, 1], [3, 4, 1], [4, 0, 1]];
  const relaxed = relaxAddedGeometry(atoms, bonds, atoms.length, [], { editedAtoms: [0, 4] });
  assert.ok(Math.abs(distance(relaxed[0], relaxed[4]) - 1.54) <
    Math.abs(distance(atoms[0], atoms[4]) - 1.54));
  assert.ok(distance(relaxed[1], atoms[1]) > 0.01);
});

test('standalone optimization bends a straight ligand and settles in one click', () => {
  const atoms = [{ x: 0, y: 0, z: 0, element: 'C' },
    { x: 2, y: 0, z: 0, element: 'C' }, { x: 3.6, y: 0, z: 0, element: 'O' }];
  const bonds = [[0, 1, 1], [1, 2, 1]];
  const optimized = relaxLigandGeometry(atoms, bonds);
  assert.ok(Math.abs(distance(optimized[0], optimized[1]) - 1.54) < 0.06);
  assert.ok(Math.abs(distance(optimized[1], optimized[2]) - 1.43) < 0.06);
  assert.ok(Math.abs(angle(optimized, 0, 1, 2) - 109.5) < 3);
  const repeated = relaxLigandGeometry(optimized, bonds);
  assert.ok(repeated.every((atom, i) => distance(atom, optimized[i]) < 1e-3));
});

test('standalone optimization keeps explicit hydrogen bonds short', () => {
  const atoms = [{ x: 0, y: 0, z: 0, element: 'C' },
    { x: 1.3, y: 0, z: 0, element: 'H' }];
  const optimized = relaxLigandGeometry(atoms, [[0, 1, 1]]);
  assert.ok(Math.abs(distance(...optimized) - 1.08) < 0.03);
});
