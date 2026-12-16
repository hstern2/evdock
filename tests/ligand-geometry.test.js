import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { standaloneRing, fuseRing, buildFragment } from '../src/ligand-fragments.js';
import { aromaticCycles, curvedCageAtoms, planarizeSp2Geometry, relaxAddedGeometry, relaxLigandGeometry, sp2Centers } from '../src/ligand-geometry.js';

const distance = (a, b) => Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z);
const fullerene = JSON.parse(readFileSync(new URL('./fixtures/5hkn-60c.json', import.meta.url)));

test('loaded 5HKN fullerene keeps its curved cage through geometry optimization', () => {
  const { atoms, bonds } = fullerene;
  assert.equal(curvedCageAtoms(atoms, bonds).size, 60);
  for (const updated of [planarizeSp2Geometry(atoms, bonds), relaxLigandGeometry(atoms, bonds)]) {
    const maxMove = Math.max(...updated.map((atom, i) => distance(atom, atoms[i])));
    assert.ok(maxMove < 0.03, `C60 atom moved ${maxMove.toFixed(3)} Å`);
  }
});

test('flat fused aromatics are not classified as curved cages', () => {
  const ring = standaloneRing('phenyl', [0, 0, 0], [1, 0, 0], [0, 1, 0]);
  const fused = fuseRing(ring.atoms, ring.bonds, 0, 1, 'phenyl');
  assert.equal(curvedCageAtoms(fused.atoms, fused.bonds).size, 0);
});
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

test('a phenyl substituent stays in the ring plane', () => {
  const ring = standaloneRing('phenyl', [0, 0, 0], [1, 0, 0], [0, 1, 0]);
  const root = ring.atoms[0];
  ring.atoms.push({ x: root.x * 1.9, y: root.y * 1.9, z: root.z + 0.6, element: 'C' });
  ring.bonds.push([0, 6, 1]);
  const atoms = relaxLigandGeometry(ring.atoms, ring.bonds);
  const a = atoms[0], b = atoms[1], c = atoms[2];
  const ab = [b.x - a.x, b.y - a.y, b.z - a.z];
  const ac = [c.x - a.x, c.y - a.y, c.z - a.z];
  const normal = [ab[1] * ac[2] - ab[2] * ac[1],
    ab[2] * ac[0] - ab[0] * ac[2], ab[0] * ac[1] - ab[1] * ac[0]];
  const depth = atoms.map(atom => Math.abs(((atom.x - a.x) * normal[0] +
    (atom.y - a.y) * normal[1] + (atom.z - a.z) * normal[2]) / Math.hypot(...normal)));
  assert.ok(Math.max(...depth) < 0.02);
});

test('fused phenyl rings stay coplanar with bonded lengths after optimization', () => {
  const ring = standaloneRing('phenyl', [0, 0, 0], [1, 0, 0], [0, 1, 0]);
  const fused = fuseRing(ring.atoms, ring.bonds, 0, 1, 'phenyl');
  fused.atoms[8].z += 0.5;
  const atoms = relaxLigandGeometry(fused.atoms, fused.bonds);
  const a = atoms[0], b = atoms[1], c = atoms[2];
  const ab = [b.x - a.x, b.y - a.y, b.z - a.z];
  const ac = [c.x - a.x, c.y - a.y, c.z - a.z];
  const normal = [ab[1] * ac[2] - ab[2] * ac[1],
    ab[2] * ac[0] - ab[0] * ac[2], ab[0] * ac[1] - ab[1] * ac[0]];
  assert.ok(atoms.every(atom => Math.abs(((atom.x - a.x) * normal[0] +
    (atom.y - a.y) * normal[1] + (atom.z - a.z) * normal[2]) / Math.hypot(...normal)) < 0.02));
  assert.ok(fused.bonds.every(([i, j]) => Math.abs(distance(atoms[i], atoms[j]) - 1.4) < 0.05));
});

test('a short-bonded phenyl ring remains planar when bond orders are missing', () => {
  const ring = standaloneRing('phenyl', [0, 0, 0], [1, 0, 0], [0, 1, 0]);
  ring.atoms[2].z += 0.5;
  const bonds = ring.bonds.map(([a, b]) => [a, b, 1]);
  const atoms = relaxLigandGeometry(ring.atoms, bonds);
  const a = atoms[0], b = atoms[1], c = atoms[2];
  const ab = [b.x - a.x, b.y - a.y, b.z - a.z];
  const ac = [c.x - a.x, c.y - a.y, c.z - a.z];
  const normal = [ab[1] * ac[2] - ab[2] * ac[1],
    ab[2] * ac[0] - ab[0] * ac[2], ab[0] * ac[1] - ab[1] * ac[0]];
  assert.ok(atoms.every(atom => Math.abs(((atom.x - a.x) * normal[0] +
    (atom.y - a.y) * normal[1] + (atom.z - a.z) * normal[2]) / Math.hypot(...normal)) < 0.02));
});

test('five-membered aromatic rings keep their ring angles during optimization', () => {
  const ring = standaloneRing('furan', [0, 0, 0], [1, 0, 0], [0, 1, 0]);
  const atoms = relaxLigandGeometry(ring.atoms, ring.bonds);
  for (let i = 0; i < 5; i++)
    assert.ok(Math.abs(angle(atoms, (i + 4) % 5, i, (i + 1) % 5) - 108) < 12);
});

test('carbonyl and alkene sp2 centers relax to planar geometry', () => {
  const carbonyl = [
    { x: 0, y: 0, z: 0, element: 'C' }, { x: 1.25, y: 0, z: 0, element: 'O' },
    { x: -0.7, y: 1.25, z: 0, element: 'C' }, { x: -0.7, y: -1.25, z: 0.6, element: 'C' }
  ];
  const flat = relaxLigandGeometry(carbonyl, [[0, 1, 2], [0, 2, 1], [0, 3, 1]]);
  const cross = (a, b) => [a[1] * b[2] - a[2] * b[1],
    a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  const delta = (a, b) => [a.x - b.x, a.y - b.y, a.z - b.z];
  const plane = cross(delta(flat[1], flat[0]), delta(flat[2], flat[0]));
  assert.ok(Math.abs(delta(flat[3], flat[0]).reduce((sum, value, i) => sum + value * plane[i], 0) /
    Math.hypot(...plane)) < 0.02);

  const alkene = [
    { x: 0, y: 0, z: 0, element: 'C' }, { x: 1.34, y: 0, z: 0, element: 'C' },
    { x: -0.7, y: 1.2, z: 0, element: 'C' }, { x: 2.04, y: -1.2, z: 0.7, element: 'C' }
  ];
  const planar = planarizeSp2Geometry(alkene, [[0, 1, 2], [0, 2, 1], [1, 3, 1]]);
  const alkenePlane = cross(delta(planar[1], planar[0]), delta(planar[2], planar[0]));
  assert.ok(Math.abs(delta(planar[3], planar[0]).reduce((sum, value, i) => sum + value * alkenePlane[i], 0) /
    Math.hypot(...alkenePlane)) < 0.02);
});

test('a cumulene center is not classified as sp2', () => {
  const atoms = [0, 1.3, 2.6].map(x => ({ x, y: 0, z: 0, element: 'C' }));
  const centers = sp2Centers(atoms, [[0, 1, 2], [1, 2, 2]]);
  assert.equal(centers.has(1), false);
  assert.equal(centers.has(0), true);
  assert.equal(centers.has(2), true);
});

test('an amide nitrogen and its substituent stay in the carbonyl plane', () => {
  const atoms = [
    { x: 0, y: 0, z: 0, element: 'C' }, { x: 1.25, y: 0, z: 0, element: 'O' },
    { x: -0.7, y: 1.2, z: 0, element: 'C' }, { x: -0.7, y: -1.2, z: 0, element: 'N' },
    { x: -2.1, y: -1.2, z: 0.6, element: 'C' }
  ];
  const bonds = [[0, 1, 2], [0, 2, 1], [0, 3, 1], [3, 4, 1]];
  assert.equal(sp2Centers(atoms, bonds).has(3), true);
  const result = relaxLigandGeometry(atoms, bonds);
  const a = result[0], b = result[1], c = result[3], d = result[4];
  const ab = [b.x - a.x, b.y - a.y, b.z - a.z];
  const ac = [c.x - a.x, c.y - a.y, c.z - a.z];
  const ad = [d.x - a.x, d.y - a.y, d.z - a.z];
  const normal = [ab[1] * ac[2] - ab[2] * ac[1],
    ab[2] * ac[0] - ab[0] * ac[2], ab[0] * ac[1] - ab[1] * ac[0]];
  assert.ok(Math.abs(ad.reduce((sum, value, i) => sum + value * normal[i], 0) /
    Math.hypot(...normal)) < 0.02);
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
  assert.ok(atoms.slice(0, 6).some((atom, i) => distance(atom, placed.atoms[i]) > 0.001));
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

test('sulfonyl centers stay tetrahedral while CO2 stays linear', () => {
  const at = (element, x, y, z) => ({ element, x, y, z });
  const sulfone = [at('S', 0, 0, 0), at('O', 1.2, 0.8, 0.3), at('O', -1.2, 0.8, -0.3),
    at('C', 0.4, -1.1, 1.2), at('C', -0.4, -1.1, -1.2)];
  const relaxed = relaxLigandGeometry(sulfone, [[0, 1, 2], [0, 2, 2], [0, 3, 1], [0, 4, 1]]);
  assert.ok(distance(relaxed[1], relaxed[2]) < 2.7, 'O-S-O must not open toward 180°');
  assert.ok(distance(relaxed[3], relaxed[4]) < 3.2, 'C-S-C must not open toward 180°');
  const co2 = [at('O', -1.2, 0.3, 0), at('C', 0, 0, 0), at('O', 1.1, 0.4, 0.2)];
  const linear = relaxLigandGeometry(co2, [[0, 1, 2], [1, 2, 2]]);
  assert.ok(distance(linear[0], linear[2]) > 2.2, 'CO2 should relax toward linear');
});

test('a six-ring with ring oxygen and short single bonds is not aromatic', () => {
  const ring = (elements) => elements.map((element, i) => ({ element,
    x: 1.4 * Math.cos(i * Math.PI / 3), y: 1.4 * Math.sin(i * Math.PI / 3), z: 0 }));
  const bonds = Array.from({ length: 6 }, (_, i) => [i, (i + 1) % 6, 1]);
  assert.equal(aromaticCycles(ring(['C', 'O', 'C', 'C', 'O', 'C']), bonds).length, 0);
  assert.equal(aromaticCycles(ring(['C', 'N', 'C', 'C', 'N', 'C']), bonds).length, 1);
});
