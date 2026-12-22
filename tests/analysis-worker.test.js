import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { standaloneRing, fuseRing } from '../src/ligand-fragments.js';
import { planarizeSp2Geometry, relaxAddedGeometry } from '../src/ligand-geometry.js';
import { addAtomPosition, closeRingGeometry } from '../src/ligand-edit.js';
import { Matrix4, Quaternion, Vector3 } from 'three';
import { vdwRadius } from '../src/elements.js';

const messages = [];
globalThis.self = { postMessage: message => messages.push(message) };
await import('../src/analysis.worker.js');

const send = message => {
  messages.length = 0;
  self.onmessage({ data: { revision: 1, id: 1, transforms: [], ...message } });
  return messages.at(-1);
};
const distance = (a, b) => Math.hypot(...a.map((value, axis) => value - b[axis]));

test('worker optimizes 5HKN fullerene near protein without distorting the cage', () => {
  const { atoms, bonds, environment } = JSON.parse(
    readFileSync(new URL('./fixtures/5hkn-60c.json', import.meta.url)));
  const placed = atoms.map(atom => ({ ...atom, x: atom.x + 2 }));
  send({ type: 'add', fastOnly: true, group: { id: 980, type: 'protein', atoms: environment } });
  const result = send({ type: 'optimizeLigand', id: 981, atoms: placed, bonds, targetId: 980,
    transforms: [{ id: 980, matrix: new Matrix4().toArray() }] }).result;
  assert.ok(result);
  assert.ok(result.before > 0);
  assert.equal(result.after, 0);
  const original = placed.map(atom => [atom.x, atom.y, atom.z]);
  const maxBondChange = Math.max(...bonds.map(([a, b]) => Math.abs(
    distance(result.positions[a], result.positions[b]) - distance(original[a], original[b]))));
  assert.ok(maxBondChange < 0.1, `C60 bond changed ${maxBondChange.toFixed(3)} Å`);
  let maxCageChange = 0;
  for (let a = 0; a < original.length; a++) for (let b = a + 1; b < original.length; b++)
    maxCageChange = Math.max(maxCageChange, Math.abs(
      distance(result.positions[a], result.positions[b]) - distance(original[a], original[b])));
  assert.ok(maxCageChange < 0.4, `C60 cage changed ${maxCageChange.toFixed(3)} Å`);
});

test('adding an atom relaxes its neighboring geometry in the worker', () => {
  const result = send({ type: 'addLigandAtom', atoms: [
    { x: 0, y: 0, z: 0, element: 'C' }, { x: 1.8, y: 0, z: 0, element: 'C' }
  ], bonds: [[0, 1, 1]], anchor: 1, element: 'C', order: 1 });
  assert.equal(result.positions.length, 3);
  assert.ok(Math.abs(distance(result.positions[0], result.positions[1]) - 1.54) < 0.07);
  assert.ok(Math.abs(distance(result.positions[1], result.positions[2]) - 1.54) < 0.07);
});

test('worker grows ethane from a single carbon', () => {
  const result = send({ type: 'addLigandAtom', atoms: [{ x: 0, y: 0, z: 0, element: 'C' }],
    bonds: [], anchor: 0, element: 'C', order: 1, preferred: [1, 0, 0] });
  assert.equal(result.positions.length, 2);
  assert.ok(Math.abs(distance(...result.positions) - 1.54) < 0.03);
});

test('worker builds and relaxes a dragged PEG linker', () => {
  const result = send({ type: 'addFragment', atoms: [
    { x: 0, y: 0, z: 0, element: 'O' }
  ], bonds: [], anchor: 0, fragment: 'peg', repeats: 3, preferred: [1, 0, 0],
  pegSide: [0, 1, 0] }).result;
  assert.ok(result);
  assert.equal(result.atoms.length, 10);
  assert.equal(result.bonds.length, 9);
  assert.equal(result.atoms.at(-1).element, 'O');
  assert.ok(result.atoms.every(atom => Math.abs(atom.z) < 1e-6));
  for (const [a, b] of result.bonds)
    assert.ok(Math.abs(distance([result.atoms[a].x, result.atoms[a].y, result.atoms[a].z],
      [result.atoms[b].x, result.atoms[b].y, result.atoms[b].z]) -
      (result.atoms[a].element === 'C' && result.atoms[b].element === 'C' ? 1.54 : 1.43)) < 0.12);
});

test('PEG tool can start a molecule in empty space', () => {
  const result = send({ type: 'placeFragment', kind: 'peg', repeats: 2,
    center: [4, 2, 0], right: [1, 0, 0], up: [0, 1, 0], preferred: [1, 0, 0] }).result;
  assert.ok(result);
  assert.equal(result.atoms.length, 7);
  assert.equal(result.bonds.length, 6);
  assert.equal(result.atoms[0].element, 'O');
  assert.equal(result.atoms.at(-1).element, 'O');
});

test('worker connects two ligand atoms with a PEG bridge', () => {
  const result = send({ type: 'bridgePeg', bId: 1, atoms: [
    { x: 0, y: 0, z: 0, element: 'O' },
    { x: 8, y: 2, z: 0, element: 'O' }
  ], bonds: [], anchor: 0, target: 1, repeats: 3,
  preferred: [1, 0, 0], pegSide: [0, 1, 0],
  pegPath: [[0, 0, 0], [4, 0, 0], [8, 2, 0]] }).result;
  assert.ok(result);
  assert.equal(result.atoms.length, 10);
  assert.equal(result.bonds.length, 9);
  assert.equal(result.bonds.at(-1)[1], 1);
  assert.ok(result.atoms.every(atom => [atom.x, atom.y, atom.z].every(Number.isFinite)));
});

test('worker optimizes a single drawn oxygen against another ligand', () => {
  send({ type: 'add', fastOnly: true, group: { id: 940, type: 'ligand', atoms: [
    { x: 0, y: 0, z: 0, element: 'O', residue: 'HOH' }
  ] } });
  const result = send({ type: 'optimizeLigand', id: 941, atoms: [
    { x: 0, y: 0, z: 0, element: 'O', residue: 'HOH' }
  ], bonds: [], targetId: null, transforms: [{ id: 940, matrix: new Matrix4().toArray() }] }).result;
  assert.ok(result);
  assert.equal(result.before, 1);
  assert.equal(result.after, 0);
  assert.ok(distance(result.positions[0], [0, 0, 0]) > 2.44);
});

test('two single-oxygen molecules at contact distance are H-bond candidates', () => {
  for (const [id, x] of [[942, 0], [943, 2.8]])
    send({ type: 'add', fastOnly: true, group: { id, type: 'ligand', atoms: [
      { x, y: 0, z: 0, element: 'O', residue: 'HOH' }
    ] } });
  const result = send({ type: 'score', fast: true, transforms: [942, 943].map(id =>
    ({ id, matrix: new Matrix4().toArray() })) });
  assert.equal(result.pairs[0].clashes, 0);
  assert.equal(result.pairs[0].lines[0].kind, 'hbond');
});

test('closing a ring returns relaxed coordinates for the entire local ring', () => {
  const atoms = Array.from({ length: 5 }, (_, i) => ({
    x: 1.4 * Math.cos(i * 2 * Math.PI / 5),
    y: 1.4 * Math.sin(i * 2 * Math.PI / 5), z: i % 2 ? 0.1 : -0.1, element: 'C'
  }));
  const result = send({ type: 'closeRing', atoms,
    bonds: [[0, 1, 1], [1, 2, 1], [2, 3, 1], [3, 4, 1]], start: 0, end: 4, order: 1 });
  assert.equal(result.positions.length, 5);
  assert.ok(Math.abs(distance(result.positions[0], result.positions[4]) - 1.54) < 0.07);
});

test('worker closes a one-carbon bridge across cyclohexane', () => {
  const ring = standaloneRing('cyclohexyl', [0, 0, 0], [1, 0, 0], [0, 1, 0]);
  const atoms = relaxAddedGeometry(ring.atoms, ring.bonds, 0, [],
    { size: 6, aromatic: false, start: 0 });
  const [x, y, z] = addAtomPosition(atoms, ring.bonds, 0, 'C', [], 1, [-1, 0, 0]);
  const result = send({ type: 'closeRing', atoms: [...atoms, { x, y, z, element: 'C' }],
    bonds: [...ring.bonds, [0, 6, 1]], start: 6, end: 3, order: 1 });
  assert.equal(result.positions.length, 7);
  assert.ok(Math.abs(distance(result.positions[6], result.positions[3]) - 1.54) < 0.1);
});

test('Optimize relaxes a strained bridgehead while clearing a nearby protein clash', () => {
  const ring = standaloneRing('cyclohexyl', [0, 0, 0], [1, 0, 0], [0, 1, 0]);
  const base = relaxAddedGeometry(ring.atoms, ring.bonds, 0, [],
    { size: 6, aromatic: false, start: 0 });
  const point = addAtomPosition(base, ring.bonds, 0, 'C', [], 1, [0, 0, 1]);
  const bonds = [...ring.bonds, [0, 6, 1]];
  const placed = [...base, { x: point[0], y: point[1], z: point[2], element: 'C' }];
  const closed = closeRingGeometry(placed, bonds, 6, 3);
  assert.ok(closed);
  const atoms = placed.map((atom, i) => ({ ...atom, x: closed[i][0], y: closed[i][1], z: closed[i][2] }));
  bonds.push([6, 3, 1]);
  send({ type: 'add', fastOnly: true, group: { id: 990, type: 'protein', atoms: [
    { x: 0, y: 0, z: 3, element: 'C' }
  ] } });
  const result = send({ type: 'optimizeLigand', id: 991, relaxInternal: true,
    atoms, bonds, targetId: 990,
    transforms: [{ id: 990, matrix: new Matrix4().toArray() }] }).result;
  assert.ok(result);
  assert.equal(result.after, 0);
  const maxBondError = Math.max(...bonds.map(([a, b]) =>
    Math.abs(distance(result.positions[a], result.positions[b]) - 1.54)));
  assert.ok(maxBondError < 0.08, `bridge bond error ${maxBondError.toFixed(3)} Å`);
});

test('long PEG bridge still joins two aromatic ends', () => {
  const first = standaloneRing('phenyl', [0, 0, 0], [1, 0, 0], [0, 1, 0]);
  const second = standaloneRing('phenyl', [40, 0, 0], [1, 0, 0], [0, 1, 0]);
  const atoms = [...first.atoms, ...second.atoms];
  const bonds = [...first.bonds, ...second.bonds.map(([a, b, order]) => [a + 6, b + 6, order])];
  const path = [[atoms[0].x, atoms[0].y, atoms[0].z],
    [atoms[6].x, atoms[6].y, atoms[6].z]];
  const result = send({ type: 'bridgePeg', bId: 992, atoms, bonds,
    anchor: 0, target: 6, repeats: 10, preferred: [1, 0, 0],
    pegSide: [0, 1, 0], pegPath: path }).result;
  assert.ok(result);
  assert.equal(result.atoms.length, 43);
  assert.equal(result.bonds.length, 44);
  assert.equal(result.bonds.at(-1)[1], 6);
  assert.ok(result.atoms.every(atom => [atom.x, atom.y, atom.z].every(Number.isFinite)));
});

test('a lone cyclohexane has no interface contacts or clashes', () => {
  const ring = standaloneRing('cyclohexyl', [0, 0, 0], [1, 0, 0], [0, 1, 0]);
  send({ type: 'add', group: { id: 501, type: 'ligand', atoms: ring.atoms.map((atom, i) =>
    ({ ...atom, residue: 'CYC1', atomName: `C${i + 1}`, resName: 'CYC' })) } });
  const result = send({ type: 'score', fast: true,
    transforms: [{ id: 501, matrix: new Matrix4().toArray() }] });
  assert.deepEqual(result.pairs, []);
});

test('reported contacts and clashes match their scored marks', () => {
  send({ type: 'add', fastOnly: true, group: { id: 901, type: 'protein', atoms: [
    { x: 0, y: 0, z: 0, element: 'C', residue: 'A1', atomName: 'CB', resName: 'ALA' },
    { x: 20, y: 0, z: 0, element: 'N', residue: 'A2', atomName: 'NZ', resName: 'LYS' }
  ] } });
  send({ type: 'add', fastOnly: true, group: { id: 902, type: 'protein', atoms: [
    { x: 3.8, y: 0, z: 0, element: 'C', residue: 'B1', atomName: 'CB', resName: 'ALA' },
    { x: 21, y: 0, z: 0, element: 'O', residue: 'B2', atomName: 'OD1', resName: 'ASP' }
  ] } });
  for (const fast of [true, false]) {
    const pair = send({ type: 'score', fast, transforms: [901, 902].map(id =>
      ({ id, matrix: new Matrix4().toArray() })) }).pairs[0];
    assert.equal(pair.contacts, 1);
    assert.equal(pair.lines.length, 1);
    assert.equal(pair.clashes, 1);
    assert.equal(pair.clashSites.length, 1);
  }
});

test('ligand atoms contacting one protein residue get separate lines', () => {
  send({ type: 'add', group: { id: 903, type: 'ligand', atoms: [
    { x: 0, y: 0, z: 0, element: 'C', residue: 'L1', atomName: 'C1', resName: 'LIG' },
    { x: 0, y: 1.2, z: 0, element: 'C', residue: 'L1', atomName: 'C2', resName: 'LIG' }
  ] } });
  send({ type: 'add', fastOnly: true, group: { id: 904, type: 'protein', atoms: [
    { x: 3.8, y: 0, z: 0, element: 'C', residue: 'P1', atomName: 'CB', resName: 'ALA' }
  ] } });
  const pair = send({ type: 'score', fast: true, transforms: [903, 904].map(id =>
    ({ id, matrix: new Matrix4().toArray() })) }).pairs[0];
  assert.equal(pair.contacts, 2);
  assert.equal(pair.lines.length, 2);
  assert.equal(pair.clashes, 0);
});

test('closing a cyclopropyl ring beside phenyl relaxes its attachment angles', () => {
  const phenyl = standaloneRing('phenyl', [0, 0, 0], [1, 0, 0], [0, 1, 0]);
  const root = phenyl.atoms[0];
  const first = { x: root.x + 1.54, y: root.y, z: root.z, element: 'C' };
  const second = { x: first.x + 1.54, y: first.y, z: first.z, element: 'C' };
  const third = { x: first.x + 0.8, y: first.y + 1.1, z: first.z + 0.1, element: 'C' };
  const atoms = [...phenyl.atoms, first, second, third];
  const bonds = [...phenyl.bonds, [0, 6, 1], [6, 7, 1], [6, 8, 1]];
  const points = send({ type: 'closeRing', atoms, bonds, start: 7, end: 8 }).positions;
  assert.ok(points);
  const angle = (a, center, b) => {
    const u = points[a].map((value, axis) => value - points[center][axis]);
    const v = points[b].map((value, axis) => value - points[center][axis]);
    return Math.acos(u.reduce((sum, value, axis) => sum + value * v[axis], 0) /
      Math.hypot(...u) / Math.hypot(...v)) * 180 / Math.PI;
  };
  assert.ok(Math.abs(distance(points[7], points[8]) - 1.54) < 0.08);
  assert.ok(Math.abs(angle(7, 6, 8) - 60) < 5);
  assert.ok(Math.abs(angle(0, 6, 7) - 110) < 15);
  assert.ok(Math.abs(angle(0, 6, 8) - 110) < 15);
});

test('one click settles a drawn fused ring in the 7AMA protein pocket', () => {
  const ring = standaloneRing('phenyl', [-15.802, -12.761, -16.577], [1, 0, 0], [0, 1, 0]);
  const ligand = fuseRing(ring.atoms, ring.bonds, 0, 1, 'cyclopentyl');
  const pocket = [
    [-12.931, -10.680, -16.330, 'O'], [-11.878, -10.341, -15.792, 'C'],
    [-11.339, -11.165, -14.634, 'C'], [-12.476, -11.763, -13.887, 'N'],
    [-11.179, -9.263, -16.101, 'N'], [-18.395, -15.203, -15.625, 'C'],
    [-15.329, -10.016, -13.441, 'C'], [-16.914, -12.189, -14.085, 'C'],
    [-10.406, -12.262, -15.139, 'C'], [-17.821, -15.756, -14.362, 'C'],
    [-11.338, -8.464, -17.339, 'C'], [-12.853, -11.240, -12.730, 'C'],
    [-18.868, -16.296, -16.571, 'C'], [-17.213, -15.685, -19.431, 'N'],
    [-14.779, -16.608, -18.800, 'O']
  ].map(([x, y, z, element], i) => ({ x, y, z, element, residue: `P${i}`,
    resName: 'ALA', atomName: `C${i}` }));
  send({ type: 'add', fastOnly: true, group: { id: 905, type: 'protein', atoms: pocket } });
  const transforms = [{ id: 905, matrix: new Matrix4().toArray() }];
  const first = send({ type: 'optimizeLigand', id: 906, atoms: ligand.atoms,
    bonds: ligand.bonds, targetId: null, transforms }).result;
  assert.ok(first);
  assert.ok(first.before > 0);
  assert.equal(first.after, 0);
  const settled = ligand.atoms.map((atom, i) => ({ ...atom,
    x: first.positions[i][0], y: first.positions[i][1], z: first.positions[i][2] }));
  assert.ok(settled.every((atom, i) => distance([atom.x, atom.y, atom.z],
    [ligand.atoms[i].x, ligand.atoms[i].y, ligand.atoms[i].z]) < 4));
  assert.ok(settled.some(atom => pocket.some(other => distance(
    [atom.x, atom.y, atom.z], [other.x, other.y, other.z]) < 4.5)));
  const flattened = planarizeSp2Geometry(settled, ligand.bonds);
  assert.ok(flattened.every((atom, i) => distance([atom.x, atom.y, atom.z],
    [settled[i].x, settled[i].y, settled[i].z]) < 0.05));
  assert.equal(send({ type: 'optimizeLigand', id: 906, atoms: settled,
    bonds: ligand.bonds, targetId: null, transforms }).result, null);
});

test('pocket refinement and sp2 projection settle together on the first click (reduced 7AMA case)', () => {
  const ring = standaloneRing('phenyl', [-15.802, -12.761, -16.577], [1, 0, 0], [0, 1, 0]);
  const ligand = fuseRing(ring.atoms, ring.bonds, 0, 1, 'cyclopentyl');
  // Two pocket atoms of the 7AMA fixture: enough to make refinement leave a ~0.01 A sp2 residual.
  const pocket = [[-12.931, -10.680, -16.330, 'O'], [-11.179, -9.263, -16.101, 'N']]
    .map(([x, y, z, element], i) => ({ x, y, z, element, residue: `R${i}`, resName: 'ALA', atomName: `C${i}` }));
  send({ type: 'add', fastOnly: true, group: { id: 915, type: 'protein', atoms: pocket } });
  const transforms = [{ id: 915, matrix: new Matrix4().toArray() }];
  const run = atoms => send({ type: 'optimizeLigand', id: 916, atoms, bonds: ligand.bonds, targetId: null, transforms }).result;
  const first = run(ligand.atoms);
  assert.ok(first && first.before > 0 && first.after === 0);
  const settled = ligand.atoms.map((atom, i) => ({ ...atom,
    x: first.positions[i][0], y: first.positions[i][1], z: first.positions[i][2] }));
  // Already a fixed point of the planarity projection (not merely within the 0.01 A no-op cutoff).
  planarizeSp2Geometry(settled, ligand.bonds).forEach((atom, i) =>
    assert.ok(distance([atom.x, atom.y, atom.z], first.positions[i]) < 1e-4));
  // Clash clearance and bond geometry survive.
  for (const atom of settled) for (const other of pocket)
    assert.ok(distance([atom.x, atom.y, atom.z], [other.x, other.y, other.z]) >=
      vdwRadius(atom.element) + vdwRadius(other.element) - 0.6);
  // Bond lengths stay chemically sensible (aromatic ~1.40, drawn sp3 pulled toward ~1.53, never stretched).
  for (const [a, b] of ligand.bonds)
    assert.ok(distance(first.positions[a], first.positions[b]) > 1.38 &&
      distance(first.positions[a], first.positions[b]) < 1.57);
  assert.equal(run(settled), null);
  assert.equal(run(settled), null);
});

test('Optimize does not let sp2 projection add a pocket clash, and stays idempotent', () => {
  const ring = standaloneRing('phenyl', [0, 0, 0], [1, 0, 0], [0, 1, 0]);
  const atoms = ring.atoms.map(atom => ({ ...atom }));
  atoms[0].z += 0.12; // lifted out of plane; flattening moves it toward the pocket atom below
  const limit = vdwRadius('C') * 2 - 0.6;
  const pocket = [{ x: atoms[0].x, y: atoms[0].y, z: atoms[0].z - (limit + 0.02), element: 'C',
    residue: 'R1', resName: 'ALA', atomName: 'CB' }];
  const flat = planarizeSp2Geometry(atoms, ring.bonds);
  assert.ok(distance([flat[0].x, flat[0].y, flat[0].z], [pocket[0].x, pocket[0].y, pocket[0].z]) < limit);
  send({ type: 'add', fastOnly: true, group: { id: 917, type: 'protein', atoms: pocket } });
  const transforms = [{ id: 917, matrix: new Matrix4().toArray() }];
  let current = atoms;
  const clashes = list => list.filter(atom => distance([atom.x, atom.y, atom.z],
    [pocket[0].x, pocket[0].y, pocket[0].z]) < limit).length;
  let moves = 0;
  for (let click = 0; click < 3; click++) {
    const result = send({ type: 'optimizeLigand', id: 918, atoms: current, bonds: ring.bonds,
      targetId: null, transforms }).result;
    if (!result) continue;
    moves++;
    current = current.map((atom, i) => ({ ...atom, x: result.positions[i][0], y: result.positions[i][1],
      z: result.positions[i][2] }));
    assert.equal(clashes(current), 0);
  }
  // Whatever it does, it must settle on the first click: later clicks are no-ops.
  assert.ok(moves <= 1);
  assert.equal(clashes(current), 0);
});

test('geometry-only Optimize ignores imperceptible follow-up motion', () => {
  const ring = standaloneRing('phenyl', [0, 0, 0], [1, 0, 0], [0, 1, 0]);
  const ligand = fuseRing(ring.atoms, ring.bonds, 0, 1, 'cyclopentyl');
  const first = send({ type: 'optimizeLigand', id: 907,
    atoms: ligand.atoms, bonds: ligand.bonds }).result;
  assert.ok(first);
  const settled = ligand.atoms.map((atom, i) => ({ ...atom,
    x: first.positions[i][0], y: first.positions[i][1], z: first.positions[i][2] }));
  assert.equal(send({ type: 'optimizeLigand', id: 907,
    atoms: settled, bonds: ligand.bonds }).result, null);
});

test('worker places a dragged ethane bond along the requested direction', () => {
  const result = send({ type: 'placeFragment', kind: 'bond', center: [4, 2, 0],
    right: [1, 0, 0], up: [0, 1, 0], preferred: [0, 1, 0] });
  assert.equal(result.result.atoms.length, 2);
  assert.ok(Math.abs(result.result.atoms[0].x - 4) < 1e-5);
  assert.ok(result.result.atoms[1].y > result.result.atoms[0].y);
  const points = result.result.atoms.map(atom => [atom.x, atom.y, atom.z]);
  assert.ok(Math.abs(distance(...points) - 1.54) < 1e-5);
});

test('ligand Optimize flattens a distorted phenyl ring', () => {
  const ring = standaloneRing('phenyl', [0, 0, 0], [1, 0, 0], [0, 1, 0]);
  ring.atoms[2].z += 0.6;
  send({ type: 'add', group: { id: 813, type: 'protein', atoms: [
    { x: 5, y: 0, z: 0, element: 'C', residue: 'A1', atomName: 'CA', resName: 'ALA' }
  ] } });
  const results = [send({ type: 'optimizeLigand', id: 812, atoms: ring.atoms, bonds: ring.bonds }),
    send({ type: 'optimizeLigand', id: 812, atoms: ring.atoms, bonds: ring.bonds,
      transforms: [{ id: 813, matrix: new Matrix4().toArray() }], targetId: 813 })];
  const cross = (a, b) => [a[1] * b[2] - a[2] * b[1],
    a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  const subtract = (a, b) => a.map((value, i) => value - b[i]);
  for (const result of results) {
    const points = result.result.positions;
    const normal = cross(subtract(points[1], points[0]), subtract(points[2], points[0]));
    assert.ok(points.every(point => Math.abs(subtract(point, points[0])
      .reduce((sum, value, i) => sum + value * normal[i], 0) / Math.hypot(...normal)) < 0.01));
  }
});

test('ligand Optimize keeps a carbonyl center planar near a protein', () => {
  send({ type: 'add', group: { id: 816, type: 'protein', atoms: [
    { x: 5, y: 0, z: 0, element: 'C', residue: 'B1', atomName: 'CA', resName: 'ALA' }
  ] } });
  const atoms = [
    { x: 0, y: 0, z: 0, element: 'C' }, { x: 1.25, y: 0, z: 0, element: 'O' },
    { x: -0.7, y: 1.25, z: 0, element: 'C' }, { x: -0.7, y: -1.25, z: 0.55, element: 'C' }
  ];
  const result = send({ type: 'optimizeLigand', id: 815, atoms,
    bonds: [[0, 1, 2], [0, 2, 1], [0, 3, 1]],
    transforms: [{ id: 816, matrix: new Matrix4().toArray() }], targetId: 816 });
  const points = result.result.positions;
  const a = points[1].map((value, i) => value - points[0][i]);
  const b = points[2].map((value, i) => value - points[0][i]);
  const c = points[3].map((value, i) => value - points[0][i]);
  const normal = [a[1] * b[2] - a[2] * b[1],
    a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  assert.ok(Math.abs(c.reduce((sum, value, i) => sum + value * normal[i], 0) /
    Math.hypot(...normal)) < 0.02);
  assert.ok(Math.abs(distance(points[0], points[1]) - 1.32) < 0.1);
});

test('ring tool and Optimize keep a fused aromatic system flat beside a pocket atom', () => {
  const base = standaloneRing('phenyl', [0, 0, 0], [1, 0, 0], [0, 1, 0]);
  send({ type: 'add', group: { id: 817, type: 'protein', atoms: [
    { x: 2.1, y: 1.2, z: 0, element: 'C', residue: 'C1', atomName: 'CA', resName: 'ALA' }
  ] } });
  const transforms = [{ id: 817, matrix: new Matrix4().toArray() }];
  const edited = send({ type: 'addFragment', id: 818, atoms: base.atoms, bonds: base.bonds,
    anchor: 0, fuseBond: [0, 1], fragment: 'phenyl', transforms }).result;
  assert.ok(edited);
  const extended = send({ type: 'addFragment', id: 818, atoms: edited.atoms,
    bonds: edited.bonds, anchor: 6, fuseBond: [6, 7], fragment: 'phenyl', transforms }).result;
  assert.ok(extended);
  const optimized = send({ type: 'optimizeLigand', id: 818, atoms: extended.atoms,
    bonds: extended.bonds, transforms, targetId: 817 }).result;
  const poses = [extended.atoms.map(atom => [atom.x, atom.y, atom.z]),
    optimized?.positions || extended.atoms.map(atom => [atom.x, atom.y, atom.z])];
  for (const [pass, points] of poses.entries()) {
    const a = points[1].map((value, i) => value - points[0][i]);
    const b = points[2].map((value, i) => value - points[0][i]);
    const normal = [a[1] * b[2] - a[2] * b[1],
      a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
    const norm = Math.hypot(...normal);
    assert.ok(points.every(point => Math.abs(point.reduce((sum, value, i) =>
      sum + (value - points[0][i]) * normal[i], 0) / norm) < 0.03));
    assert.ok(extended.bonds.every(([i, j]) =>
      Math.abs(distance(points[i], points[j]) - 1.4) < (pass ? 0.05 : 0.08)));
  }
});

test('polar Ser-Cys contact beats a farther CB-CB contact; disulfides are not clashes', () => {
  const atom = (x, element, residue, atomName, resName) => ({ x, y: 0, z: 0, element, residue, atomName, resName });
  const pair = (a, b) => {
    send({ type: 'add', fastOnly: true, group: { id: 911, type: 'protein', atoms: a } });
    send({ type: 'add', fastOnly: true, group: { id: 912, type: 'protein', atoms: b } });
    return send({ type: 'score', fast: true, transforms: [911, 912].map(id =>
      ({ id, matrix: new Matrix4().toArray() })) }).pairs[0];
  };
  const polar = pair([atom(0, 'C', 'A1', 'CB', 'SER'), atom(0.1, 'O', 'A1', 'OG', 'SER')],
    [atom(3.9, 'C', 'B1', 'CB', 'CYS'), atom(3.3, 'S', 'B1', 'SG', 'CYS')]);
  assert.deepEqual(polar.lines.map(line => line.kind), ['polar']);
  const bonded = pair([atom(0, 'S', 'A1', 'SG', 'CYS')], [atom(2.05, 'S', 'B1', 'SG', 'CYS')]);
  assert.equal(bonded.clashes, 0);
  assert.equal(bonded.contacts, 0);
});

test('protein pair optimization reports progress, converges, and then does nothing', () => {
  const slab = (z, prefix) => Array.from({ length: 150 }, (_, i) =>
    ({ x: (i % 15) * 3.8, y: Math.floor(i / 15) * 3.8, z, element: 'C', residue: `${prefix}${i}`, atomName: 'CA', resName: 'ALA' }));
  send({ type: 'add', fastOnly: true, group: { id: 931, type: 'protein', atoms: slab(0, 'A') } });
  send({ type: 'add', fastOnly: true, group: { id: 932, type: 'protein', atoms: slab(2.6, 'B') } });
  const identity = new Matrix4();
  const transforms = [931, 932].map(id => ({ id, matrix: identity.toArray(), rotation: [0, 0, 0, 1] }));
  const run = () => {
    messages.length = 0;
    self.onmessage({ data: { revision: 7, type: 'optimizePpi', a: 931, b: 932, followers: [], transforms } });
    return [...messages];
  };
  const first = run();
  const done = first.at(-1);
  assert.equal(done.type, 'optimizePpi');
  assert.equal(done.converged, true);
  assert.ok(done.transforms.length > 0);
  for (const message of first.filter(item => item.type === 'optimizePpiProgress'))
    assert.ok(message.fraction >= 0 && message.fraction <= 0.95 && message.revision === 7);
  // Applying the result and optimizing again finds nothing more to do.
  const [moved] = done.transforms;
  const again = [931, 932].map(id => id === 932 ?
    { id, matrix: new Matrix4().compose(new Vector3(...moved.state.position),
      new Quaternion(...moved.state.rotation), new Vector3(1, 1, 1)).toArray(), rotation: moved.state.rotation } :
    { id, matrix: identity.toArray(), rotation: [0, 0, 0, 1] });
  messages.length = 0;
  self.onmessage({ data: { revision: 8, type: 'optimizePpi', a: 931, b: 932, followers: [], transforms: again } });
  assert.equal(messages.at(-1).transforms.length, 0);
});

test('ligand Optimize restores the designated stereoisomer near a protein', () => {
  const atoms = [[0, 0, 0, 'C'], [0.87, 0.87, 0.87, 'C'], [-0.87, -0.87, 0.87, 'C'], [-0.87, 0.87, -0.87, 'C'],
    [0.87, -0.87, -0.87, 'N']].map(([x, y, z, element], i) => ({ x, y, z, element, residue: `L${i}` }));
  const bonds = [[0, 1, 1], [0, 2, 1], [0, 3, 1], [0, 4, 1]];
  const volume = list => {
    const [u, v, w] = [1, 2, 3].map(i => [list[i].x - list[0].x, list[i].y - list[0].y, list[i].z - list[0].z]);
    return u[0] * (v[1] * w[2] - v[2] * w[1]) + u[1] * (v[2] * w[0] - v[0] * w[2]) + u[2] * (v[0] * w[1] - v[1] * w[0]);
  };
  const sign = Math.sign(volume(atoms));
  send({ type: 'add', group: { id: 951, type: 'protein', atoms: [
    { x: 6, y: 0, z: 0, element: 'C', residue: 'A1', atomName: 'CA', resName: 'ALA' }] } });
  const mirrored = atoms.map(atom => ({ ...atom, x: -atom.x }));
  const reply = send({ type: 'optimizeLigand', id: 952, atoms: mirrored, bonds, targetId: null,
    stereo: [[0, 1, 2, 3, sign]], transforms: [] }).result;
  assert.ok(reply, 'inverted centre should be repaired');
  const out = reply.positions.map(([x, y, z]) => ({ x, y, z }));
  assert.equal(Math.sign(volume(out)), sign);
});

test('geometry-only Optimize of a noisy drug-like SDF settles in one click', () => {
  const lines = readFileSync(new URL('./fixtures/noisy-tadalafil.sdf', import.meta.url), 'utf8').split('\n');
  const count = +lines[3].slice(0, 3), bondCount = +lines[3].slice(3, 6);
  let atoms = Array.from({ length: count }, (_, i) => { const line = lines[4 + i]; return {
    x: +line.slice(0, 10), y: +line.slice(10, 20), z: +line.slice(20, 30),
    element: line.slice(31, 34).trim().toUpperCase(), residue: `L${i}` }; });
  const bonds = Array.from({ length: bondCount }, (_, i) => { const line = lines[4 + count + i];
    return [+line.slice(0, 3) - 1, +line.slice(3, 6) - 1, +line.slice(6, 9)]; });
  const first = send({ type: 'optimizeLigand', id: 960, atoms, bonds, targetId: null, relaxInternal: true }).result;
  assert.ok(first, 'noisy input should change');
  atoms = atoms.map((atom, i) => ({ ...atom, x: first.positions[i][0], y: first.positions[i][1], z: first.positions[i][2] }));
  assert.equal(send({ type: 'optimizeLigand', id: 960, atoms, bonds, targetId: null, relaxInternal: true }).result, null);
});

test('ligand Optimize repairs a distorted fullerene cage, in vacuum and next to a protein', () => {
  const { atoms, bonds, environment } = JSON.parse(readFileSync(new URL('./fixtures/5hkn-60c.json', import.meta.url)));
  let seed = 7;
  const random = () => ((seed = (1664525 * seed + 1013904223) >>> 0) / 2 ** 32);
  const gaussian = () => Math.sqrt(-2 * Math.log(random() + 1e-12)) * Math.cos(2 * Math.PI * random());
  const noisy = atoms.map(atom => ({ ...atom, x: atom.x + 0.1 * gaussian(), y: atom.y + 0.1 * gaussian(), z: atom.z + 0.1 * gaussian() }));
  send({ type: 'add', fastOnly: true, group: { id: 985, type: 'protein', atoms: environment } });
  for (const targetId of [null, 985]) {
    const result = send({ type: 'optimizeLigand', id: 986, atoms: noisy, bonds, targetId,
      transforms: [{ id: 985, matrix: new Matrix4().toArray() }] }).result;
    assert.ok(result, 'distorted cage should change');
    const lengths = bonds.map(([a, b]) => distance(result.positions[a], result.positions[b]));
    assert.ok(Math.min(...lengths) > 1.33 && Math.max(...lengths) < 1.50,
      `bonds ${Math.min(...lengths).toFixed(3)}–${Math.max(...lengths).toFixed(3)}`);
    const centre = [0, 1, 2].map(axis => result.positions.reduce((sum, point) => sum + point[axis], 0) / result.positions.length);
    const radii = result.positions.map(point => distance(point, centre));
    const mean = radii.reduce((a, b) => a + b) / radii.length;
    assert.ok(Math.max(...radii.map(r => Math.abs(r - mean))) < 0.12, 'cage should be round again');
  }
});

test('ligand Optimize with a pinned selection keeps it fixed and relaxes the rest', () => {
  const lines = readFileSync(new URL('./fixtures/noisy-tadalafil.sdf', import.meta.url), 'utf8').split('\n');
  const count = +lines[3].slice(0, 3), bondCount = +lines[3].slice(3, 6);
  const heavy = [];
  const atoms = Array.from({ length: count }, (_, i) => { const line = lines[4 + i];
    return { x: +line.slice(0, 10), y: +line.slice(10, 20), z: +line.slice(20, 30), element: line.slice(31, 34).trim() }; });
  atoms.forEach((atom, i) => { if (atom.element !== 'H') heavy.push(i); });
  const index = new Map(heavy.map((old, i) => [old, i]));
  const bonds = Array.from({ length: bondCount }, (_, i) => { const line = lines[4 + count + i];
    return [+line.slice(0, 3) - 1, +line.slice(3, 6) - 1, +line.slice(6, 9)]; })
    .filter(([a, b]) => index.has(a) && index.has(b)).map(([a, b, order]) => [index.get(a), index.get(b), order]);
  const start = heavy.map(i => atoms[i]);
  const moved = start.map((atom, i) => i < 4 ? { ...atom, x: atom.x + 2, y: atom.y - 1 } : atom);
  const reply = send({ type: 'optimizeLigand', id: 960, atoms: moved, bonds, targetId: null, transforms: [],
    fixed: [0, 1, 2, 3] }).result;
  assert.ok(reply);
  for (let i = 0; i < 4; i++) assert.deepEqual(reply.positions[i], [moved[i].x, moved[i].y, moved[i].z]);
  assert.ok(reply.positions.some((point, i) => i >= 4 && Math.hypot(point[0] - moved[i].x, point[1] - moved[i].y,
    point[2] - moved[i].z) > 0.05));
});
