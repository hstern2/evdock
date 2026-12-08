import { test } from 'node:test';
import assert from 'node:assert/strict';
import { standaloneRing } from '../src/ligand-fragments.js';
import { relaxAddedGeometry } from '../src/ligand-geometry.js';
import { addAtomPosition } from '../src/ligand-edit.js';
import { Matrix4 } from 'three';

const messages = [];
globalThis.self = { postMessage: message => messages.push(message) };
await import('../src/analysis.worker.js');

const send = message => {
  messages.length = 0;
  self.onmessage({ data: { revision: 1, id: 1, transforms: [], ...message } });
  return messages.at(-1);
};
const distance = (a, b) => Math.hypot(...a.map((value, axis) => value - b[axis]));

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

test('a lone cyclohexane has no interface contacts or clashes', () => {
  const ring = standaloneRing('cyclohexyl', [0, 0, 0], [1, 0, 0], [0, 1, 0]);
  send({ type: 'add', group: { id: 501, type: 'ligand', atoms: ring.atoms.map((atom, i) =>
    ({ ...atom, residue: 'CYC1', atomName: `C${i + 1}`, resName: 'CYC' })) } });
  const result = send({ type: 'score', fast: true,
    transforms: [{ id: 501, matrix: new Matrix4().toArray() }] });
  assert.deepEqual(result.pairs, []);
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
