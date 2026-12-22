import { test } from 'node:test';
import assert from 'node:assert/strict';
import { standaloneRing } from '../src/ligand-fragments.js';
import { vdwRadius } from '../src/elements.js';
import { clashCount, settleRefinement } from '../src/ligand-settle.js';

const ring = standaloneRing('phenyl', [0, 0, 0], [1, 0, 0], [0, 1, 0]);
const limit = vdwRadius('C') * 2 - 0.6;
// Atom 0 sits 0.12 A out of plane; a pocket atom just above it clashes with that pose but not with the flat one.
const lifted = ring.atoms.map(atom => ({ ...atom }));
lifted[0].z += 0.12;
const pocket = [{ x: lifted[0].x, y: lifted[0].y, z: lifted[0].z + limit - 0.02, element: 'C' }];
const positions = atoms => atoms.map(atom => [atom.x, atom.y, atom.z]);

test('settleRefinement reports the clash count of the projected pose when no further refinement is possible', () => {
  assert.equal(clashCount(lifted, pocket), 1);
  const calls = [];
  const refine = pose => {
    calls.push(pose);
    // First call: a refinement that leaves the lifted atom (and its clash) in place. Second call: nothing to improve.
    return calls.length === 1 ? { positions: positions(lifted), before: 3, after: 1 } : null;
  };
  const result = settleRefinement(lifted, ring.bonds, pocket, [], refine);
  assert.equal(calls.length, 2);
  const flat = result.positions.map(([x, y, z]) => ({ x, y, z, element: 'C' }));
  assert.notEqual(result.positions[0][2], lifted[0].z); // the projection was taken
  assert.equal(clashCount(flat, pocket), 0);
  assert.equal(result.after, 0); // not the stale 1 from the unprojected pose
  assert.equal(result.before, 3);
});

test('settleRefinement keeps the refined pose and its count when projection would add a clash', () => {
  const below = [{ ...pocket[0], z: lifted[0].z - limit - 0.02 }];
  const refine = () => ({ positions: positions(lifted), before: 2, after: 0 });
  const result = settleRefinement(lifted, ring.bonds, below, [], refine);
  assert.deepEqual(result.positions, positions(lifted));
  assert.equal(result.after, 0);
});

test('clashCount skips ligand hydrogens and counts metal coordination at 1.75 A', () => {
  const atom = { x: 0, y: 0, z: 0, element: 'N' };
  assert.equal(clashCount([{ ...atom, element: 'H' }], [{ x: 0.5, y: 0, z: 0, element: 'C' }]), 0);
  assert.equal(clashCount([atom], [{ x: 1.7, y: 0, z: 0, element: 'ZN' }]), 1);
  assert.equal(clashCount([atom], [{ x: 2.0, y: 0, z: 0, element: 'ZN' }]), 0);
});
