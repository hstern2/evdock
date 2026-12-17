import { test } from 'node:test';
import assert from 'node:assert/strict';
import { buildTerms, evaluateTerms, relaxMolecule } from '../src/ligand-forcefield.js';

// 2-hydroxy-but-2-enenitrile-like fragment with a stereocenter, a C=C, a nitrile, and an aromatic ring.
function molecule() {
  const atoms = [
    [0, 0, 0, 'C'], [0.87, 0.87, 0.87, 'C'], [2.1, 1.2, 1.0, 'C'], [3.4, 0.6, 1.3, 'C'], [3.5, -0.7, 1.5, 'O'],
    [4.5, 1.5, 1.4, 'C'], [5.4, 2.3, 1.5, 'N'], [-0.87, -0.87, 0.87, 'C'], [-0.87, 0.87, -0.87, 'C'], [0.87, -0.87, -0.87, 'N'],
    [-1.8, -1.9, 0.6, 'C'], [-2.9, -2.0, 1.4, 'C'], [-3.8, -3.0, 1.1, 'C'], [-3.6, -3.9, 0.1, 'C'], [-2.5, -3.8, -0.7, 'C']
  ].map(([x, y, z, element], i) => ({ x, y, z, element, residue: `L${i}` }));
  const bonds = [[0, 1, 1], [1, 2, 2], [2, 3, 1], [3, 4, 1], [3, 5, 1], [5, 6, 3], [0, 7, 1], [0, 8, 1], [0, 9, 1],
    [7, 10, 1], [10, 11, 2], [11, 12, 1], [12, 13, 2], [13, 14, 1], [14, 10, 1]];
  return { atoms, bonds };
}

test('every force-field term has a gradient that matches finite differences', () => {
  const { atoms, bonds } = molecule();
  const terms = buildTerms(atoms, bonds);
  for (const name of ['bonds', 'angles', 'planar', 'chiral', 'torsions', 'linear', 'repulsion'])
    assert.ok(terms[name].length > 0, `no ${name} terms in the test molecule`);
  let seed = 11; const random = () => ((seed = (1664525 * seed + 1013904223) >>> 0) / 2 ** 32) - 0.5;
  const origin = Float64Array.from(atoms.flatMap(atom => [atom.x, atom.y, atom.z]));
  const x = origin.map(value => value + 0.35 * random());
  const gradient = new Float64Array(x.length);
  evaluateTerms(x, gradient, terms, origin);
  for (let k = 0; k < x.length; k++) {
    const h = 1e-6, up = x.slice(), down = x.slice();
    up[k] += h; down[k] -= h;
    const numeric = (evaluateTerms(up, new Float64Array(x.length), terms, origin) -
      evaluateTerms(down, new Float64Array(x.length), terms, origin)) / (2 * h);
    assert.ok(Math.abs(numeric - gradient[k]) < 1e-4 * Math.max(1, Math.abs(numeric)),
      `coordinate ${k}: analytic ${gradient[k]} vs numeric ${numeric}`);
  }
});

test('relaxing a distorted molecule restores ideal bonds and keeps its stereochemistry', () => {
  const { atoms, bonds } = molecule();
  const relaxed = relaxMolecule(atoms, bonds);
  const d = (a, b) => Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z);
  assert.ok(Math.abs(d(relaxed[1], relaxed[2]) - 1.34) < 0.05);
  assert.ok(Math.abs(d(relaxed[5], relaxed[6]) - 1.16) < 0.05);
  const volume = geometry => {
    const [c, a, b, e] = [0, 1, 7, 8].map(i => geometry[i]);
    const u = [a.x - c.x, a.y - c.y, a.z - c.z], v = [b.x - c.x, b.y - c.y, b.z - c.z], w = [e.x - c.x, e.y - c.y, e.z - c.z];
    return u[0] * (v[1] * w[2] - v[2] * w[1]) + u[1] * (v[2] * w[0] - v[0] * w[2]) + u[2] * (v[0] * w[1] - v[1] * w[0]);
  };
  assert.ok(volume(relaxed) * volume(atoms) > 0, 'chirality inverted');
});

test('designated stereo is restored even when the current geometry has the centre inverted', () => {
  const { atoms, bonds } = molecule();
  const volume = geometry => {
    const [c, a, b, e] = [0, 1, 7, 8].map(i => geometry[i]);
    const u = [a.x - c.x, a.y - c.y, a.z - c.z], v = [b.x - c.x, b.y - c.y, b.z - c.z], w = [e.x - c.x, e.y - c.y, e.z - c.z];
    return u[0] * (v[1] * w[2] - v[2] * w[1]) + u[1] * (v[2] * w[0] - v[0] * w[2]) + u[2] * (v[0] * w[1] - v[1] * w[0]);
  };
  const sign = Math.sign(volume(atoms));
  const mirrored = atoms.map(atom => ({ ...atom, x: -atom.x }));
  assert.equal(Math.sign(volume(mirrored)), -sign);
  const kept = relaxMolecule(mirrored, bonds, { stereo: [[0, 1, 7, 8, -sign]] });
  assert.equal(Math.sign(volume(kept)), -sign);
  const restored = relaxMolecule(mirrored, bonds, { stereo: [[0, 1, 7, 8, sign]] });
  assert.equal(Math.sign(volume(restored)), sign, 'designated handedness not restored');
});

test('pinned atoms stay exactly where they are while the rest relaxes around them', () => {
  const { atoms, bonds } = molecule();
  // Rotate and translate the nitrile arm (atoms 5, 6) away from its bonded partner, as a drag would.
  const moved = atoms.map((atom, i) => i === 5 || i === 6 ? { ...atom, x: atom.x + 1.5, y: atom.y + 1.2, z: atom.z - 0.8 } : atom);
  const relaxed = relaxMolecule(moved, bonds, { fixed: [5, 6] });
  for (const i of [5, 6]) for (const axis of ['x', 'y', 'z']) assert.equal(relaxed[i][axis], moved[i][axis]);
  const length = (a, b) => Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z);
  assert.ok(Math.abs(length(relaxed[3], relaxed[5]) - 1.46) < 0.08, `C3-C5 is ${length(relaxed[3], relaxed[5])}`);
  assert.ok(relaxed.some((atom, i) => ![5, 6].includes(i) && length(atom, moved[i]) > 0.2));
});
