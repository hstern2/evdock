import { test } from 'node:test';
import assert from 'node:assert/strict';
import { buildFragment, standaloneRing } from '../src/ligand-fragments.js';

const carbon = { x: 0, y: 0, z: 0, element: 'C' };
const length = (a, b) => Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z);

test('common groups attach with the expected atoms and bonds', () => {
  const expected = { oh: [2, 1], nh2: [2, 1], carbonyl: [2, 1], cooh: [4, 3],
    phenyl: [7, 7], cyclohexyl: [7, 7], pyridine: [7, 7], pyrimidine: [7, 7],
    imidazole: [6, 6], furan: [6, 6] };
  for (const [kind, counts] of Object.entries(expected)) {
    const result = buildFragment([carbon], [], 0, kind, [], [1, 0, 0]);
    assert.deepEqual([result.atoms.length, result.bonds.length], counts, kind);
    assert.deepEqual(result.atoms[0], carbon);
    assert.ok(result.atoms.every(atom => [atom.x, atom.y, atom.z].every(Number.isFinite)));
  }
  assert.equal(buildFragment([{ ...carbon, element: 'F' }, { ...carbon, x: 1.4 }],
    [[0, 1, 1]], 0, 'phenyl'), null);
});

test('heteroaromatic ring templates have normal valence and closed geometry', () => {
  for (const kind of ['pyridine', 'pyrimidine', 'imidazole', 'furan']) {
    const { atoms, bonds } = buildFragment([carbon], [], 0, kind, [], [1, 0, 0]);
    const used = atoms.map(() => 0);
    for (const [a, b, order] of bonds) { used[a] += order; used[b] += order; }
    assert.ok(atoms.every((atom, i) => used[i] <= ({ C: 4, N: 3, O: 2 })[atom.element]), kind);
    assert.ok(bonds.slice(1).every(([a, b]) => Math.abs(length(atoms[a], atoms[b]) - 1.4) < 0.03), kind);
    assert.equal(bonds.filter(([, , order]) => order === 2).length, kind === 'pyridine' || kind === 'pyrimidine' ? 3 : 2);
  }
});

test('a ring template can start a molecule on the canvas', () => {
  const ring = standaloneRing('pyridine', [0, 0, 0], [1, 0, 0], [0, 1, 0]);
  assert.equal(ring.atoms.length, 6);
  assert.equal(ring.bonds.length, 6);
  assert.equal(ring.atoms.filter(atom => atom.element === 'N').length, 1);
  assert.ok(ring.bonds.every(([a, b]) => Math.abs(length(ring.atoms[a], ring.atoms[b]) - 1.4) < 0.03));
});

test('six membered ring templates have bonded geometry and expected orders', () => {
  for (const kind of ['phenyl', 'cyclohexyl']) {
    const { atoms, bonds } = buildFragment([carbon], [], 0, kind, [], [1, 0, 0]);
    assert.ok(bonds.every(([a, b]) => Math.abs(length(atoms[a], atoms[b]) -
      (a === 0 ? 1.54 : kind === 'phenyl' ? 1.4 : 1.54)) < 0.03));
    assert.equal(bonds.filter(([, , order]) => order === 2).length, kind === 'phenyl' ? 3 : 0);
  }
});
