import { test } from 'node:test';
import assert from 'node:assert/strict';
import { buildFragment, fuseRing, standaloneGroup, standaloneRing } from '../src/ligand-fragments.js';
import { matchRingBondOrder } from '../src/ligand-edit.js';

const carbon = { x: 0, y: 0, z: 0, element: 'C' };
const length = (a, b) => Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z);

test('common groups attach with the expected atoms and bonds', () => {
  const expected = { cooh: [4, 3], methoxy: [3, 2], acetyl: [4, 3], amide: [4, 3], cf3: [5, 4],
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

test('functional group buttons place hydrogen-capped molecules on empty canvas', () => {
  const expected = { cooh: [3, 2], methoxy: [2, 1], acetyl: [3, 2], amide: [3, 2], cf3: [4, 3] };
  for (const [kind, counts] of Object.entries(expected)) {
    const result = standaloneGroup(kind, [4, 2, 0], [1, 0, 0]);
    assert.ok(result, kind);
    assert.deepEqual([result.atoms.length, result.bonds.length], counts, kind);
    assert.ok(length(result.atoms[0], { x: 4, y: 2, z: 0 }) < 1e-6, kind);
    assert.ok(result.bonds.every(([a, b]) => a >= 0 && b >= 0 && a < result.atoms.length &&
      b < result.atoms.length), kind);
  }
});

test('six membered ring templates have bonded geometry and expected orders', () => {
  for (const kind of ['phenyl', 'cyclohexyl']) {
    const { atoms, bonds } = buildFragment([carbon], [], 0, kind, [], [1, 0, 0]);
    assert.ok(bonds.every(([a, b]) => Math.abs(length(atoms[a], atoms[b]) -
      (a === 0 ? 1.54 : kind === 'phenyl' ? 1.4 : 1.54)) < 0.03));
    assert.equal(bonds.filter(([, , order]) => order === 2).length, kind === 'phenyl' ? 3 : 0);
  }
});

test('fusing a phenyl ring shares the clicked bond and preserves the original ring', () => {
  const benzene = standaloneRing('phenyl', [0, 0, 0], [1, 0, 0], [0, 1, 0]);
  const fused = fuseRing(benzene.atoms, benzene.bonds, 0, 1, 'phenyl');
  assert.ok(fused);
  assert.equal(fused.atoms.length, 10);
  assert.equal(fused.bonds.length, 11);
  assert.equal(fused.bonds.filter(([, , order]) => order === 2).length, 5);
  assert.deepEqual(fused.atoms.slice(0, 6), benzene.atoms);
  assert.deepEqual(fused.bonds.slice(0, 6), benzene.bonds);
  const used = fused.atoms.map(() => 0);
  for (const [a, b, order] of fused.bonds) { used[a] += order; used[b] += order; }
  assert.ok(used.every((value, i) => value <= (fused.atoms[i].element === 'O' ? 2 :
    fused.atoms[i].element === 'N' ? 3 : 4)));
  assert.ok(fused.bonds.slice(6).every(([a, b]) => Math.abs(length(fused.atoms[a], fused.atoms[b]) - 1.4) < 0.02));
  const oldCenter = benzene.atoms.reduce((sum, atom) => sum + atom.y, 0) / 6;
  const newCenter = fused.atoms.slice(6).reduce((sum, atom) => sum + atom.y, 0) / 4;
  assert.ok(Math.abs(newCenter - oldCenter) > 1);
  assert.ok(matchRingBondOrder(fused.atoms, fused.bonds, 0, 2));
});

test('heteroaromatic templates fuse only with valid bonds and valence', () => {
  const benzene = standaloneRing('phenyl', [0, 0, 0], [1, 0, 0], [0, 1, 0]);
  const ringSize = { pyridine: 6, pyrimidine: 6, imidazole: 5, furan: 5, cyclohexyl: 6 };
  for (const kind of ['pyridine', 'pyrimidine', 'imidazole', 'furan', 'cyclohexyl']) {
    const result = fuseRing(benzene.atoms, benzene.bonds, 0, 1, kind);
    assert.ok(result, kind);
    assert.equal(result.atoms.length, 6 + ringSize[kind] - 2, kind);
    assert.equal(result.bonds.length, 6 + ringSize[kind] - 1, kind);
  }
  assert.equal(fuseRing(benzene.atoms, benzene.bonds, 0, 3, 'phenyl'), null);
  const naphthalene = fuseRing(benzene.atoms, benzene.bonds, 0, 1, 'phenyl');
  assert.equal(fuseRing(naphthalene.atoms, naphthalene.bonds, 0, 1, 'phenyl'), null);
});
