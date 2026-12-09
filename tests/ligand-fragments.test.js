import { test } from 'node:test';
import assert from 'node:assert/strict';
import { buildFragment, fuseRing, pegFragment, pegUnitsForDistance, standaloneBond, standaloneFragment, standaloneRing } from '../src/ligand-fragments.js';
import { matchRingBondOrder } from '../src/ligand-edit.js';

const carbon = { x: 0, y: 0, z: 0, element: 'C' };
const length = (a, b) => Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z);

test('common groups attach with the expected atoms and bonds', () => {
  const expected = { cooh: [4, 3], methoxy: [3, 2], acetyl: [4, 3], amide: [4, 3], cf3: [5, 4],
    phenyl: [7, 7], cyclohexyl: [7, 7], pyridine: [7, 7], pyrimidine: [7, 7],
    imidazole: [6, 6], furan: [6, 6], thiophene: [6, 6], cyclopentyl: [6, 6],
    piperidine: [7, 7], morpholine: [7, 7] };
  for (const [kind, counts] of Object.entries(expected)) {
    const result = buildFragment([carbon], [], 0, kind, [], [1, 0, 0]);
    assert.deepEqual([result.atoms.length, result.bonds.length], counts, kind);
    assert.deepEqual(result.atoms[0], carbon);
    assert.ok(result.atoms.every(atom => [atom.x, atom.y, atom.z].every(Number.isFinite)));
  }
  assert.equal(buildFragment([{ ...carbon, element: 'F' }, { ...carbon, x: 1.4 }],
    [[0, 1, 1]], 0, 'phenyl'), null);
});

test('PEG drag grows ethylene glycol units with a terminal oxygen', () => {
  for (const repeats of [1, 3, 6, 8]) {
    const result = buildFragment([carbon], [], 0, 'peg', [], [1, 0, 0], false, repeats);
    assert.ok(result);
    assert.equal(result.atoms.length, 2 + 3 * repeats);
    assert.equal(result.bonds.length, result.atoms.length - 1);
    assert.equal(result.atoms.at(-1).element, 'O');
    assert.deepEqual(result.atoms.slice(1).map(atom => atom.element),
      ['O', ...Array.from({ length: repeats }, () => ['C', 'C', 'O']).flat()]);
    assert.ok(result.bonds.every(([a, b, order]) => b === a + 1 && order === 1));
  }
  const oxygen = buildFragment([{ ...carbon, element: 'O' }], [], 0, 'peg', [], [1, 0, 0]);
  assert.deepEqual(oxygen.atoms.map(atom => atom.element), ['O', 'C', 'C', 'O']);
  assert.equal(pegUnitsForDistance(3.5), 1);
  assert.equal(pegUnitsForDistance(10.5), 3);
  assert.equal(pegUnitsForDistance(28), 8);
  assert.equal(pegUnitsForDistance(100), 29);
  const standalone = standaloneFragment('peg', [4, 2, 0], [1, 0, 0], [0, 1, 0], [], null, 2);
  assert.equal(standalone.atoms.length, 7);
  assert.deepEqual([standalone.atoms[0].x, standalone.atoms[0].y, standalone.atoms[0].z], [4, 2, 0]);
  assert.equal(buildFragment([carbon, ...[1, 2, 3, 4].map(x => ({ ...carbon, x }))],
    [[0, 1, 1], [0, 2, 1], [0, 3, 1], [0, 4, 1]], 0, 'peg'), null);
});

test('PEG follows a curved path and can bridge two atoms', () => {
  const path = [[0, 0, 0], [5, 0, 0], [5, 5, 0]];
  const long = pegFragment([{ ...carbon, element: 'O' }], [], 0,
    [1, 0, 0], 10, [0, 1, 0], [[0, 0, 0], [35, 0, 0]]);
  assert.equal(long.atoms.length, 31);
  const bend = pegFragment([{ ...carbon, element: 'O' }], [], 0,
    [1, 0, 0], 3, [0, 1, 0], path);
  assert.ok(bend.atoms.some(atom => atom.x > 4 && atom.y > 2));
  const bridge = pegFragment([{ ...carbon, element: 'O' },
    { ...carbon, x: 5, y: 5, element: 'O' }], [], 0,
  [1, 0, 0], 3, [0, 1, 0], path, 1);
  assert.ok(bridge);
  assert.deepEqual(bridge.bonds.at(-1), [bridge.atoms.length - 1, 1, 1]);
  assert.equal(bridge.atoms.at(-1).element, 'C');
});

test('PEG preview stays zigzag in the requested view plane', () => {
  const result = pegFragment([{ ...carbon, element: 'O' }], [], 0, [1, 0, 0], 3, [0, 1, 0]);
  const steps = result.atoms.slice(1).map((atom, i) => atom.y - result.atoms[i].y);
  assert.ok(steps.every(step => Math.abs(step) > 0.3));
  assert.ok(steps.every((step, i) => i === 0 || step * steps[i - 1] < 0));
  assert.ok(result.atoms.every(atom => Math.abs(atom.z) < 1e-8));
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

test('atom and group tools place standalone structures at the canvas point', () => {
  const center = [4, 2, 0], right = [1, 0, 0], up = [0, 1, 0];
  const nitrogen = standaloneFragment('N', center, right, up);
  assert.deepEqual(nitrogen, { atoms: [{ x: 4, y: 2, z: 0, element: 'N' }], bonds: [] });
  const cf3 = standaloneFragment('cf3', center, right, up);
  assert.equal(cf3.atoms.length, 4);
  assert.equal(cf3.bonds.length, 3);
  assert.deepEqual([cf3.atoms[0].x, cf3.atoms[0].y, cf3.atoms[0].z], center);
});

test('bond tool places ethane centered at the canvas point', () => {
  const center = [4, 2, 0], right = [1, 0, 0], up = [0, 1, 0];
  const result = standaloneFragment('bond', center, right, up);
  assert.deepEqual(result.bonds, [[0, 1, 1]]);
  assert.ok(Math.abs(length(result.atoms[0], result.atoms[1]) - 1.54) < 1e-6);
  assert.ok(Math.abs((result.atoms[0].x + result.atoms[1].x) / 2 - 4) < 1e-6);
  assert.deepEqual(standaloneBond(center, right, up), result);
});

test('dragging the bond tool starts ethane at the pointer and follows the drag', () => {
  const result = standaloneFragment('bond', [4, 2, 0], [1, 0, 0], [0, 1, 0], [], [0, 1, 0]);
  assert.deepEqual(result.atoms[0], { x: 4, y: 2, z: 0, element: 'C' });
  assert.deepEqual(result.atoms[1], { x: 4, y: 3.54, z: 0, element: 'C' });
  assert.deepEqual(result.bonds, [[0, 1, 1]]);
});

test('new ring templates close with valid heteroatom valence', () => {
  for (const kind of ['thiophene', 'cyclopentyl', 'piperidine', 'morpholine']) {
    const ring = standaloneRing(kind, [0, 0, 0], [1, 0, 0], [0, 1, 0]);
    const valence = { C: 4, N: 3, O: 2, S: 2 };
    const used = ring.atoms.map(() => 0);
    for (const [a, b, order] of ring.bonds) {
      used[a] += order; used[b] += order;
      assert.ok(length(ring.atoms[a], ring.atoms[b]) > 1.35);
      assert.ok(length(ring.atoms[a], ring.atoms[b]) < 1.6);
    }
    assert.ok(ring.atoms.every((atom, i) => used[i] <= valence[atom.element]), kind);
  }
});

test('typed groups expand the hovered atom with valid bonds', () => {
  const expected = { cooh: [3, 2], methoxy: [2, 1], acetyl: [3, 2], amide: [3, 2], cf3: [4, 3] };
  for (const [kind, counts] of Object.entries(expected)) {
    const result = buildFragment([carbon], [], 0, kind, [], null, true);
    assert.ok(result, kind);
    assert.deepEqual([result.atoms.length, result.bonds.length], counts, kind);
    assert.ok(length(result.atoms[0], carbon) < 1e-6, kind);
    assert.ok(result.bonds.every(([a, b]) => a >= 0 && b >= 0 && a < result.atoms.length &&
      b < result.atoms.length), kind);
  }
  const attached = buildFragment([carbon, { ...carbon, x: 1.54 }], [[0, 1, 1]], 0, 'cf3', [], null, true);
  assert.equal(attached.atoms.length, 5);
  assert.equal(attached.bonds.length, 4);
  assert.equal(buildFragment([carbon, ...[1, 2, 3, 4].map(i => ({ ...carbon, x: i }))],
    [[0, 1, 1], [0, 2, 1], [0, 3, 1], [0, 4, 1]], 0, 'cf3', [], null, true), null);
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
