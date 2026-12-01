import { test } from 'node:test';
import assert from 'node:assert/strict';
import { buildFragment } from '../src/ligand-fragments.js';

const carbon = { x: 0, y: 0, z: 0, element: 'C' };
const length = (a, b) => Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z);

test('common groups attach with the expected atoms and bonds', () => {
  const expected = { oh: [2, 1], nh2: [2, 1], carbonyl: [2, 1], cooh: [4, 3],
    phenyl: [7, 7], cyclohexyl: [7, 7] };
  for (const [kind, counts] of Object.entries(expected)) {
    const result = buildFragment([carbon], [], 0, kind, [], [1, 0, 0]);
    assert.deepEqual([result.atoms.length, result.bonds.length], counts, kind);
    assert.deepEqual(result.atoms[0], carbon);
    assert.ok(result.atoms.every(atom => [atom.x, atom.y, atom.z].every(Number.isFinite)));
  }
  assert.equal(buildFragment([{ ...carbon, element: 'F' }, { ...carbon, x: 1.4 }],
    [[0, 1, 1]], 0, 'phenyl'), null);
});

test('six membered ring templates have bonded geometry and expected orders', () => {
  for (const kind of ['phenyl', 'cyclohexyl']) {
    const { atoms, bonds } = buildFragment([carbon], [], 0, kind, [], [1, 0, 0]);
    assert.ok(bonds.every(([a, b]) => Math.abs(length(atoms[a], atoms[b]) -
      (a === 0 ? 1.54 : kind === 'phenyl' ? 1.4 : 1.54)) < 0.03));
    assert.equal(bonds.filter(([, , order]) => order === 2).length, kind === 'phenyl' ? 3 : 0);
  }
});
