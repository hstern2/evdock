import { test } from 'node:test';
import assert from 'node:assert/strict';
import { idealBondLength } from '../src/elements.js';
import { addAtomPosition, matchRingBondOrder, canChangeAtom, canCloseRing, canGrow, canSetBondOrder, nextAllowedBondOrder, closeRingGeometry, ligandSdf, removeAtomComponents, removeBondComponents } from '../src/ligand-edit.js';
import { standaloneRing } from '../src/ligand-fragments.js';
import { relaxAddedGeometry } from '../src/ligand-geometry.js';

const atom = (x, y, z, element = 'C') => ({ x, y, z, element });

test('added atom follows bond and angle terms with existing atoms fixed', () => {
  const atoms = [atom(0, 0, 0), atom(1.54, 0, 0)];
  const point = addAtomPosition(atoms, [[0, 1, 1]], 1, 'C');
  const bond = Math.hypot(point[0] - 1.54, point[1], point[2]);
  const angle = Math.acos((point[0] - 1.54) * -1 / bond) * 180 / Math.PI;
  assert.ok(Math.abs(bond - 1.54) < 0.02);
  assert.ok(Math.abs(angle - 109.5) < 1);
  assert.deepEqual(atoms[1], atom(1.54, 0, 0));
});

test('a drawn molecule can grow from its first atom', () => {
  const point = addAtomPosition([atom(0, 0, 0)], [], 0, 'N');
  assert.ok(point.every(Number.isFinite));
  assert.ok(Math.abs(Math.hypot(...point) - 1.48) < 0.03);
  const guided = addAtomPosition([atom(0, 0, 0)], [], 0, 'N', [], 1, [0, 1, 0]);
  assert.ok(guided[1] > 1.4);
  assert.ok(Math.abs(Math.hypot(...guided) - 1.48) < 0.03);
});

test('fixed surroundings steer the new atom away from a crowded direction', () => {
  const atoms = [atom(0, 0, 0), atom(1.54, 0, 0)];
  const point = addAtomPosition(atoms, [[0, 1, 1]], 1, 'C', [atom(2.05, 1.45, 0)]);
  assert.ok(Math.hypot(point[0] - 2.05, point[1] - 1.45, point[2]) > 2.7);
});

test('valence and SDF bond records stay consistent', () => {
  const atoms = [atom(0, 0, 0), atom(1.54, 0, 0)];
  assert.equal(canGrow(atoms, [[0, 1, 1]], 0), true);
  assert.equal(canGrow([atom(0, 0, 0, 'F'), atoms[1]], [[0, 1, 1]], 0), false);
  const sdf = ligandSdf(atoms, [[0, 1, 1]]);
  assert.match(sdf, /  2  1  0  0  0  0            999 V2000/);
  assert.match(sdf, /  1  2  1  0  0  0  0/);
  assert.equal(canGrow([atom(0, 0, 0), atoms[1]], [[0, 1, 4]], 0), true);
  assert.equal(canChangeAtom(atoms, [[0, 1, 1]], 0, 'CL'), true);
  assert.equal(canChangeAtom([atoms[0], atoms[1], atom(0, 1.5, 0)], [[0, 1, 1], [0, 2, 1]], 0, 'CL'), false);
  assert.match(ligandSdf([{ ...atoms[0], formalCharge: -1 }, atoms[1]], [[0, 1, 1]]), /M  CHG  1   1  -1/);
});

test('large PEG molecules use V3000 SDF with all atoms and bonds', () => {
  const atoms = Array.from({ length: 1003 }, (_, i) =>
    ({ ...atom(i * 1.4, 0, 0, i % 3 === 0 ? 'O' : 'C'), formalCharge: i === 0 ? -1 : 0 }));
  const bonds = Array.from({ length: atoms.length - 1 }, (_, i) => [i, i + 1, 1]);
  const sdf = ligandSdf(atoms, bonds);
  assert.match(sdf, /V3000/);
  assert.match(sdf, /M  V30 COUNTS 1003 1002 0 0 0/);
  assert.match(sdf, /M  V30 1003 O 1402\.8000 0\.0000 0\.0000 0/);
  assert.match(sdf, /M  V30 1002 1 1002 1003/);
  assert.match(sdf, /CHG=-1/);
});

test('bond order controls added atom geometry and valence', () => {
  const atoms = [atom(0, 0, 0), atom(1.54, 0, 0)];
  const double = addAtomPosition(atoms, [[0, 1, 1]], 1, 'O', [], 2);
  const triple = addAtomPosition(atoms, [[0, 1, 1]], 1, 'N', [], 3);
  assert.ok(Math.abs(Math.hypot(double[0] - 1.54, double[1], double[2]) - 1.25) < 0.03);
  assert.ok(Math.abs(Math.hypot(triple[0] - 1.54, triple[1], triple[2]) - 1.16) < 0.03);
  assert.ok(Math.abs(triple[1]) < 0.03 && Math.abs(triple[2]) < 0.03);
  assert.equal(canGrow(atoms, [[0, 1, 1]], 1, 2, 'F'), false);
  assert.equal(canGrow(atoms, [[0, 1, 1]], 1, 3, 'N'), true);
  assert.equal(canGrow(atoms, [[0, 1, 2]], 1, 3, 'N'), false);
});

test('bond click can increase order while keeping valid valence and geometry', () => {
  const atoms = [atom(0, 0, 0), atom(1.54, 0, 0)];
  const bonds = [[0, 1, 1]];
  assert.equal(canSetBondOrder(atoms, bonds, 0, 1, 2), true);
  const positions = closeRingGeometry(atoms, bonds, 0, 1, 2, [], true);
  assert.ok(positions);
  assert.ok(Math.abs(Math.hypot(...positions[0].map((v, i) => v - positions[1][i])) - 1.42) < 0.15);
  assert.equal(canSetBondOrder([atom(0, 0, 0, 'O'), atoms[1]], bonds, 0, 1, 3), false);
});

test('bond click skips forbidden orders and wraps to the first valid order', () => {
  const atoms = [atom(0, 0, 0), atom(1.2, 0, 0, 'O'), atom(-1.5, 0, 0)];
  const bonds = [[0, 1, 2], [0, 2, 1]];
  const single = nextAllowedBondOrder(atoms, bonds, 0);
  assert.equal(single.order, 1);
  assert.deepEqual(single.bonds.map(bond => bond[2]), [1, 1]);
  assert.equal(nextAllowedBondOrder(atoms, single.bonds, 0).order, 2);
  assert.equal(nextAllowedBondOrder(atoms, [[0, 1, 1], [0, 2, 1]], 0).order, 2);
  assert.equal(nextAllowedBondOrder(atoms, bonds, 5), null);
});

test('erasing an atom keeps connected pieces and remaps their bonds', () => {
  const graph = { atoms: [atom(0, 0, 0), atom(1.54, 0, 0), atom(2.9, 0, 0)],
    lines: ['a', 'b', 'c'], bonds: [[0, 1, 1], [1, 2, 2]] };
  const pieces = removeAtomComponents(graph, 1);
  assert.deepEqual(pieces.map(piece => piece.lines), [['a'], ['c']]);
  const [trimmed] = removeAtomComponents(graph, 0);
  assert.deepEqual(trimmed.atoms, [graph.atoms[1], graph.atoms[2]]);
  assert.deepEqual(trimmed.lines, ['b', 'c']);
  assert.deepEqual(trimmed.bonds, [[0, 1, 2]]);
  assert.deepEqual(removeAtomComponents({ atoms: [graph.atoms[0]], lines: ['a'], bonds: [] }, 0), []);
  assert.equal(removeAtomComponents(graph, 3), null);
  assert.equal(graph.atoms.length, 3);
});

test('deleting a bond splits a chain or opens a ring', () => {
  const graph = { atoms: [atom(0, 0, 0), atom(1, 0, 0), atom(2, 0, 0)],
    lines: ['a', 'b', 'c'], bonds: [[0, 1, 1], [1, 2, 2]] };
  assert.deepEqual(removeBondComponents(graph, 0, 1).map(part => part.lines), [['b', 'c'], ['a']]);
  assert.deepEqual(removeBondComponents({ ...graph, bonds: [...graph.bonds, [2, 0, 1]] }, 0, 1)[0].bonds,
    [[1, 2, 2], [2, 0, 1]]);
  assert.equal(removeBondComponents(graph, 0, 2), null);
});

test('ring closure joins two nonbonded atoms with a local geometry relaxation', () => {
  const radius = 1.54 / (2 * Math.sin(Math.PI / 5));
  const atoms = Array.from({ length: 5 }, (_, i) => atom(radius * Math.cos(i * 2 * Math.PI / 5),
    radius * Math.sin(i * 2 * Math.PI / 5), i % 2 ? 0.1 : -0.1));
  const bonds = [[0, 1, 1], [1, 2, 1], [2, 3, 1], [3, 4, 1]];
  assert.equal(canCloseRing(atoms, bonds, 0, 4), true);
  assert.equal(canCloseRing(atoms, bonds, 0, 1), false);
  const positions = closeRingGeometry(atoms, bonds, 0, 4);
  assert.equal(positions.length, 5);
  assert.ok(Math.abs(Math.hypot(...positions[0].map((v, i) => v - positions[4][i])) - 1.54) < 0.15);
  assert.deepEqual(atoms[0], atom(radius, 0, -0.1));
});

test('one and two carbon bridges close across cyclohexane', () => {
  const ring = standaloneRing('cyclohexyl', [0, 0, 0], [1, 0, 0], [0, 1, 0]);
  const base = relaxAddedGeometry(ring.atoms, ring.bonds, 0, [],
    { size: 6, aromatic: false, start: 0 });
  for (const [length, preferred] of [[1, [-1, 0, 0]], [2, [-1, 0, 0]], [2, [0, 0, 1]]]) {
    const atoms = [...base], bonds = [...ring.bonds];
    let anchor = 0;
    for (let i = 0; i < length; i++) {
      const [x, y, z] = addAtomPosition(atoms, bonds, anchor, 'C', [], 1, preferred);
      atoms.push({ x, y, z, element: 'C' });
      bonds.push([anchor, atoms.length - 1, 1]);
      anchor = atoms.length - 1;
    }
    const positions = closeRingGeometry(atoms, bonds, anchor, 3);
    assert.ok(positions, `${length} carbon bridge should close from ${preferred}`);
    assert.ok(Math.abs(Math.hypot(...positions[anchor].map((value, axis) =>
      value - positions[3][axis])) - 1.54) < 0.15);
  }
});

test('a requested ring bond order rearranges neighboring double bonds', () => {
  const atoms = Array.from({ length: 6 }, (_, i) => atom(Math.cos(i), Math.sin(i), 0));
  const bonds = Array.from({ length: 6 }, (_, i) => [i, (i + 1) % 6, i % 2 ? 1 : 2]);
  const shifted = matchRingBondOrder(atoms, bonds, 1, 2);
  assert.deepEqual(shifted.map(bond => bond[2]), [1, 2, 1, 2, 1, 2]);
  assert.deepEqual(matchRingBondOrder(atoms, shifted, 1, 1), bonds);
  assert.equal(matchRingBondOrder(atoms, bonds.map(([a, b]) => [a, b, 1]), 1, 2), null);
  assert.deepEqual(matchRingBondOrder([...atoms, atom(3, 0, 0)], [...bonds, [0, 6, 1]], 1, 2).at(-1), [0, 6, 1]);
});

test('heteroaromatic and fused rings respect ring chemistry', () => {
  const pyridine = Array.from({ length: 6 }, (_, i) => atom(Math.cos(i), Math.sin(i), 0, i === 3 ? 'N' : 'C'));
  const benzene = Array.from({ length: 6 }, (_, i) => [i, (i + 1) % 6, i % 2 ? 1 : 2]);
  assert.ok(matchRingBondOrder(pyridine, benzene, 1, 2));
  const furan = [atom(0, 0, 0), atom(1, 0, 0), atom(1.5, 1, 0), atom(0.5, 1.6, 0, 'O'), atom(-0.5, 1, 0)];
  assert.equal(matchRingBondOrder(furan, [[0, 1, 1], [1, 2, 2], [2, 3, 1], [3, 4, 1], [4, 0, 2]], 0, 2), null);
  const fused = Array.from({ length: 10 }, (_, i) => atom(i, 0, 0));
  const edges = [[0, 1], [1, 2], [2, 3], [3, 4], [4, 5], [5, 0],
    [5, 6], [6, 7], [7, 8], [8, 9], [9, 4]];
  const doubled = new Set([0, 2, 4, 7, 9]);
  const bonds = edges.map(([a, b], i) => [a, b, doubled.has(i) ? 2 : 1]);
  const shifted = matchRingBondOrder(fused, bonds, 1, 2);
  assert.ok(shifted);
  assert.equal(shifted.filter(([, , order]) => order === 2).length, 5);
  assert.ok(fused.every((_, i) => shifted.filter(([a, b, order]) => order === 2 && (a === i || b === i)).length === 1));
  const partlySaturated = edges.map(([a, b], i) => [a, b, i < 6 ? benzene[i][2] : 1]);
  const shiftedPart = matchRingBondOrder(fused, partlySaturated, 1, 2);
  assert.ok(shiftedPart);
  assert.ok(shiftedPart.slice(6).every(([, , order]) => order === 1));
});

test('bond click in a saturated ring changes each clicked bond, adjacent or not', () => {
  const atoms = Array.from({ length: 6 }, () => ({ element: 'C' }));
  let bonds = [[0, 1, 1], [1, 2, 1], [2, 3, 1], [3, 4, 1], [4, 5, 1], [5, 0, 1]];
  for (const edge of [0, 3]) {
    const next = nextAllowedBondOrder(atoms, bonds, edge);
    assert.equal(next.order, 2);
    assert.equal(next.bonds[edge][2], 2);
    bonds = next.bonds;
  }
  assert.deepEqual(bonds.map(bond => bond[2]), [2, 1, 1, 2, 1, 1]);
});

test('ring bonds cannot become triple or cumulated; chain bonds still can', () => {
  const ring = Array.from({ length: 6 }, () => ({ element: 'C' }));
  let bonds = [[0, 1, 2], [1, 2, 1], [2, 3, 1], [3, 4, 1], [4, 5, 1], [5, 0, 1]];
  assert.equal(canSetBondOrder(ring, bonds, 1, 2, 2), false);
  assert.equal(canSetBondOrder(ring, bonds, 3, 4, 3), false);
  assert.equal(canSetBondOrder(ring, bonds, 3, 4, 2), true);
  const chain = Array.from({ length: 3 }, () => ({ element: 'C' }));
  assert.equal(canSetBondOrder(chain, [[0, 1, 2], [1, 2, 1]], 1, 2, 2), true);
  assert.equal(canSetBondOrder(chain, [[0, 1, 1], [1, 2, 1]], 0, 1, 3), true);
});

test('hypervalent sulfur accepts more bonds and aromatic heteroatom bonds are shorter than C-C', () => {
  const sulfone = [{ element: 'S' }, { element: 'C' }, { element: 'C' }, { element: 'O' }, { element: 'O' }];
  const bonds = [[0, 1, 1], [0, 2, 1], [0, 3, 1]];
  assert.equal(canGrow(sulfone, bonds, 0, 2, 'O'), true);
  assert.equal(canSetBondOrder(sulfone, bonds, 0, 3, 2), true);
  assert.equal(canGrow(sulfone, [[0, 1, 1], [0, 2, 1]], 0, 5, 'C'), false);
  assert.ok(idealBondLength('C', 'S', 4, true) > 1.65 && idealBondLength('C', 'N', 4, true) < 1.4);
  assert.equal(idealBondLength('C', 'C', 4, true), 1.4);
});

test('cycling S-O bonds on a drawn sulfone keeps both oxygens apart', () => {
  let atoms = [{ element: 'C', x: 0, y: 0, z: 0 }, { element: 'S', x: 1.81, y: 0, z: 0 }];
  let bonds = [[0, 1, 1]];
  for (const element of ['C', 'O', 'O']) {
    const point = addAtomPosition(atoms, bonds, 1, element, [], 1);
    atoms = [...atoms, { element, x: point[0], y: point[1], z: point[2] }];
    bonds = [...bonds, [1, atoms.length - 1, 1]];
  }
  for (const edge of [2, 3]) {
    const next = nextAllowedBondOrder(atoms, bonds, edge);
    assert.equal(next.order, 2);
    const moved = closeRingGeometry(atoms, bonds, bonds[edge][0], bonds[edge][1], next.order, [], true);
    const relaxed = relaxAddedGeometry(atoms.map((atom, i) => ({ ...atom, x: moved[i][0], y: moved[i][1], z: moved[i][2] })),
      next.bonds, atoms.length, [], { editedAtoms: [bonds[edge][0], bonds[edge][1]] });
    const gap = (i, j) => Math.hypot(relaxed[i].x - relaxed[j].x, relaxed[i].y - relaxed[j].y, relaxed[i].z - relaxed[j].z);
    assert.ok(gap(3, 4) > 2.2, `O-O ${gap(3, 4).toFixed(2)} Å after cycling bond ${edge}`);
    atoms = relaxed; bonds = next.bonds;
  }
});

test('removing several atoms at once leaves the connected pieces', async () => {
  const { removeAtomsComponents } = await import('../src/ligand-edit.js');
  const graph = { atoms: Array.from({ length: 6 }, () => ({ element: 'C' })), lines: ['a', 'b', 'c', 'd', 'e', 'f'],
    bonds: [[0, 1, 1], [1, 2, 1], [2, 3, 1], [3, 4, 1], [4, 5, 1]] };
  const parts = removeAtomsComponents(graph, new Set([2, 5]));
  assert.deepEqual(parts.map(part => part.lines), [['a', 'b'], ['d', 'e']]);
  assert.deepEqual(parts[0].bonds, [[0, 1, 1]]);
  assert.deepEqual(removeAtomsComponents(graph, [0, 1, 2, 3, 4, 5]), []);
  assert.equal(removeAtomsComponents(graph, []), null);
});
