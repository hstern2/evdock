import { test } from 'node:test';
import assert from 'node:assert/strict';
import { Matrix4 } from 'three';
import { prepareHbondRoles } from '../src/hbond.js';

let response;
globalThis.self = { postMessage: message => { response = message; } };
await import('../src/analysis.worker.js');
const send = data => self.onmessage({ data });
const atom = (x, element, resName, atomName, y = 0, formalCharge) =>
  ({ x, y, z: 0, element, residue: resName, resName, atomName, formalCharge });
const protein = (...atoms) => ({ type: 'protein', atoms });
const ligand = (chemistryAtoms, chemistryBonds) => ({
  type: 'ligand', chemistryAtoms, chemistryBonds,
  atoms: chemistryAtoms.filter(a => !['H', 'D'].includes(a.element))
});
const identity = new Matrix4().toArray();
const transforms = [1, 2].map(id => ({ id, matrix: identity }));
function pair(a, b) {
  send({ type: 'add', fastOnly: true, group: { ...a, id: 1 } });
  send({ type: 'add', fastOnly: true, group: { ...b, id: 2 } });
  send({ type: 'score', fast: true, transforms });
  return response.pairs[0];
}
const kinds = (a, b) => pair(a, b).lines.map(line => line.kind);
const carbonyl = protein(atom(3, 'O', 'ALA', 'O'));
const backbone = protein(atom(0, 'N', 'ALA', 'N'));
test('protein roles allow hydroxyl O-O while rejecting same-role pairs', () => {
  assert.deepEqual(kinds(backbone, carbonyl), ['hbond']);
  assert.deepEqual(kinds(protein(atom(0, 'O', 'SER', 'OG')), carbonyl), ['hbond']);
  assert.deepEqual(kinds(protein(atom(0, 'O', 'ALA', 'O')), carbonyl), ['polar']);
  assert.deepEqual(kinds(backbone, protein(atom(3, 'N', 'ASN', 'ND2'))), ['polar']);
  assert.deepEqual(kinds(protein(atom(0, 'N', 'PRO', 'N')), carbonyl), ['polar']);
  assert.deepEqual(kinds(protein(atom(0, 'N', 'HIS', 'ND1')), carbonyl), ['polar']);
  assert.deepEqual(kinds(protein(atom(0, 'N', 'UNK', 'N')), carbonyl), ['polar']);
  assert.deepEqual(kinds(backbone, protein(atom(3.6, 'O', 'ALA', 'O'))), ['polar']);
  assert.deepEqual(kinds(protein(atom(0, 'O', 'ASP', 'OD1')), protein(atom(3, 'O', 'GLU', 'OE1'))), ['polar']);
});

function explicitOxygen(resName, atomName, hydrogenName, x, hydrogenX) {
  const oxygen = atom(x, 'O', resName, atomName);
  const hydrogen = atom(hydrogenX, 'H', resName, hydrogenName);
  return { ...protein(oxygen), chemistryAtoms: [oxygen, hydrogen] };
}

test('explicit neutral protein hydroxyls retain both donor and acceptor roles', () => {
  for (const [resName, atomName, hydrogenName] of [
    ['SER', 'OG', 'HG'], ['THR', 'OG1', 'HG1'], ['TYR', 'OH', 'HH']
  ]) {
    const hydroxyl = explicitOxygen(resName, atomName, hydrogenName, 3, 4);
    assert.deepEqual(prepareHbondRoles(hydroxyl), [
      { donor: true, acceptor: true, hydrogens: [1] }
    ], resName);
    assert.deepEqual(kinds(backbone, hydroxyl), ['hbond'], resName);
    assert.deepEqual(kinds(explicitOxygen(resName, atomName, hydrogenName, 0, 1), carbonyl),
      ['hbond'], resName);
  }
});

test('explicit protonated carboxyl oxygen remains donor-only', () => {
  for (const [resName, atomName, hydrogenName] of [
    ['ASP', 'OD1', 'HD1'], ['ASP', 'OD2', 'HD2'],
    ['GLU', 'OE1', 'HE1'], ['GLU', 'OE2', 'HE2'], ['ALA', 'OXT', 'HXT']
  ]) {
    const acid = explicitOxygen(resName, atomName, hydrogenName, 3, 4);
    assert.deepEqual(prepareHbondRoles(acid), [
      { donor: true, acceptor: false, hydrogens: [1] }
    ], atomName);
    assert.deepEqual(kinds(backbone, acid), ['polar'], atomName);
    assert.deepEqual(kinds(explicitOxygen(resName, atomName, hydrogenName, 0, 1), carbonyl),
      ['hbond'], atomName);
  }
});

test('explicit H geometry is evaluated in the transformed frame and after coordinate updates', () => {
  const n = atom(0, 'N', 'ALA', 'N'), h = atom(1, 'H', 'ALA', 'H');
  const a = { ...protein(n), chemistryAtoms: [n, h] };
  assert.deepEqual(kinds(a, carbonyl), ['hbond']);
  const rotated = new Matrix4().makeRotationZ(Math.PI).toArray();
  send({ type: 'score', fast: true, transforms: [{ id: 1, matrix: rotated }, transforms[1]] });
  assert.deepEqual(response.pairs[0].lines.map(line => line.kind), ['polar']);
  send({ type: 'updateAtoms', id: 1, positions: [[0, 0, 0]], chemistryPositions: [[0, 0, 0], [0, 1, 0]] });
  send({ type: 'score', fast: true, transforms });
  assert.deepEqual(response.pairs[0].lines.map(line => line.kind), ['polar']);
  assert.equal(response.pairs[0].clashes, 0);
});

test('trusted ligand graph distinguishes carbonyl, amine, amide and charged nitrogen', () => {
  const o = atom(3, 'O', 'MOL', 'O', 0, 0), c = atom(4.4, 'C', 'MOL', 'C', 0, 0);
  assert.ok(kinds(backbone, ligand([o, c], [[0, 1, 2]])).includes('hbond'));
  const n = atom(3, 'N', 'MOL', 'N', 0, 0);
  assert.ok(kinds(backbone, ligand([n, c], [[0, 1, 1]])).includes('hbond'));
  assert.ok(kinds(backbone, ligand([n, c], [[0, 1, 3]])).includes('hbond'));
  assert.ok(!kinds(backbone, ligand([n, c], [[0, 1, 4]])).includes('hbond'));
  const amide = ligand([n, c, atom(5.5, 'O', 'MOL', 'O2', 0, 0)], [[0, 1, 1], [1, 2, 2]]);
  assert.ok(!kinds(backbone, amide).includes('hbond'));
  assert.ok(kinds(protein(atom(0, 'O', 'ALA', 'O')), amide).includes('hbond'));
  assert.ok(!kinds(backbone, ligand([{ ...n, formalCharge: 1 }, c], [[0, 1, 1]])).includes('hbond'));
  assert.ok(!kinds(backbone, ligand([o, c])).includes('hbond'));
  assert.ok(!kinds(backbone, ligand([n, c], [[0, 1, 0]])).includes('hbond'));
});

test('untyped ligand uses explicit donor H/D only, and rejects a misdirected donor', () => {
  const n = atom(0, 'N', 'MOL', 'N'), c = atom(-1.4, 'C', 'MOL', 'C');
  const d = atom(1, 'D', 'MOL', 'D');
  assert.ok(kinds(ligand([n, c, d]), carbonyl).includes('hbond'));
  assert.ok(!kinds(ligand([n, c, { ...d, x: 0, y: 1 }]), carbonyl).includes('hbond'));
  assert.ok(!kinds(ligand([n, c]), carbonyl).includes('hbond'));
});

test('water convention and unknown oxygen are distinguished; H-bond beats closer carbon contact', () => {
  assert.deepEqual(kinds(carbonyl, ligand([atom(0, 'O', 'MOL', 'O', 0, 0)], [])), ['hbond']);
  // Without bond data a lone oxygen is water-like whatever its name; with bond data it must be neutral and unbonded.
  assert.deepEqual(kinds(carbonyl, ligand([atom(0, 'O', 'MOL', 'O')])), ['hbond']);
  assert.deepEqual(kinds(carbonyl, ligand([atom(0, 'O', 'MOL', 'O', 0, -1)], [])), ['polar']);
  const a = protein(atom(0, 'N', 'ALA', 'N'), atom(0, 'C', 'ALA', 'CA', 5));
  const b = protein(atom(3.4, 'O', 'GLY', 'O'), atom(3, 'C', 'GLY', 'CA', 5));
  const result = pair(a, b);
  assert.deepEqual(result.lines.map(line => [line.kind, line.shown]), [['hbond', true]]);
});

test('histidine nitrogens, aliases, modified-residue backbones keep H-bond roles', () => {
  assert.deepEqual(kinds(protein(atom(3, 'N', 'HIS', 'NE2')), backbone), ['hbond']);
  assert.deepEqual(kinds(protein(atom(3, 'N', 'HID', 'ND1')), backbone), ['hbond']);
  assert.deepEqual(kinds(protein(atom(0, 'N', 'HIS', 'NE2')), carbonyl), ['polar']);
  assert.deepEqual(kinds(protein(atom(0, 'N', 'MSE', 'N')), carbonyl), ['hbond']);
  assert.deepEqual(kinds(protein(atom(3, 'O', 'MSE', 'O')), backbone), ['hbond']);
  assert.deepEqual(kinds(protein(atom(0, 'N', 'MSE', 'NZ')), carbonyl), ['polar']);
  assert.deepEqual(kinds(protein(atom(0, 'N', 'UNK', 'N')), carbonyl), ['polar']);
});
