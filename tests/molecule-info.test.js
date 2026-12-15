import { test } from 'node:test';
import assert from 'node:assert/strict';
import { localMoleculeInfo, lookupMolecule, moleculeKey } from '../src/molecule-info.js';
import { standaloneRing } from '../src/ligand-fragments.js';

const ethane = { atoms: [
  { x: 0, y: 0, z: 0, element: 'C' },
  { x: 1.54, y: 0, z: 0, element: 'C' }
], bonds: [[0, 1, 1]] };

test('local molecule details ignore position and retain charge', () => {
  const graph = { atoms: [{ element: 'N', formalCharge: 1 }, { element: 'O' }], bonds: [[0, 1, 1]] };
  assert.deepEqual(localMoleculeInfo(graph), {
    atoms: 2, bonds: 1, heavyAtoms: 2, heteroAtoms: 2, charge: 1,
    composition: 'N×1 O×1', formula: null, molecularWeight: null
  });
  assert.equal(moleculeKey(ethane), moleculeKey({ ...ethane,
    atoms: ethane.atoms.map(atom => ({ ...atom, x: atom.x + 10 })) }));
  assert.notEqual(moleculeKey(ethane), moleculeKey({ ...ethane, bonds: [[0, 1, 2]] }));
});

test('normal-valence drawn molecules have immediate formula and average MW', () => {
  for (const [kind, formula, weight] of [
    ['phenyl', 'C6H6', 78.11], ['pyridine', 'C5H5N', 79.10],
    ['imidazole', 'C3H4N2', 68.08], ['furan', 'C4H4O', 68.08],
    ['cyclohexyl', 'C6H12', 84.16], ['morpholine', 'C4H9NO', 87.12]
  ]) {
    const ring = standaloneRing(kind, [0, 0, 0], [1, 0, 0], [0, 1, 0]);
    const local = localMoleculeInfo(ring, { inferHydrogens: true });
    assert.equal(local.formula, formula, kind);
    assert.ok(Math.abs(local.molecularWeight - weight) < 0.015, kind);
  }
  const local = localMoleculeInfo(ethane, { inferHydrogens: true });
  assert.equal(local.formula, 'C2H6');
  assert.ok(Math.abs(local.molecularWeight - 30.07) < 0.01);
  const bridge = { atoms: Array.from({ length: 7 }, () => ({ element: 'C' })),
    bonds: [...Array.from({ length: 6 }, (_, i) => [i, (i + 1) % 6, 1]),
      [0, 6, 1], [6, 3, 1]] };
  assert.equal(localMoleculeInfo(bridge, { inferHydrogens: true }).formula, 'C7H12');
});

test('local formula and MW are omitted when bond order or valence is uncertain', () => {
  const aromatic = { atoms: [{ element: 'C' }, { element: 'C' }], bonds: [[0, 1, 4]] };
  assert.equal(localMoleculeInfo(aromatic, { inferHydrogens: true }).formula, null);
  const overvalent = { atoms: [{ element: 'O' }, ...Array.from({ length: 3 }, () => ({ element: 'C' }))],
    bonds: [[0, 1, 1], [0, 2, 1], [0, 3, 1]] };
  assert.equal(localMoleculeInfo(overvalent, { inferHydrogens: true }).molecularWeight, null);
});

test('structure lookup sends SDF and returns public properties', async () => {
  const original = globalThis.fetch;
  const calls = [];
  globalThis.fetch = async (url, options = {}) => {
    calls.push([String(url), options]);
    const data = String(url).includes('fastidentity') ? { IdentifierList: { CID: [6324] } } :
      String(url).includes('wikipedia') ? { query: { pages: [{ ns: 0, title: 'Ethane' }] } } :
      { PropertyTable: { Properties: [{ CID: 6324, Title: 'Ethane', MolecularFormula: 'C2H6' }] } };
    return { ok: true, json: async () => data };
  };
  try {
    const result = await lookupMolecule(ethane);
    assert.equal(result.source, 'Structure match');
    assert.equal(result.MolecularFormula, 'C2H6');
    assert.equal(result.wikipedia, 'https://en.wikipedia.org/wiki/Ethane');
    assert.match(calls[0][1].body.get('sdf'), /V2000/);
    assert.equal(calls.length, 3);
  } finally { globalThis.fetch = original; }
});

test('PDB chemical component lookup uses its curated identifier', async () => {
  const original = globalThis.fetch;
  const calls = [];
  globalThis.fetch = async url => {
    calls.push(String(url));
    const data = String(url).includes('chemcomp') ? {
      rcsb_chem_comp_info: { atom_count_heavy: 2, bond_count: 1 },
      rcsb_chem_comp_descriptor: { InChIKey: 'ETHANE-KEY' },
      chem_comp: { name: 'Ethane' }
    } : String(url).includes('wikipedia') ? { query: { pages: [{ missing: true }] } } :
      { PropertyTable: { Properties: [{ CID: 6324, Title: 'Ethane' }] } };
    return { ok: true, json: async () => data };
  };
  try {
    const result = await lookupMolecule(ethane, 'ABC');
    assert.equal(result.source, 'PDB chemical component');
    assert.equal(result.CID, 6324);
    assert.ok(calls.every(url => !url.includes('fastidentity')));
  } finally { globalThis.fetch = original; }
});

test('database and vendor codes are not used as molecule names', async () => {
  const { isReadableName } = await import('../src/molecule-info.js');
  for (const bad of ['CHEMBL1234567', 'SCHEMBL4521', 'BDBM50123456', 'AKOS015912345', 'NSC 12345', 'ZINC000012345678', '', '1234567'])
    assert.equal(isReadableName(bad), false, bad);
  for (const good of ['Ethanol', 'Aspirin', '2-Propanol', '1,2-Dichloroethane', '5-Fluorouracil', 'Acetic acid'])
    assert.equal(isReadableName(good), true, good);
});
