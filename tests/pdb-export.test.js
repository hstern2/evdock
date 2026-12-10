import { test } from 'node:test';
import assert from 'node:assert/strict';
import { scenePdb } from '../src/pdb-export.js';
import { parsePdb } from '../src/pdb.js';

const line = (record, serial, residue, chain, site, element = 'C') =>
  `${record.padEnd(6)}${String(serial).padStart(5)}  ${element}1  ${residue} ${chain}${String(site).padStart(4)}       0.000   0.000   0.000  1.00 20.00          ${element.padStart(2)}`;
const atom = (template, x, y, z, element = 'C') => ({ line: template, x, y, z, element });

test('PDB export keeps visible scene coordinates and separate objects', () => {
  const protein = { type: 'protein', atoms: [atom(line('ATOM', 80, 'ALA', 'A', 10), 12.345, -3.2, 4)] };
  const ligand = { type: 'ligand', atoms: [
    atom(line('HETATM', 80, 'ABC', 'A', 301), 3, 2, 1),
    { ...atom(line('HETATM', 81, 'ABC', 'A', 301, 'O'), 4.3, 2, 1, 'O'), formalCharge: -1 }
  ], bonds: [[0, 1, 2]] };
  const pdb = scenePdb([protein, ligand]);
  const records = pdb.split('\n');
  assert.equal(records.filter(record => record.startsWith('ATOM  ')).length, 1);
  assert.equal(records.filter(record => record.startsWith('HETATM')).length, 2);
  assert.deepEqual(records.filter(record => /^(ATOM  |HETATM)/.test(record))
    .map(record => record.slice(6, 11).trim()), ['1', '2', '3']);
  assert.equal(records[0].slice(30, 54), '  12.345  -3.200   4.000');
  assert.equal(records[0][21], 'A');
  assert.equal(records[2][21], 'B');
  assert.equal(records[3].slice(78, 80), '1-');
  assert.ok(records.includes('CONECT    2    3    3'));
  assert.deepEqual(parsePdb(pdb, 'export').map(group => group.type), ['protein', 'ligand']);
});

test('two ligands with matching source residue IDs remain separate in PDB', () => {
  const source = line('HETATM', 1, 'LIG', 'A', 1);
  const pdb = scenePdb([0, 1].map(x => ({ type: 'ligand', atoms: [atom(source, x * 5, 0, 0)] })));
  assert.equal(parsePdb(pdb, 'export').length, 2);
});
