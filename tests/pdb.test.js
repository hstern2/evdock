import { test } from 'node:test';
import assert from 'node:assert/strict';
import { parsePdb } from '../src/pdb.js';

test('PDB ligands retain residue and site identifiers for display', () => {
  const atom = (record, serial, residue, chain, site) =>
    `${record.padEnd(6)}${String(serial).padStart(5)}  C1  ${residue} ${chain}${String(site).padStart(4)}      12.000  13.000  14.000  1.00 20.00           C`;
  const groups = parsePdb([
    atom('ATOM', 1, 'ALA', 'A', 10),
    atom('HETATM', 2, 'ABC', 'A', 301),
    atom('HETATM', 3, 'ABC', 'B', 302),
    atom('HETATM', 4, 'HOH', 'A', 401)
  ].join('\n'), '7AMA');
  assert.deepEqual(groups.map(group => [group.type, group.name]), [
    ['protein', 'Chain A'], ['ligand', 'ABC A301'], ['ligand', 'ABC B302']
  ]);
  assert.ok(groups.every(group => group.sourceName === '7AMA'));
});

test('malformed or partial ATOM lines are skipped and elements are inferred from names', () => {
  const atom = (name, residue, altloc = ' ', x = '12.000', tail = '') =>
    `HETATM    1 ${name}${altloc}${residue} A 301    ${x.padStart(8)}  13.000  14.000  1.00 20.00${tail}`;
  const groups = parsePdb([
    atom('CL1 ', 'ABC'), atom('C2  ', 'ABC', ' ', ''), 'HETATM    3  C3  ABC', atom('O4  ', 'ABC', 'B'),
    atom('N5  ', 'ABC', 'B'), atom('N5  ', 'ABC', 'A')
  ].join('\n'), 'X');
  assert.equal(groups.length, 1);
  assert.deepEqual(groups[0].atoms.map(item => item.element), ['CL', 'O', 'N']);
});
