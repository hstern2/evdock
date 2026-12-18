import { test } from 'node:test';
import assert from 'node:assert/strict';
import { winnowLines } from '../src/contact-winnow.js';

const line = (aResidue, bResidue, kind, d2, extra = {}) => ({ aResidue, bResidue, kind, d2, ...extra });

test('a residue keeps only its strongest contact; a line survives if either end wants it', () => {
  const lines = winnowLines([
    line('A1', 'B1', 'hbond', 9), line('A1', 'B2', 'hbond', 11),   // A1's best is B1; B2's only line is the second
    line('A2', 'B1', 'hbond', 12)                                    // B1 has a closer one, but A2 has nothing else
  ]);
  assert.deepEqual(lines.map(item => item.shown), [true, true, true]);
  const extra = winnowLines([line('A1', 'B1', 'hbond', 9), line('A1', 'B2', 'hbond', 11), line('A2', 'B1', 'hbond', 12),
    line('A2', 'B2', 'hbond', 13)]);
  assert.deepEqual(extra.map(item => item.shown), [true, true, true, false]);
});

test('hydrophobic lines are dropped where either end has a specific interaction', () => {
  const lines = winnowLines([line('A1', 'B1', 'hbond', 9), line('A1', 'B2', 'hydrophobic', 12),
    line('A3', 'B3', 'hydrophobic', 14)]);
  assert.deepEqual(lines.map(item => item.shown), [true, false, true]);
});

test('type outranks distance, and ligand atoms are separate endpoints', () => {
  const lines = winnowLines([
    line('LIG', 'B1', 'hydrophobic', 4, { aKey: 'LIG:0' }), line('LIG', 'B1', 'salt', 16, { aKey: 'LIG:1' }),
    line('LIG', 'B2', 'hydrophobic', 5, { aKey: 'LIG:2' })]);
  assert.deepEqual(lines.map(item => item.shown), [false, true, true]);
});
