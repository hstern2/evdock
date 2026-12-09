import { test } from 'node:test';
import assert from 'node:assert/strict';
import { isGroupHovered, nextSelection, nextMoleculeName } from '../src/group-interaction.js';

test('object hover highlights only that object even when an interface was hovered', () => {
  const a = {}, b = {}, pair = { groups: [a, b] };
  assert.equal(isGroupHovered(a, null, pair), true);
  assert.equal(isGroupHovered(b, null, pair), true);
  assert.equal(isGroupHovered(a, a, pair), true);
  assert.equal(isGroupHovered(b, a, pair), false);
  assert.equal(isGroupHovered(b, b, pair), true);
  assert.equal(isGroupHovered(a, b, pair), false);
});

test('plain click isolates an object and Shift-click toggles it', () => {
  const a = {}, b = {}, c = {};
  assert.deepEqual(nextSelection(new Set([a, b]), a, false), [a]);
  assert.deepEqual(nextSelection(new Set([a]), b, true), [a, b]);
  assert.deepEqual(nextSelection(new Set([a, b]), a, true), [b]);
  assert.deepEqual(nextSelection(new Set([a, b]), c, false), [c]);
  assert.deepEqual(nextSelection(new Set([a, b]), null, false), []);
});

test('drawn molecule names follow surviving groups through deletion and undo', () => {
  const protein = { type: 'protein', name: 'Chain A' };
  const first = { type: 'ligand', name: 'molecule 1' };
  const second = { type: 'ligand', name: 'molecule 2' };
  assert.equal(nextMoleculeName([]), 'molecule 1');
  assert.equal(nextMoleculeName([protein, first, second]), 'molecule 3');
  assert.equal(nextMoleculeName([protein, first]), 'molecule 2');
  assert.equal(nextMoleculeName([protein]), 'molecule 1');
  assert.equal(nextMoleculeName([protein, first, second]), 'molecule 3');
  assert.equal(nextMoleculeName([protein, { ...first, name: 'lead', drawnNumber: 1 }]), 'molecule 2');
});
