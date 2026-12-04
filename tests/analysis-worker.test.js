import { test } from 'node:test';
import assert from 'node:assert/strict';

const messages = [];
globalThis.self = { postMessage: message => messages.push(message) };
await import('../src/analysis.worker.js');

const send = message => {
  messages.length = 0;
  self.onmessage({ data: { revision: 1, id: 1, transforms: [], ...message } });
  return messages.at(-1);
};
const distance = (a, b) => Math.hypot(...a.map((value, axis) => value - b[axis]));

test('adding an atom relaxes its neighboring geometry in the worker', () => {
  const result = send({ type: 'addLigandAtom', atoms: [
    { x: 0, y: 0, z: 0, element: 'C' }, { x: 1.8, y: 0, z: 0, element: 'C' }
  ], bonds: [[0, 1, 1]], anchor: 1, element: 'C', order: 1 });
  assert.equal(result.positions.length, 3);
  assert.ok(Math.abs(distance(result.positions[0], result.positions[1]) - 1.54) < 0.07);
  assert.ok(Math.abs(distance(result.positions[1], result.positions[2]) - 1.54) < 0.07);
});

test('closing a ring returns relaxed coordinates for the entire local ring', () => {
  const atoms = Array.from({ length: 5 }, (_, i) => ({
    x: 1.4 * Math.cos(i * 2 * Math.PI / 5),
    y: 1.4 * Math.sin(i * 2 * Math.PI / 5), z: i % 2 ? 0.1 : -0.1, element: 'C'
  }));
  const result = send({ type: 'closeRing', atoms,
    bonds: [[0, 1, 1], [1, 2, 1], [2, 3, 1], [3, 4, 1]], start: 0, end: 4, order: 1 });
  assert.equal(result.positions.length, 5);
  assert.ok(Math.abs(distance(result.positions[0], result.positions[4]) - 1.54) < 0.07);
});
