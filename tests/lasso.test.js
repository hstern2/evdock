import test from 'node:test';
import assert from 'node:assert/strict';
import { pointInPolygon } from '../src/lasso.js';

test('lasso includes points in either winding direction', () => {
  const square = [[0, 0], [10, 0], [10, 10], [0, 10]];
  assert.equal(pointInPolygon(5, 5, square), true);
  assert.equal(pointInPolygon(5, 5, [...square].reverse()), true);
  assert.equal(pointInPolygon(15, 5, square), false);
});

test('lasso respects concave strokes', () => {
  const shape = [[0, 0], [10, 0], [10, 4], [4, 4], [4, 10], [0, 10]];
  assert.equal(pointInPolygon(2, 8, shape), true);
  assert.equal(pointInPolygon(8, 8, shape), false);
});

test('box selection contains points when dragged toward the upper left', () => {
  const box = [[10, 10], [0, 10], [0, 0], [10, 0]];
  assert.equal(pointInPolygon(5, 5, box), true);
  assert.equal(pointInPolygon(12, 5, box), false);
});
