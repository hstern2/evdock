import { test } from 'node:test';
import assert from 'node:assert/strict';
import { joinLigandPose } from '../src/ligand-join.js';

const atom = (x, y, z, element = 'C') => ({ x, y, z, element });
const length = (a, b) => Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z);

test('joining molecules places a rigid fragment at ideal bond geometry', () => {
  const first = [atom(0, 0, 0), atom(1.54, 0, 0)];
  const second = [atom(8, 0, 0), atom(9.54, 0, 0), atom(10.9, 0.7, 0)];
  const placed = joinLigandPose(first, [[0, 1, 1]], 1, second, [[0, 1, 1], [1, 2, 1]], 0);
  assert.ok(placed);
  assert.ok(Math.abs(length(first[1], placed[0]) - 1.54) < 0.15);
  assert.ok(Math.abs(length(placed[0], placed[1]) - length(second[0], second[1])) < 1e-6);
  assert.ok(Math.abs(length(placed[1], placed[2]) - length(second[1], second[2])) < 1e-6);
  const towardFirst = [first[1].x - placed[0].x, first[1].y - placed[0].y, first[1].z - placed[0].z];
  const towardSecond = [placed[1].x - placed[0].x, placed[1].y - placed[0].y, placed[1].z - placed[0].z];
  const angle = Math.acos(towardFirst.reduce((sum, value, i) => sum + value * towardSecond[i], 0) /
    (Math.hypot(...towardFirst) * Math.hypot(...towardSecond))) * 180 / Math.PI;
  assert.ok(Math.abs(angle - 109.5) < 0.1);
  assert.equal(joinLigandPose([atom(0, 0, 0, 'F'), atom(1, 0, 0)], [[0, 1, 1]], 0,
    second, [[0, 1, 1], [1, 2, 1]], 0), null);
});
