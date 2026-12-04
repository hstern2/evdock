const radii = { C: 1.7, N: 1.55, O: 1.52, S: 1.8, P: 1.8, F: 1.47, CL: 1.75, BR: 1.85, I: 1.98 };
const radius = element => radii[element] || 1.7;
const metals = new Set(['ZN', 'MG', 'CA', 'FE', 'MN', 'CU', 'CO', 'NI']);
const cell = 7;
const key = (x, y, z) => x >= -1024 && x < 1024 && y >= -1024 && y < 1024 && z >= -1024 && z < 1024 ?
  (x + 1024) * 4194304 + (y + 1024) * 2048 + z + 1024 : `${x}|${y}|${z}`;

function fixedGrid(atoms) {
  const grid = new Map();
  for (const atom of atoms) {
    const index = key(Math.floor(atom.x / cell), Math.floor(atom.y / cell), Math.floor(atom.z / cell));
    if (!grid.has(index)) grid.set(index, []);
    grid.get(index).push(atom);
  }
  return grid;
}

function rotationMatrix(angles) {
  const [ax, ay, az] = angles;
  const cx = Math.cos(ax), sx = Math.sin(ax), cy = Math.cos(ay), sy = Math.sin(ay), cz = Math.cos(az), sz = Math.sin(az);
  return [cz * cy, cz * sy * sx - sz * cx, cz * sy * cx + sz * sx,
    sz * cy, sz * sy * sx + cz * cx, sz * sy * cx - cz * sx,
    -sy, cy * sx, cy * cx];
}

function rotate(point, center, matrix, translation) {
  const x = point.x - center[0], y = point.y - center[1], z = point.z - center[2];
  return [center[0] + matrix[0] * x + matrix[1] * y + matrix[2] * z + translation[0],
    center[1] + matrix[3] * x + matrix[4] * y + matrix[5] * z + translation[1],
    center[2] + matrix[6] * x + matrix[7] * y + matrix[8] * z + translation[2]];
}

export function optimizePpi(fixed, moving, followers = [], obstacles = []) {
  if (!fixed.length || !moving.length) return null;
  const center = [0, 0, 0];
  for (const atom of moving) for (let axis = 0; axis < 3; axis++) center[axis] += atom[['x', 'y', 'z'][axis]] / moving.length;
  const fixedAtoms = [...fixed.map(atom => ({ ...atom, target: true })), ...obstacles];
  const grid = fixedGrid(fixedAtoms);
  const bounds = [[Infinity, -Infinity], [Infinity, -Infinity], [Infinity, -Infinity]];
  for (const atom of fixedAtoms) for (const [axis, value] of [atom.x, atom.y, atom.z].entries()) {
    bounds[axis][0] = Math.min(bounds[axis][0], value - 6.5);
    bounds[axis][1] = Math.max(bounds[axis][1], value + 6.5);
  }
  const mobile = [...moving.map(atom => ({ ...atom, target: true })), ...followers];
  const pose = { translation: [0, 0, 0], rotation: [0, 0, 0] };
  let anchorPose = pose;
  let translationWeight = 2, rotationWeight = 360;
  function evaluate(candidate, metrics = false) {
    const translation = candidate.translation, angles = candidate.rotation;
    const matrix = rotationMatrix(angles);
    let energy = translationWeight * translation.reduce((sum, value, axis) => sum + (value - anchorPose.translation[axis]) ** 2, 0) +
      rotationWeight * angles.reduce((sum, value, axis) => sum + (value - anchorPose.rotation[axis]) ** 2, 0);
    let clashes = 0;
    const contacts = metrics ? new Set() : null;
    for (const atom of mobile) {
      const [x, y, z] = rotate(atom, center, matrix, translation);
      if (x < bounds[0][0] || x > bounds[0][1] || y < bounds[1][0] || y > bounds[1][1] ||
          z < bounds[2][0] || z > bounds[2][1]) continue;
      const cx = Math.floor(x / cell), cy = Math.floor(y / cell), cz = Math.floor(z / cell);
      for (let dx = -1; dx <= 1; dx++) for (let dy = -1; dy <= 1; dy++) for (let dz = -1; dz <= 1; dz++) {
        for (const other of grid.get(key(cx + dx, cy + dy, cz + dz)) || []) {
          const ox = x - other.x, oy = y - other.y, oz = z - other.z;
          const d2 = ox * ox + oy * oy + oz * oz;
          if (d2 > 6.5 ** 2) continue;
          const d = Math.sqrt(d2), sum = radius(atom.element) + radius(other.element);
          const coordinated = (metals.has(atom.element) && ['N', 'O', 'S'].includes(other.element)) ||
            (metals.has(other.element) && ['N', 'O', 'S'].includes(atom.element));
          const limit = coordinated ? 1.75 : sum - 0.6;
          if (d < limit) clashes++;
          if (d < limit + 0.15) energy += 36 * (limit + 0.15 - d) ** 2;
          if (!atom.target || !other.target) continue;
          if (contacts && d < 5.5) contacts.add(`${atom.residue}|${other.residue}`);
          const offset = (d - sum - 0.25) / 0.8;
          if (Math.abs(offset) < 3) energy -= 0.1 * Math.exp(-0.5 * offset * offset);
        }
      }
    }
    return { energy, clashes, contacts: contacts?.size };
  }
  let initial = evaluate(pose, true);
  const severe = initial.clashes > 500;
  if (severe) {
    translationWeight = 0.04;
    rotationWeight = 8;
    initial = evaluate(pose, true);
  }
  const maxTranslation = severe ? 20 : 3.2;
  const maxRotation = severe ? 0.5 : 0.15;
  const steps = severe ? [[2, 0.12], [1, 0.06], [0.4, 0.025], [0.18, 0.012], [0.08, 0.006]] :
      [[0.4, 0.035], [0.18, 0.016], [0.08, 0.007]];
  let best = pose, bestScore = initial;
  for (const [distance, angle] of steps) {
    for (let iteration = 0; iteration < (severe ? 12 : 7); iteration++) {
      let next = null, nextScore = bestScore;
      for (const [property, step] of [['translation', distance], ['rotation', angle]])
        for (let axis = 0; axis < 3; axis++) for (const sign of [-1, 1]) {
          const trial = { translation: [...best.translation], rotation: [...best.rotation] };
          trial[property][axis] += sign * step;
          if (Math.hypot(...trial.translation) > maxTranslation || Math.hypot(...trial.rotation) > maxRotation) continue;
          const score = evaluate(trial);
          if (score.energy < nextScore.energy - 1e-4) { next = trial; nextScore = score; }
        }
      if (!next) break;
      best = next; bestScore = nextScore;
    }
  }
  if (bestScore.clashes) for (const [distance, angle] of [[0.16, 0.012], [0.08, 0.006], [0.04, 0.003]]) {
    for (let iteration = 0; iteration < 5 && bestScore.clashes; iteration++) {
      let next = null, nextScore = bestScore;
      for (const [property, step] of [['translation', distance], ['rotation', angle]])
        for (let axis = 0; axis < 3; axis++) for (const sign of [-1, 1]) {
          const trial = { translation: [...best.translation], rotation: [...best.rotation] };
          trial[property][axis] += sign * step;
          if (Math.hypot(...trial.translation) > maxTranslation || Math.hypot(...trial.rotation) > maxRotation) continue;
          const score = evaluate(trial);
          if (score.clashes < nextScore.clashes ||
              score.clashes === nextScore.clashes && score.energy < nextScore.energy - 1e-4) {
            next = trial; nextScore = score;
          }
        }
      if (!next) break;
      best = next; bestScore = nextScore;
    }
  }
  if (bestScore.clashes) {
    const directions = [];
    for (let x = -1; x <= 1; x++) for (let y = -1; y <= 1; y++) for (let z = -1; z <= 1; z++) {
      const length = Math.hypot(x, y, z);
      if (length) directions.push([x / length, y / length, z / length]);
    }
    let clear = null, clearScore = null;
    for (const start of [best, pose]) for (const direction of directions) {
      let low = 0, high = 1, score;
      const trialAt = distance => ({
        translation: start.translation.map((value, axis) => value + direction[axis] * distance),
        rotation: [...start.rotation],
      });
      while (high <= 64) {
        score = evaluate(trialAt(high));
        if (!score.clashes) break;
        low = high;
        high *= 2;
      }
      if (score.clashes) continue;
      for (let i = 0; i < 4; i++) {
        const mid = (low + high) / 2;
        if (evaluate(trialAt(mid)).clashes) low = mid;
        else high = mid;
      }
      const candidate = trialAt(high + 0.04);
      score = evaluate(candidate, true);
      if (score.clashes) continue;
      if (!clear || score.contacts > clearScore.contacts ||
          score.contacts === clearScore.contacts && score.energy < clearScore.energy) {
        clear = candidate; clearScore = score;
      }
    }
    if (clear) {
      best = clear; bestScore = clearScore;
      for (const [distance, angle] of [[1, 0.05], [0.4, 0.02], [0.16, 0.008]]) {
        for (let iteration = 0; iteration < 10; iteration++) {
          let next = null, nextScore = bestScore;
          for (const [property, step] of [['translation', distance], ['rotation', angle]])
            for (let axis = 0; axis < 3; axis++) for (const sign of [-1, 1]) {
              const trial = { translation: [...best.translation], rotation: [...best.rotation] };
              trial[property][axis] += sign * step;
              const score = evaluate(trial, true);
              if (score.clashes) continue;
              if (score.contacts > nextScore.contacts ||
                  score.contacts === nextScore.contacts && score.energy < nextScore.energy - 1e-4) {
                next = trial; nextScore = score;
              }
            }
          if (!next) break;
          best = next; bestScore = nextScore;
        }
      }
    }
  }
  if (!bestScore.clashes) {
    let winningPose = best, winningScore = evaluate(best, true);
    for (let cycle = 0; cycle < 3; cycle++) {
      best = winningPose;
      const beforeCycle = best;
      anchorPose = best;
      translationWeight = 2;
      rotationWeight = 360;
      for (const smooth of cycle === 0 ? [true] : [false, true]) {
        if (smooth) { translationWeight = 0; rotationWeight = 0; }
        bestScore = evaluate(best);
        const levels = smooth ? [[0.8, 0.05], [0.4, 0.025], [0.18, 0.012], [0.08, 0.005]] :
          [[0.4, 0.035], [0.18, 0.016], [0.08, 0.007]];
        for (const [distance, angle] of levels) for (let iteration = 0; iteration < 25; iteration++) {
          let next = null, nextScore = bestScore;
          for (const [property, step] of [['translation', distance], ['rotation', angle]])
            for (let axis = 0; axis < 3; axis++) for (const sign of [-1, 1]) {
              const trial = { translation: [...best.translation], rotation: [...best.rotation] };
              trial[property][axis] += sign * step;
              if (!smooth && (Math.hypot(...trial.translation.map((value, i) => value - anchorPose.translation[i])) > 3.2 ||
                  Math.hypot(...trial.rotation.map((value, i) => value - anchorPose.rotation[i])) > 0.15)) continue;
              const score = evaluate(trial);
              if (!score.clashes && score.energy < nextScore.energy - 1e-4) {
                next = trial; nextScore = score;
              }
            }
          if (!next) break;
          best = next; bestScore = nextScore;
        }
      }
      const scored = evaluate(best, true);
      if (scored.contacts > winningScore.contacts ||
          scored.contacts === winningScore.contacts && scored.energy < winningScore.energy) {
        winningPose = best; winningScore = scored;
      }
      if (best.translation.every((value, i) => Math.abs(value - beforeCycle.translation[i]) < 1e-4) &&
          best.rotation.every((value, i) => Math.abs(value - beforeCycle.rotation[i]) < 1e-4)) break;
    }
    best = winningPose;
  }
  const final = evaluate(best, true);
  if (final.clashes > initial.clashes ||
      final.clashes === initial.clashes && final.contacts < initial.contacts ||
      final.clashes >= initial.clashes && final.energy >= initial.energy - 0.01) return null;
  return { ...best, center, before: initial, after: final };
}
