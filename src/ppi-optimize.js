import { coordinatesMetal, vdwRadius as radius } from './elements.js';
const cell = 7, cutoff = 6.5;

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

const donors = new Set(['N', 'O', 'S']);
const ids = () => {
  const map = new Map();
  const id = value => map.get(value) ?? (map.set(value, map.size), map.size - 1);
  id.count = () => map.size;
  return id;
};

// Rigid-body scoring tables: typed arrays and a dense cell grid, so each trial pose costs a few array reads per atom pair.
function fixedTable(atoms, target, lo, dims) {
  const count = atoms.length, residue = ids();
  const table = { count, x: new Float64Array(count), y: new Float64Array(count), z: new Float64Array(count),
    radius: new Float64Array(count), target: new Uint8Array(count), residue: new Int32Array(count),
    metal: new Uint8Array(count), donor: new Uint8Array(count), start: new Int32Array(dims[0] * dims[1] * dims[2] + 1),
    order: new Int32Array(count) };
  const cellOf = new Int32Array(count);
  atoms.forEach((atom, i) => {
    table.x[i] = atom.x; table.y[i] = atom.y; table.z[i] = atom.z;
    table.radius[i] = radius(atom.element);
    table.target[i] = i < target ? 1 : 0;
    table.residue[i] = residue(atom.residue);
    table.metal[i] = coordinatesMetal(atom.element, 'O') ? 1 : 0;
    table.donor[i] = donors.has(atom.element) ? 1 : 0;
    const cx = Math.floor((atom.x - lo[0]) / cell), cy = Math.floor((atom.y - lo[1]) / cell), cz = Math.floor((atom.z - lo[2]) / cell);
    cellOf[i] = (cx * dims[1] + cy) * dims[2] + cz;
    table.start[cellOf[i] + 1]++;
  });
  for (let c = 0; c < table.start.length - 1; c++) table.start[c + 1] += table.start[c];
  const fill = table.start.slice(0, -1);
  for (let i = 0; i < count; i++) table.order[fill[cellOf[i]]++] = i;
  table.residues = Math.max(1, residue.count());
  return table;
}

export function optimizePpi(fixed, moving, followers = [], obstacles = []) {
  if (!fixed.length || !moving.length) return null;
  const center = [0, 0, 0];
  for (const atom of moving) for (let axis = 0; axis < 3; axis++) center[axis] += atom[['x', 'y', 'z'][axis]] / moving.length;
  const fixedAtoms = [...fixed, ...obstacles];
  const lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
  for (const atom of fixedAtoms) for (const [axis, value] of [atom.x, atom.y, atom.z].entries()) {
    lo[axis] = Math.min(lo[axis], value - cutoff);
    hi[axis] = Math.max(hi[axis], value + cutoff);
  }
  const dims = lo.map((value, axis) => Math.floor((hi[axis] - value) / cell) + 1);
  const grid = fixedTable(fixedAtoms, fixed.length, lo, dims);
  // Mobile atoms keep coordinates relative to the rotation center; `near` lists the ones that can reach the
  // fixed atoms within the permitted motion, so searching skips the far side of a large protein.
  const mobileAtoms = [...moving, ...followers], mobileCount = mobileAtoms.length, mobileResidue = ids();
  const mx = new Float64Array(mobileCount), my = new Float64Array(mobileCount), mz = new Float64Array(mobileCount);
  const mr = new Float64Array(mobileCount), mTarget = new Uint8Array(mobileCount), mRes = new Int32Array(mobileCount);
  const mMetal = new Uint8Array(mobileCount), mDonor = new Uint8Array(mobileCount);
  let reach = 0;
  mobileAtoms.forEach((atom, i) => {
    mx[i] = atom.x - center[0]; my[i] = atom.y - center[1]; mz[i] = atom.z - center[2];
    reach = Math.max(reach, Math.hypot(mx[i], my[i], mz[i]));
    mr[i] = radius(atom.element);
    mTarget[i] = i < moving.length ? 1 : 0;
    mRes[i] = mobileResidue(atom.residue);
    mMetal[i] = coordinatesMetal(atom.element, 'O') ? 1 : 0;
    mDonor[i] = donors.has(atom.element) ? 1 : 0;
  });
  const everyAtom = Int32Array.from({ length: mobileCount }, (_, i) => i);
  let nearAtoms = null;
  function nearList(maxTranslation, maxRotation) {
    const margin = cutoff + maxTranslation + 4 + (maxRotation + 0.1) * reach, span = Math.ceil(margin / cell);
    const keep = [];
    for (let i = 0; i < mobileCount; i++) {
      const cx = Math.floor((mx[i] + center[0] - lo[0]) / cell), cy = Math.floor((my[i] + center[1] - lo[1]) / cell),
        cz = Math.floor((mz[i] + center[2] - lo[2]) / cell);
      search: for (let x = Math.max(0, cx - span); x <= Math.min(dims[0] - 1, cx + span); x++)
        for (let y = Math.max(0, cy - span); y <= Math.min(dims[1] - 1, cy + span); y++)
          for (let z = Math.max(0, cz - span); z <= Math.min(dims[2] - 1, cz + span); z++) {
            const c = (x * dims[1] + y) * dims[2] + z;
            if (grid.start[c + 1] > grid.start[c]) { keep.push(i); break search; }
          }
    }
    return Int32Array.from(keep);
  }
  const pose = { translation: [0, 0, 0], rotation: [0, 0, 0] };
  let anchorPose = pose;
  let translationWeight = 2, rotationWeight = 360;
  const cutoff2 = cutoff * cutoff;
  function evaluate(candidate, metrics = false, everything = false) {
    const translation = candidate.translation, angles = candidate.rotation;
    const m = rotationMatrix(angles);
    let energy = translationWeight * translation.reduce((sum, value, axis) => sum + (value - anchorPose.translation[axis]) ** 2, 0) +
      rotationWeight * angles.reduce((sum, value, axis) => sum + (value - anchorPose.rotation[axis]) ** 2, 0);
    let clashes = 0;
    const contacts = metrics ? new Set() : null;
    const list = everything ? everyAtom : nearAtoms;
    const { start, order } = grid;
    for (let n = 0; n < list.length; n++) {
      const i = list[n], rx = mx[i], ry = my[i], rz = mz[i];
      const x = center[0] + m[0] * rx + m[1] * ry + m[2] * rz + translation[0];
      const y = center[1] + m[3] * rx + m[4] * ry + m[5] * rz + translation[1];
      const z = center[2] + m[6] * rx + m[7] * ry + m[8] * rz + translation[2];
      if (x < lo[0] || x > hi[0] || y < lo[1] || y > hi[1] || z < lo[2] || z > hi[2]) continue;
      const cx = Math.floor((x - lo[0]) / cell), cy = Math.floor((y - lo[1]) / cell), cz = Math.floor((z - lo[2]) / cell);
      for (let gx = Math.max(0, cx - 1); gx <= Math.min(dims[0] - 1, cx + 1); gx++)
        for (let gy = Math.max(0, cy - 1); gy <= Math.min(dims[1] - 1, cy + 1); gy++)
          for (let gz = Math.max(0, cz - 1); gz <= Math.min(dims[2] - 1, cz + 1); gz++) {
            const c = (gx * dims[1] + gy) * dims[2] + gz;
            for (let k = start[c]; k < start[c + 1]; k++) {
              const j = order[k], ox = x - grid.x[j], oy = y - grid.y[j], oz = z - grid.z[j];
              const d2 = ox * ox + oy * oy + oz * oz;
              if (d2 > cutoff2) continue;
              const d = Math.sqrt(d2), sum = mr[i] + grid.radius[j];
              const limit = mMetal[i] && grid.donor[j] || grid.metal[j] && mDonor[i] ? 1.75 : sum - 0.6;
              if (d < limit) clashes++;
              if (d < limit + 0.15) energy += 36 * (limit + 0.15 - d) ** 2;
              if (!mTarget[i] || !grid.target[j]) continue;
              if (contacts && d < 5.5) contacts.add(mRes[i] * grid.residues + grid.residue[j]);
              const offset = (d - sum - 0.25) / 0.8;
              if (Math.abs(offset) < 3) energy -= 0.1 * Math.exp(-0.5 * offset * offset);
            }
          }
    }
    return { energy, clashes, contacts: contacts?.size };
  }
  let initial = evaluate(pose, true, true);
  const severe = initial.clashes > 500;
  if (severe) {
    translationWeight = 0.04;
    rotationWeight = 8;
    initial = evaluate(pose, true, true);
  }
  const maxTranslation = severe ? 20 : 3.2;
  const maxRotation = severe ? 0.5 : 0.15;
  nearAtoms = nearList(maxTranslation, maxRotation);
  const steps = severe ? [[2, 0.12], [1, 0.06], [0.4, 0.025], [0.18, 0.012], [0.08, 0.006]] :
      [[0.4, 0.035], [0.18, 0.016], [0.08, 0.007]];
  let best = pose, bestScore = initial;
  // Pattern search from `best`: try +/- each translation and rotation axis at every step size and
  // move to the best accepted trial. `allowed` filters before scoring; `accept(score, current)` after it.
  function climb(levels, iterations, { accept, allowed = () => true, full = false, stop = () => false }) {
    for (const [distance, angle] of levels) for (let iteration = 0; iteration < iterations && !stop(); iteration++) {
      let next = null, nextScore = bestScore;
      for (const [property, step] of [['translation', distance], ['rotation', angle]])
        for (let axis = 0; axis < 3; axis++) for (const sign of [-1, 1]) {
          const trial = { translation: [...best.translation], rotation: [...best.rotation] };
          trial[property][axis] += sign * step;
          if (!allowed(trial)) continue;
          const score = evaluate(trial, full);
          if (accept(score, nextScore)) { next = trial; nextScore = score; }
        }
      if (!next) break;
      best = next; bestScore = nextScore;
    }
  }
  const lowerEnergy = (score, current) => score.energy < current.energy - 1e-4;
  const withinLimits = trial => Math.hypot(...trial.translation) <= maxTranslation &&
    Math.hypot(...trial.rotation) <= maxRotation;
  climb(steps, severe ? 12 : 7, { allowed: withinLimits, accept: lowerEnergy });
  if (bestScore.clashes) climb([[0.16, 0.012], [0.08, 0.006], [0.04, 0.003]], 5, {
    allowed: withinLimits, stop: () => !bestScore.clashes,
    accept: (score, current) => score.clashes < current.clashes ||
      score.clashes === current.clashes && lowerEnergy(score, current)
  });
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
      climb([[1, 0.05], [0.4, 0.02], [0.16, 0.008]], 10, { full: true,
        accept: (score, current) => !score.clashes && (score.contacts > current.contacts ||
          score.contacts === current.contacts && lowerEnergy(score, current)) });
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
        climb(levels, 25, {
          allowed: smooth ? undefined : trial =>
            Math.hypot(...trial.translation.map((value, i) => value - anchorPose.translation[i])) <= 3.2 &&
            Math.hypot(...trial.rotation.map((value, i) => value - anchorPose.rotation[i])) <= 0.15,
          accept: (score, current) => !score.clashes && lowerEnergy(score, current)
        });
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
  const final = evaluate(best, true, true);
  if (final.clashes > initial.clashes ||
      final.clashes === initial.clashes && final.contacts < initial.contacts ||
      final.clashes >= initial.clashes && final.energy >= initial.energy - 0.01) return null;
  return { ...best, center, before: initial, after: final };
}
