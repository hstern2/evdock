import { coordinatesMetal, vdwRadius as radius } from './elements.js';
const cell = 7, cutoff = 6.5;

function rotationMatrix(angles) {
  const [ax, ay, az] = angles;
  const cx = Math.cos(ax), sx = Math.sin(ax), cy = Math.cos(ay), sy = Math.sin(ay), cz = Math.cos(az), sz = Math.sin(az);
  return [cz * cy, cz * sy * sx - sz * cx, cz * sy * cx + sz * sx,
    sz * cy, sz * sy * sx + cz * cx, sz * sy * cx - cz * sx,
    -sy, cy * sx, cy * cx];
}

// d(rotationMatrix)/d(ax, ay, az), each as a 3x3 row-major array.
function rotationDerivatives([ax, ay, az]) {
  const cx = Math.cos(ax), sx = Math.sin(ax), cy = Math.cos(ay), sy = Math.sin(ay), cz = Math.cos(az), sz = Math.sin(az);
  return [
    [0, cz * sy * cx + sz * sx, -cz * sy * sx + sz * cx, 0, sz * sy * cx - cz * sx, -sz * sy * sx - cz * cx, 0, cy * cx, -cy * sx],
    [-cz * sy, cz * cy * sx, cz * cy * cx, -sz * sy, sz * cy * sx, sz * cy * cx, -cy, -sy * sx, -sy * cx],
    [-sz * cy, -sz * sy * sx - cz * cx, -sz * sy * cx + cz * sx, cz * cy, cz * sy * sx - sz * cx, cz * sy * cx + sz * sx, 0, 0, 0]];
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

// `deadline` is a performance.now() time after which the search keeps its best pose so far; `tick` is called
// between search steps so a caller can report progress.
export function optimizePpi(fixed, moving, followers = [], obstacles = [], deadline = Infinity, tick = null) {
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
  function evaluate(candidate, metrics = false, everything = false, withGradient = false, stopAtClash = false) {
    const translation = candidate.translation, angles = candidate.rotation;
    const m = rotationMatrix(angles);
    let energy = translationWeight * translation.reduce((sum, value, axis) => sum + (value - anchorPose.translation[axis]) ** 2, 0) +
      rotationWeight * angles.reduce((sum, value, axis) => sum + (value - anchorPose.rotation[axis]) ** 2, 0);
    let clashes = 0;
    const contacts = metrics ? new Set() : null;
    const list = everything ? everyAtom : nearAtoms;
    const { start, order } = grid;
    // Gradient over [tx, ty, tz, ax, ay, az]; each atom's force is applied through dx/dangle once, after its pair loop.
    const gradient = withGradient ? new Float64Array(6) : null;
    let d0, d1, d2m;
    if (gradient) {
      [d0, d1, d2m] = rotationDerivatives(angles);
      for (let k = 0; k < 3; k++) gradient[k] = 2 * translationWeight * (translation[k] - anchorPose.translation[k]);
      for (let k = 0; k < 3; k++) gradient[3 + k] = 2 * rotationWeight * (angles[k] - anchorPose.rotation[k]);
    }
    for (let n = 0; n < list.length; n++) {
      const i = list[n], rx = mx[i], ry = my[i], rz = mz[i];
      let fx = 0, fy = 0, fz = 0;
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
              if (d < limit) { clashes++; if (stopAtClash) return { energy, clashes, contacts: undefined, gradient: null }; }
              let slope = 0;
              if (d < limit + 0.15) {
                energy += 36 * (limit + 0.15 - d) ** 2;
                slope = -72 * (limit + 0.15 - d);
              }
              if (mTarget[i] && grid.target[j]) {
                if (contacts && d < 5.5) contacts.add(mRes[i] * grid.residues + grid.residue[j]);
                const offset = (d - sum - 0.25) / 0.8;
                if (Math.abs(offset) < 3) {
                  const well = 0.1 * Math.exp(-0.5 * offset * offset);
                  energy -= well;
                  slope += well * offset / 0.8;
                }
              }
              if (gradient && slope) {
                const scale = slope / Math.max(d, 1e-6);
                fx += ox * scale; fy += oy * scale; fz += oz * scale;
              }
            }
          }
      if (gradient && (fx || fy || fz)) {
        gradient[0] += fx; gradient[1] += fy; gradient[2] += fz;
        for (const [k, dm] of [d0, d1, d2m].entries())
          gradient[3 + k] += fx * (dm[0] * rx + dm[1] * ry + dm[2] * rz) +
            fy * (dm[3] * rx + dm[4] * ry + dm[5] * rz) + fz * (dm[6] * rx + dm[7] * ry + dm[8] * rz);
      }
    }
    return { energy, clashes, contacts: contacts?.size, gradient };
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
    for (const [distance, angle] of levels) for (let iteration = 0; iteration < iterations && !stop() && performance.now() < deadline; iteration++) {
      tick?.();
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
  // Quasi-Newton minimization of `evaluate` over the 6 rigid-body numbers, starting from `best`. Rotations are scaled
  // by the structure's radius so one unit is about 1 Å everywhere. `limit` bounds the move from a reference pose;
  // `clear` rejects steps that leave any clash. Updates `best` and `bestScore`.
  const spread = Math.max(1, Math.sqrt(mx.reduce((sum, value, i) => sum + value * value + my[i] * my[i] + mz[i] * mz[i], 0) / mobileCount));
  const toPose = u => ({ translation: [u[0], u[1], u[2]], rotation: [u[3] / spread, u[4] / spread, u[5] / spread] });
  const fromPose = pose => [...pose.translation, ...pose.rotation.map(value => value * spread)];
  const dot = (a, b) => a.reduce((sum, value, i) => sum + value * b[i], 0);
  function descend({ limit = null, clear = false, iterations = 40 } = {}) {
    let u = fromPose(best), state = evaluate(best, false, false, true);
    if (clear && state.clashes) return;
    const scaled = gradient => [gradient[0], gradient[1], gradient[2],
      gradient[3] / spread, gradient[4] / spread, gradient[5] / spread];
    let g = scaled(state.gradient);
    const history = [];
    for (let iteration = 0; iteration < iterations && performance.now() < deadline; iteration++) {
      tick?.();
      if (Math.max(...g.map(Math.abs)) < 0.02) break;
      const direction = g.slice(), coefficients = [];
      for (let i = history.length - 1; i >= 0; i--) {
        coefficients[i] = history[i].inverse * dot(history[i].s, direction);
        for (let k = 0; k < 6; k++) direction[k] -= coefficients[i] * history[i].y[k];
      }
      if (history.length) {
        const { s, y } = history.at(-1), scale = dot(s, y) / dot(y, y);
        for (let k = 0; k < 6; k++) direction[k] *= scale;
      }
      for (let i = 0; i < history.length; i++) {
        const coefficient = history[i].inverse * dot(history[i].y, direction);
        for (let k = 0; k < 6; k++) direction[k] += history[i].s[k] * (coefficients[i] - coefficient);
      }
      for (let k = 0; k < 6; k++) direction[k] = -direction[k];
      if (dot(direction, g) >= 0) { history.length = 0; for (let k = 0; k < 6; k++) direction[k] = -g[k]; }
      let step = Math.min(1, 1 / Math.max(...direction.map(Math.abs)));
      let accepted = null;
      for (let attempt = 0; attempt < 10 && !accepted; attempt++, step *= 0.5) {
        let next = u.map((value, k) => value + step * direction[k]);
        if (limit) {
          const trial = toPose(next), reference = limit.pose;
          const t = trial.translation.map((value, k) => value - reference.translation[k]);
          const r = trial.rotation.map((value, k) => value - reference.rotation[k]);
          const tScale = Math.min(1, limit.translation / (Math.hypot(...t) || 1));
          const rScale = Math.min(1, limit.rotation / (Math.hypot(...r) || 1));
          if (tScale < 1 || rScale < 1) next = fromPose({
            translation: t.map((value, k) => reference.translation[k] + value * tScale),
            rotation: r.map((value, k) => reference.rotation[k] + value * rScale) });
        }
        const score = evaluate(toPose(next), false, false, true);
        if (score.energy < state.energy - 1e-9 && !(clear && score.clashes)) accepted = { next, score };
      }
      if (!accepted) break;
      const s = accepted.next.map((value, k) => value - u[k]), newG = scaled(accepted.score.gradient);
      const y = newG.map((value, k) => value - g[k]), sy = dot(s, y);
      if (sy > 1e-12) { history.push({ s, y, inverse: 1 / sy }); if (history.length > 6) history.shift(); }
      const gain = state.energy - accepted.score.energy;
      u = accepted.next; state = accepted.score; g = newG;
      if (gain < 1e-3) break;
    }
    best = toPose(u);
    bestScore = evaluate(best, true);
  }
  const lowerEnergy = (score, current) => score.energy < current.energy - 1e-4;
  const withinLimits = trial => Math.hypot(...trial.translation) <= maxTranslation &&
    Math.hypot(...trial.rotation) <= maxRotation;
  descend({ limit: { pose, translation: maxTranslation, rotation: maxRotation }, iterations: severe ? 80 : 40 });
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
        score = evaluate(trialAt(high), false, false, false, true);
        if (!score.clashes) break;
        low = high;
        high *= 2;
      }
      if (score.clashes) continue;
      for (let i = 0; i < 4; i++) {
        const mid = (low + high) / 2;
        if (evaluate(trialAt(mid), false, false, false, true).clashes) low = mid;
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
        descend({ clear: true, iterations: 60, limit: smooth ? null :
          { pose: anchorPose, translation: 3.2, rotation: 0.15 } });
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
