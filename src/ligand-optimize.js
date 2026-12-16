import { coordinatesMetal, vdwRadius as radius } from './elements.js';
import { aromaticCycles, curvedCageAtoms, sp2Centers } from './ligand-geometry.js';

const distance = (xyz, i, j) => Math.hypot(xyz[3 * i] - xyz[3 * j], xyz[3 * i + 1] - xyz[3 * j + 1], xyz[3 * i + 2] - xyz[3 * j + 2]);
const cell = 8;
const cellKey = (x, y, z) => x >= -1024 && x < 1024 && y >= -1024 && y < 1024 && z >= -1024 && z < 1024 ?
  (x + 1024) * 4194304 + (y + 1024) * 2048 + z + 1024 : `${x}|${y}|${z}`;

function environmentGrid(atoms) {
  const cells = new Map();
  for (const atom of atoms) {
    const key = cellKey(Math.floor(atom.x / cell), Math.floor(atom.y / cell), Math.floor(atom.z / cell));
    if (!cells.has(key)) cells.set(key, []);
    cells.get(key).push(atom);
  }
  return cells;
}

function ligandGeometry(atoms, bonds, origin, designated = []) {
  const count = atoms.length, adjacency = Array.from({ length: count }, () => []);
  const aromatic = aromaticCycles(atoms, bonds);
  const sp2 = sp2Centers(atoms, bonds, aromatic);
  const cage = curvedCageAtoms(atoms, bonds);
  const constraints = [], constrained = new Set();
  function keep(i, j, strength) {
    if (i > j) [i, j] = [j, i];
    const key = i * count + j;
    if (constrained.has(key)) return;
    constrained.add(key);
    constraints.push({ i, j, length: distance(origin, i, j), strength });
  }
  for (const bond of bonds) {
    const i = bond[0], j = bond[1];
    if (i < 0 || j < 0 || i >= count || j >= count || i === j) continue;
    adjacency[i].push(j); adjacency[j].push(i);
    keep(i, j, 70);
  }
  for (let center = 0; center < count; center++) {
    const ends = adjacency[center];
    for (let a = 0; a < ends.length; a++) for (let b = a + 1; b < ends.length; b++) keep(ends[a], ends[b], 18);
  }
  // Distances within a ring keep it rigid while bonds outside rings may twist.
  for (const bond of bonds) {
    const start = bond[0], end = bond[1], queue = [[start]], seen = new Set([start]);
    let ring = null;
    while (queue.length && !ring) {
      const path = queue.shift();
      if (path.length > 8) continue;
      for (const next of adjacency[path.at(-1)]) {
        if (path.at(-1) === start && next === end) continue;
        if (next === end && path.length >= 3) { ring = [...path, end]; break; }
        if (!seen.has(next)) { seen.add(next); queue.push([...path, next]); }
      }
    }
    if (ring) for (let a = 0; a < ring.length; a++) for (let b = a + 1; b < ring.length; b++) keep(ring[a], ring[b], 60);
  }
  const internal = [];
  for (let i = 0; i < count; i++) for (let j = i + 1; j < count; j++) {
    if (constrained.has(i * count + j) || atoms[i].element === 'H' || atoms[j].element === 'H') continue;
    const minimum = Math.min(distance(origin, i, j) + 0.05, radius(atoms[i].element) + radius(atoms[j].element) - 0.55);
    internal.push({ i, j, minimum });
  }
  // Designated handedness (recorded when the molecule was loaded) overrides the sign of the current geometry.
  const named = new Map(designated.filter(([j, a, b, c]) => [a, b, c].every(i => adjacency[j]?.includes(i)))
    .map(record => [record[0], record]));
  const stereo = adjacency.flatMap((neighbors, center) => {
    if (neighbors.length < 3 || sp2.has(center) && !cage.has(center)) return [];
    const record = named.get(center);
    const [a, b, c] = record ? record.slice(1, 4) : neighbors;
    const volume = signedVolume(origin, center, a, b, c);
    if (record) return [{ center, a, b, c, volume: record[4] * Math.max(Math.abs(volume), 1.5) }];
    return Math.abs(volume) > 0.5 ? [{ center, a, b, c, volume }] : [];
  });
  const planar = adjacency.flatMap((neighbors, center) =>
    sp2.has(center) && !cage.has(center) && neighbors.length >= 3 ?
      [{ center, a: neighbors[0], b: neighbors[1], c: neighbors[2] }] : []);
  for (const ring of aromatic.filter(path => !path.every(i => cage.has(i)))) for (const c of ring.slice(3))
    planar.push({ center: ring[0], a: ring[1], b: ring[2], c });
  return { constraints, internal, stereo, planar };
}

function signedVolume(xyz, center, a, b, c) {
  const ax = xyz[3 * a] - xyz[3 * center], ay = xyz[3 * a + 1] - xyz[3 * center + 1], az = xyz[3 * a + 2] - xyz[3 * center + 2];
  const bx = xyz[3 * b] - xyz[3 * center], by = xyz[3 * b + 1] - xyz[3 * center + 1], bz = xyz[3 * b + 2] - xyz[3 * center + 2];
  const cx = xyz[3 * c] - xyz[3 * center], cy = xyz[3 * c + 1] - xyz[3 * center + 1], cz = xyz[3 * c + 2] - xyz[3 * center + 2];
  return ax * (by * cz - bz * cy) + ay * (bz * cx - bx * cz) + az * (bx * cy - by * cx);
}

export function optimizeLigand(atoms, bonds, environment, targetId = null, targetType = 'protein', tick = null, designated = []) {
  if (!atoms.length || !environment.length) return null;
  const ligandOnly = targetType === 'ligand' || targetType === 'mixed' &&
    environment.every(atom => atom.groupType === 'ligand');
  const origin = Float64Array.from(atoms.flatMap(atom => [atom.x, atom.y, atom.z]));
  const { constraints, internal, stereo, planar } = ligandGeometry(atoms, bonds, origin, designated);
  const volumeTerms = [...stereo, ...planar];
  const grid = environmentGrid(environment);
  const tether = ligandOnly ? 0.06 : 0.12;
  const contactStrength = ligandOnly ? 0.5 : 0.35;
  const nearby = [];
  function validGeometry(coords) {
    return constraints.every(item => Math.abs(distance(coords, item.i, item.j) - item.length) <=
      (item.strength === 70 ? 0.15 : item.strength === 18 ? 0.25 : 0.3)) &&
      stereo.every(item => signedVolume(coords, item.center, item.a, item.b, item.c) * item.volume >= 0.2 * item.volume ** 2);
  }
  function evaluate(xyz, withGradient = false) {
    const gradient = withGradient ? new Float64Array(xyz.length) : null;
    let energy = 0, clashes = 0;
    function pair(i, j, target, strength, oneSided = false) {
      const a = 3 * i, b = 3 * j;
      const dx = xyz[a] - xyz[b], dy = xyz[a + 1] - xyz[b + 1], dz = xyz[a + 2] - xyz[b + 2];
      const d = Math.max(1e-5, Math.hypot(dx, dy, dz)), delta = d - target;
      if (oneSided && delta >= 0) return;
      energy += strength * delta * delta;
      if (!gradient) return;
      const scale = 2 * strength * delta / d;
      gradient[a] += dx * scale; gradient[a + 1] += dy * scale; gradient[a + 2] += dz * scale;
      gradient[b] -= dx * scale; gradient[b + 1] -= dy * scale; gradient[b + 2] -= dz * scale;
    }
    for (const item of constraints) pair(item.i, item.j, item.length, item.strength);
    for (const item of internal) pair(item.i, item.j, item.minimum, 4, true);
    for (const item of volumeTerms) {
      const { center, a, b, c, volume } = item;
      const current = signedVolume(xyz, center, a, b, c);
      if (volume && current / volume >= 0.7) continue;
      const delta = current - (volume ? 0.7 * volume : 0);
      const strength = volume ? 10 : 100;
      energy += strength * delta * delta;
      if (!gradient) continue;
      const ax = xyz[3 * a] - xyz[3 * center], ay = xyz[3 * a + 1] - xyz[3 * center + 1], az = xyz[3 * a + 2] - xyz[3 * center + 2];
      const bx = xyz[3 * b] - xyz[3 * center], by = xyz[3 * b + 1] - xyz[3 * center + 1], bz = xyz[3 * b + 2] - xyz[3 * center + 2];
      const cx = xyz[3 * c] - xyz[3 * center], cy = xyz[3 * c + 1] - xyz[3 * center + 1], cz = xyz[3 * c + 2] - xyz[3 * center + 2];
      const scale = 2 * strength * delta;
      const da = [by * cz - bz * cy, bz * cx - bx * cz, bx * cy - by * cx];
      const db = [cy * az - cz * ay, cz * ax - cx * az, cx * ay - cy * ax];
      const dc = [ay * bz - az * by, az * bx - ax * bz, ax * by - ay * bx];
      for (let axis = 0; axis < 3; axis++) {
        gradient[3 * a + axis] += scale * da[axis];
        gradient[3 * b + axis] += scale * db[axis];
        gradient[3 * c + axis] += scale * dc[axis];
        gradient[3 * center + axis] -= scale * (da[axis] + db[axis] + dc[axis]);
      }
    }
    for (let index = 0; index < xyz.length; index++) {
      const delta = xyz[index] - origin[index];
      energy += tether * delta * delta;
      if (gradient) gradient[index] += 2 * tether * delta;
    }
    for (let i = 0; i < atoms.length; i++) {
      if (atoms[i].element === 'H' || atoms[i].element === 'D') continue;
      const offset = 3 * i, x = xyz[offset], y = xyz[offset + 1], z = xyz[offset + 2];
      const cx = Math.floor(x / cell), cy = Math.floor(y / cell), cz = Math.floor(z / cell);
      nearby.length = 0;
      for (let dx = -1; dx <= 1; dx++) for (let dy = -1; dy <= 1; dy++) for (let dz = -1; dz <= 1; dz++) {
        const bucket = grid.get(cellKey(cx + dx, cy + dy, cz + dz));
        if (bucket) nearby.push(...bucket);
      }
      for (const atom of nearby) {
        const dx = x - atom.x, dy = y - atom.y, dz = z - atom.z;
        const d2 = dx * dx + dy * dy + dz * dz;
        if (d2 > 7.2 ** 2) continue;
        const d = Math.max(1e-5, Math.sqrt(d2));
        const sum = radius(atoms[i].element) + radius(atom.element);
        const coordination = coordinatesMetal(atom.element, atoms[i].element);
        const limit = coordination ? 1.75 : sum - 0.6;
        const clearance = limit + 0.18;
        let slope = 0;
        if (d < limit) clashes++;
        if (d < clearance) {
          const overlap = clearance - d;
          energy += 40 * overlap * overlap;
          slope -= 80 * overlap;
        }
        const delta = (d - (coordination ? 2.1 : sum + 0.2)) / 0.75;
        if ((targetId === null || atom.groupId === targetId) && Math.abs(delta) < 3) {
          const attraction = contactStrength * Math.exp(-0.5 * delta * delta);
          energy -= attraction;
          slope += attraction * delta / 0.75;
        }
        if (gradient) {
          const scale = slope / d;
          gradient[offset] += dx * scale; gradient[offset + 1] += dy * scale; gradient[offset + 2] += dz * scale;
        }
      }
    }
    return { energy, clashes, gradient };
  }
  let xyz = origin.slice(), state = evaluate(xyz, true);
  const before = state.clashes, initialEnergy = state.energy;
  // A small L-BFGS history converges despite stiff bond and angle restraints.
  const history = [];
  function minimize(iterations = 64) {
    for (let iteration = 0; iteration < iterations; iteration++) {
      tick?.();
      if (Math.max(...state.gradient.map(Math.abs)) < 1e-3) break;
      const direction = state.gradient.slice(), coefficients = [];
      for (let i = history.length - 1; i >= 0; i--) {
        const { s, y, inverse } = history[i];
        const coefficient = inverse * direction.reduce((sum, value, axis) => sum + s[axis] * value, 0);
        coefficients[i] = coefficient;
        for (let axis = 0; axis < direction.length; axis++) direction[axis] -= coefficient * y[axis];
      }
      if (history.length) {
        const { s, y } = history.at(-1);
        const sy = s.reduce((sum, value, axis) => sum + value * y[axis], 0);
        const yy = y.reduce((sum, value) => sum + value * value, 0);
        const scale = sy / yy;
        for (let axis = 0; axis < direction.length; axis++) direction[axis] *= scale;
      }
      for (let i = 0; i < history.length; i++) {
        const { s, y, inverse } = history[i];
        const coefficient = inverse * direction.reduce((sum, value, axis) => sum + y[axis] * value, 0);
        for (let axis = 0; axis < direction.length; axis++)
          direction[axis] += s[axis] * (coefficients[i] - coefficient);
      }
      for (let axis = 0; axis < direction.length; axis++) direction[axis] = -direction[axis];
      let slope = direction.reduce((sum, value, axis) => sum + value * state.gradient[axis], 0);
      if (slope >= 0) {
        history.length = 0;
        for (let axis = 0; axis < direction.length; axis++) direction[axis] = -state.gradient[axis];
        slope = -state.gradient.reduce((sum, value) => sum + value * value, 0);
      }
      let step = Math.min(1, 0.5 / Math.max(...direction.map(Math.abs)));
      let candidate, next;
      for (let attempt = 0; attempt < 12; attempt++, step *= 0.5) {
        candidate = xyz.map((value, axis) => value + step * direction[axis]);
        next = evaluate(candidate);
        if (next.energy <= state.energy + 1e-4 * step * slope) break;
        next = null;
      }
      if (!next) break;
      const old = state;
      const previous = xyz;
      xyz = candidate;
      state = evaluate(xyz, true);
      const s = xyz.map((value, axis) => value - previous[axis]);
      const y = state.gradient.map((value, axis) => value - old.gradient[axis]);
      const sy = s.reduce((sum, value, axis) => sum + value * y[axis], 0);
      if (sy > 1e-10) {
        history.push({ s, y, inverse: 1 / sy });
        if (history.length > 5) history.shift();
      }
      if (old.energy - state.energy < 1e-7) break;
    }
  }
  minimize();
  if (state.clashes || !validGeometry(xyz)) {
    function shiftedScore(base, shift, countContacts = false) {
      let clashes = 0;
      const contacts = countContacts ? new Set() : null;
      for (let i = 0; i < atoms.length; i++) {
        if (atoms[i].element === 'H' || atoms[i].element === 'D') continue;
        const x = base[3 * i] + shift[0], y = base[3 * i + 1] + shift[1], z = base[3 * i + 2] + shift[2];
        const cx = Math.floor(x / cell), cy = Math.floor(y / cell), cz = Math.floor(z / cell);
        for (let dx = -1; dx <= 1; dx++) for (let dy = -1; dy <= 1; dy++) for (let dz = -1; dz <= 1; dz++)
          for (const atom of grid.get(cellKey(cx + dx, cy + dy, cz + dz)) || []) {
            const ox = x - atom.x, oy = y - atom.y, oz = z - atom.z;
            const d2 = ox * ox + oy * oy + oz * oz;
            if (d2 >= 5.5 ** 2) continue;
            const coordinated = coordinatesMetal(atom.element, atoms[i].element);
            const limit = coordinated ? 1.75 : radius(atoms[i].element) + radius(atom.element) - 0.6;
            if (d2 < limit * limit) {
              if (!contacts) return { clashes: 1 };
              clashes++;
            }
            if (contacts && (targetId === null || atom.groupId === targetId)) contacts.add(atom.residue);
          }
      }
      return { clashes, contacts: contacts?.size || 0 };
    }
    let clear = null;
    for (const base of [xyz, origin]) {
      if (!validGeometry(base)) continue;
      for (let x = -1; x <= 1; x++) for (let y = -1; y <= 1; y++) for (let z = -1; z <= 1; z++) {
        const length = Math.hypot(x, y, z);
        if (!length) continue;
        const direction = [x / length, y / length, z / length];
        let low = 0, high = 0.5;
        while (high <= 16 && shiftedScore(base, direction.map(value => value * high)).clashes) {
          low = high;
          high *= 2;
        }
        if (high > 16) continue;
        for (let attempt = 0; attempt < 5; attempt++) {
          const mid = (low + high) / 2;
          if (shiftedScore(base, direction.map(value => value * mid)).clashes) low = mid;
          else high = mid;
        }
        const shift = direction.map(value => value * (high + 0.04));
        const score = shiftedScore(base, shift, true);
        if (score.clashes) continue;
        if (!clear || score.contacts > clear.contacts ||
            score.contacts === clear.contacts && high < clear.distance)
          clear = { base, shift, contacts: score.contacts, distance: high };
      }
    }
    if (clear) {
      xyz = clear.base.map((value, index) => value + clear.shift[index % 3]);
      state = evaluate(xyz, true);
      const clearPose = xyz.slice(), clearState = state;
      history.length = 0;
      minimize(32);
      if (state.clashes > 0) { xyz = clearPose; state = clearState; }
    }
  }
  if (state.clashes > before || state.clashes === before && state.energy >= initialEnergy - 0.001) return null;
  if (!validGeometry(xyz)) return null;
  return { positions: Array.from({ length: atoms.length }, (_, i) => [xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]]),
    before, after: state.clashes };
}

function interfaceContacts(atoms, environment, targetId, targetType) {
  const residues = new Set();
  let atomPairs = 0;
  for (const atom of atoms) {
    if (atom.element === 'H' || atom.element === 'D') continue;
    for (const other of environment) {
      if (targetId !== null && other.groupId !== targetId || other.element === 'H' || other.element === 'D') continue;
      const dx = atom.x - other.x, dy = atom.y - other.y, dz = atom.z - other.z;
      if (dx * dx + dy * dy + dz * dz <= 5.5 ** 2) {
        if (targetType === 'ligand' || targetType === 'mixed' && other.groupType === 'ligand') atomPairs++;
        else residues.add(`${other.groupId}|${atom.residue || ''}|${other.residue}`);
      }
    }
  }
  return atomPairs + residues.size;
}

// `budget` is the milliseconds after which no further passes start; `tick` is called between search steps.
export function refineLigand(atoms, bonds, environment, targetId = null, targetType = 'protein', budget = 250, tick = null, designated = []) {
  const target = environment.filter(atom => targetId === null || atom.groupId === targetId);
  let current = atoms, best = null, contacts = interfaceContacts(atoms, target, targetId, targetType);
  let clashes = Infinity;
  const deadline = performance.now() + budget;
  for (let pass = 0; pass < 24; pass++) {
    if (pass && performance.now() >= deadline) break;
    const step = optimizeLigand(current, bonds, environment, targetId, targetType, tick, designated);
    if (!step) break;
    if (pass === 0) clashes = step.before;
    const candidate = current.map((atom, i) => ({ ...atom,
      x: step.positions[i][0], y: step.positions[i][1], z: step.positions[i][2] }));
    const nextContacts = interfaceContacts(candidate, target, targetId, targetType);
    if (step.after > clashes || step.after === clashes && nextContacts <= contacts) break;
    best = { positions: step.positions, before: best?.before ?? step.before, after: step.after };
    current = candidate;
    clashes = step.after;
    contacts = nextContacts;
  }
  return best;
}
