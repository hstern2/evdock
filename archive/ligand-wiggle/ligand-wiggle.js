const radii = { H: 1.2, C: 1.7, N: 1.55, O: 1.52, S: 1.8, P: 1.8, F: 1.47, CL: 1.75, BR: 1.85, I: 1.98 };
const radius = element => radii[element] || 1.7;
const metals = new Set(['ZN', 'MG', 'CA', 'FE', 'MN', 'CU', 'CO', 'NI']);
const cell = 7;
const key = (x, y, z) => x >= -1024 && x < 1024 && y >= -1024 && y < 1024 && z >= -1024 && z < 1024 ?
  (x + 1024) * 4194304 + (y + 1024) * 2048 + z + 1024 : `${x}|${y}|${z}`;

function grid(atoms) {
  const cells = new Map();
  for (const atom of atoms) {
    const index = key(Math.floor(atom.x / cell), Math.floor(atom.y / cell), Math.floor(atom.z / cell));
    if (!cells.has(index)) cells.set(index, []);
    cells.get(index).push(atom);
  }
  return cells;
}

function rotatableBonds(bonds, count) {
  const neighbors = Array.from({ length: count }, () => []);
  for (const [a, b] of bonds) {
    if (a === b || a < 0 || b < 0 || a >= count || b >= count) continue;
    neighbors[a].push(b);
    neighbors[b].push(a);
  }
  const flexible = [];
  for (const [first, second, order = 1] of bonds) {
    if (order !== 1) continue;
    const seen = new Set([second]), stack = [second];
    while (stack.length) {
      const atom = stack.pop();
      for (const next of neighbors[atom]) {
        if (atom === second && next === first || atom === first && next === second || seen.has(next)) continue;
        seen.add(next);
        stack.push(next);
      }
    }
    if (seen.has(first) || seen.size < 2 || seen.size > count - 2) continue;
    const side = seen.size <= count / 2 ? [...seen] : Array.from({ length: count }, (_, i) => i).filter(i => !seen.has(i));
    flexible.push({ a: seen.size <= count / 2 ? first : second, b: seen.size <= count / 2 ? second : first, side });
  }
  const excluded = neighbors.map((adjacent, i) => {
    const close = new Set([i, ...adjacent]);
    for (const j of adjacent) for (const k of neighbors[j]) close.add(k);
    return close;
  });
  return { flexible, excluded };
}

function turnPoint(point, center, axis, angle) {
  const [x, y, z] = point.map((value, i) => value - center[i]);
  const [u, v, w] = axis, c = Math.cos(angle), s = Math.sin(angle), dot = u * x + v * y + w * z;
  return [center[0] + x * c + (v * z - w * y) * s + u * dot * (1 - c),
    center[1] + y * c + (w * x - u * z) * s + v * dot * (1 - c),
    center[2] + z * c + (u * y - v * x) * s + w * dot * (1 - c)];
}

export function wiggleLigand(atoms, bonds, environment, random = Math.random) {
  if (!atoms.length) return null;
  const original = atoms.map(atom => [atom.x, atom.y, atom.z]);
  const { flexible, excluded } = rotatableBonds(bonds, atoms.length);
  const surroundings = grid(environment);
  const heavy = atoms.map((atom, i) => atom.element === 'H' || atom.element === 'D' ? -1 : i).filter(i => i >= 0);
  const center = points => {
    const sum = [0, 0, 0];
    for (const i of heavy.length ? heavy : points.map((_, i) => i))
      for (let axis = 0; axis < 3; axis++) sum[axis] += points[i][axis];
    return sum.map(value => value / (heavy.length || points.length));
  };
  function penalty(points) {
    let energy = 0, clashes = 0;
    for (let i = 0; i < points.length; i++) {
      if (atoms[i].element === 'H' || atoms[i].element === 'D') continue;
      const [x, y, z] = points[i];
      const cx = Math.floor(x / cell), cy = Math.floor(y / cell), cz = Math.floor(z / cell);
      for (let dx = -1; dx <= 1; dx++) for (let dy = -1; dy <= 1; dy++) for (let dz = -1; dz <= 1; dz++)
        for (const atom of surroundings.get(key(cx + dx, cy + dy, cz + dz)) || []) {
          const ox = x - atom.x, oy = y - atom.y, oz = z - atom.z;
          const d2 = ox * ox + oy * oy + oz * oz;
          const coordinated = metals.has(atom.element) && ['N', 'O', 'S'].includes(atoms[i].element);
          const limit = coordinated ? 1.75 : radius(atoms[i].element) + radius(atom.element) - 0.6;
          if (d2 < limit * limit) {
            energy += 12 * (limit - Math.sqrt(d2)) ** 2;
            clashes++;
          }
        }
      for (let j = i + 1; j < points.length; j++) {
        if (excluded[i].has(j) || atoms[j].element === 'H' || atoms[j].element === 'D') continue;
        const d = Math.hypot(x - points[j][0], y - points[j][1], z - points[j][2]);
        const limit = radius(atoms[i].element) + radius(atoms[j].element) - 0.65;
        if (d < limit) {
          energy += 12 * (limit - d) ** 2;
          clashes++;
        }
      }
    }
    return { energy, clashes };
  }
  let current = original, currentScore = penalty(original), accepted = 0;
  for (let step = 0; step < 64; step++) {
    const trial = current.map(point => [...point]);
    if (flexible.length && random() < 0.7) {
      const bond = flexible[Math.floor(random() * flexible.length)];
      const a = trial[bond.a], b = trial[bond.b];
      const axis = b.map((value, i) => value - a[i]), length = Math.hypot(...axis);
      if (length < 1e-6) continue;
      const unit = axis.map(value => value / length), angle = (random() - 0.5) * 0.5;
      for (const i of bond.side) trial[i] = turnPoint(trial[i], b, unit, angle);
    } else {
      const pivot = center(trial), axis = [random() - 0.5, random() - 0.5, random() - 0.5];
      const length = Math.hypot(...axis) || 1, unit = axis.map(value => value / length);
      const angle = (random() - 0.5) * 0.12;
      const shift = [random() - 0.5, random() - 0.5, random() - 0.5].map(value => value * 0.24);
      for (let i = 0; i < trial.length; i++) trial[i] = turnPoint(trial[i], pivot, unit, angle).map((value, axis) => value + shift[axis]);
    }
    if (heavy.some(i => Math.hypot(...trial[i].map((value, axis) => value - original[i][axis])) > 1.8)) continue;
    const score = penalty(trial);
    if (score.clashes > currentScore.clashes ||
        score.clashes === currentScore.clashes && score.energy > currentScore.energy &&
        random() >= Math.exp((currentScore.energy - score.energy) / 0.2)) continue;
    current = trial;
    currentScore = score;
    accepted++;
  }
  if (!accepted || Math.max(...current.map((point, i) => Math.hypot(...point.map((value, axis) => value - original[i][axis])))) < 0.01) return null;
  return { positions: current, accepted, clashes: currentScore.clashes };
}
