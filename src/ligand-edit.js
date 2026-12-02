const covalent = { C: 0.77, N: 0.71, O: 0.66, S: 1.04, P: 1.07, F: 0.57, CL: 1.02, BR: 1.20, I: 1.39 };
const radii = { C: 1.7, N: 1.55, O: 1.52, S: 1.8, P: 1.8, F: 1.47, CL: 1.75, BR: 1.85, I: 1.98 };
const valence = { C: 4, N: 3, O: 2, S: 2, P: 3, F: 1, CL: 1, BR: 1, I: 1 };
const metal = new Set(['ZN', 'MG', 'CA', 'FE', 'MN', 'CU', 'CO', 'NI']);
const xyz = atom => [atom.x, atom.y, atom.z];
const length = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
const bondLength = (a, b) => covalent[a] + covalent[b];

export function canGrow(atoms, bonds, anchor, order = 1, addedElement = 'C') {
  const element = atoms[anchor]?.element;
  const charge = atoms[anchor]?.formalCharge || 0;
  const capacity = element === 'N' && charge > 0 ? 4 : element === 'O' && charge > 0 ? 3 :
    element === 'N' && charge < 0 ? 2 : element === 'O' && charge < 0 ? 1 : valence[element];
  const used = bonds.reduce((sum, [a, b, order = 1]) =>
    sum + (a === anchor || b === anchor ? (order === 4 ? 1.5 : order) : 0), 0);
  return !!capacity && used + order <= capacity && order <= (valence[addedElement] || 0);
}

export function removeAtomComponents(graph, index) {
  if (!Number.isInteger(index) || index < 0 || index >= graph.atoms.length) return null;
  const neighbors = graph.atoms.map(() => []);
  const bonds = graph.bonds.filter(([a, b]) => a !== index && b !== index);
  for (const [a, b] of bonds) { neighbors[a].push(b); neighbors[b].push(a); }
  const seen = new Set([index]), components = [];
  for (let start = 0; start < graph.atoms.length; start++) {
    if (seen.has(start)) continue;
    const indices = [start];
    seen.add(start);
    for (let i = 0; i < indices.length; i++) for (const next of neighbors[indices[i]])
      if (!seen.has(next)) { seen.add(next); indices.push(next); }
    indices.sort((a, b) => a - b);
    components.push(indices);
  }
  components.sort((a, b) => b.length - a.length || a[0] - b[0]);
  return components.map(indices => {
    const remap = new Map(indices.map((old, i) => [old, i]));
    return {
      atoms: indices.map(i => graph.atoms[i]),
      lines: indices.map(i => graph.lines[i]),
      bonds: bonds.flatMap(([a, b, order]) => remap.has(a) && remap.has(b) ?
        [[remap.get(a), remap.get(b), order]] : [])
    };
  });
}

export function canCloseRing(atoms, bonds, start, end, order = 1) {
  if (start === end || !atoms[start] || !atoms[end] || bonds.some(([a, b]) =>
    a === start && b === end || a === end && b === start)) return false;
  if (!canGrow(atoms, bonds, start, order, atoms[end].element) ||
      !canGrow(atoms, bonds, end, order, atoms[start].element)) return false;
  const adjacency = atoms.map(() => []);
  for (const [a, b] of bonds) { adjacency[a].push(b); adjacency[b].push(a); }
  const seen = new Set([start]), queue = [[start, 0]];
  for (const [index, depth] of queue) {
    if (index === end) return depth >= 2;
    for (const next of adjacency[index]) if (!seen.has(next)) {
      seen.add(next); queue.push([next, depth + 1]);
    }
  }
  return false;
}

export function canSetBondOrder(atoms, bonds, start, end, order) {
  if (![1, 2, 3].includes(order) || !bonds.some(([a, b]) =>
    a === start && b === end || a === end && b === start)) return false;
  const others = bonds.filter(([a, b]) => !(a === start && b === end || a === end && b === start));
  return canGrow(atoms, others, start, order, atoms[end].element) &&
    canGrow(atoms, others, end, order, atoms[start].element);
}

export function closeRingGeometry(atoms, bonds, start, end, order = 1, environment = [], replace = false) {
  if (atoms.length > 128 || !(replace ? canSetBondOrder(atoms, bonds, start, end, order) :
    canCloseRing(atoms, bonds, start, end, order))) return null;
  const ideal = bondLength(atoms[start].element, atoms[end].element) -
    (order === 3 ? 0.23 : order === 2 ? 0.12 : 0);
  if (length(xyz(atoms[start]), xyz(atoms[end])) > 4.5) return null;
  const origin = Float64Array.from(atoms.flatMap(atom => xyz(atom)));
  const coords = origin.slice();
  const changed = (a, b) => a === start && b === end || a === end && b === start;
  const edges = replace ? bonds.map(([a, b, old]) => [a, b, changed(a, b) ? order : old]) :
    [...bonds, [start, end, order]];
  const adjacent = atoms.map(() => []);
  const terms = [];
  const excluded = new Set();
  const pairKey = (a, b) => Math.min(a, b) * atoms.length + Math.max(a, b);
  for (const [a, b] of edges) {
    adjacent[a].push(b); adjacent[b].push(a);
    excluded.add(pairKey(a, b));
    terms.push([a, b, changed(a, b) ? ideal : length(xyz(atoms[a]), xyz(atoms[b])), 90]);
  }
  for (let center = 0; center < atoms.length; center++) {
    const ends = adjacent[center];
    for (let a = 0; a < ends.length; a++) for (let b = a + 1; b < ends.length; b++) {
      const i = ends[a], j = ends[b], added = i === start && center === end ||
        i === end && center === start || j === start && center === end || j === end && center === start;
      const angle = order === 3 ? Math.PI : order === 2 || edges.some(([x, y, n]) =>
        n === 2 && (x === center || y === center)) ? 2 * Math.PI / 3 : 109.5 * Math.PI / 180;
      const target = added ? Math.sqrt(length(xyz(atoms[i]), xyz(atoms[center])) ** 2 +
        length(xyz(atoms[j]), xyz(atoms[center])) ** 2 - 2 *
        length(xyz(atoms[i]), xyz(atoms[center])) * length(xyz(atoms[j]), xyz(atoms[center])) * Math.cos(angle)) :
        length(xyz(atoms[i]), xyz(atoms[j]));
      if (!excluded.has(pairKey(i, j))) terms.push([i, j, target, added ? 12 : 20]);
      excluded.add(pairKey(i, j));
    }
  }
  const internal = [];
  for (let i = 0; i < atoms.length; i++) for (let j = i + 1; j < atoms.length; j++)
    if (!excluded.has(pairKey(i, j))) internal.push([i, j,
      (radii[atoms[i].element] || 1.7) + (radii[atoms[j].element] || 1.7) - 0.55]);
  const nearby = environment.filter(atom => Math.min(length(xyz(atom), xyz(atoms[start])),
    length(xyz(atom), xyz(atoms[end]))) < 8);
  function evaluate(withGradient = false) {
    const gradient = withGradient ? new Float64Array(coords.length) : null;
    let energy = 0;
    function pair(i, j, target, strength, repulsive = false) {
      const a = 3 * i, b = 3 * j;
      const dx = coords[a] - coords[b], dy = coords[a + 1] - coords[b + 1], dz = coords[a + 2] - coords[b + 2];
      const d = Math.max(1e-5, Math.hypot(dx, dy, dz)), delta = d - target;
      if (repulsive && delta >= 0) return;
      energy += strength * delta * delta;
      if (gradient) {
        const force = 2 * strength * delta / d;
        gradient[a] += force * dx; gradient[b] -= force * dx;
        gradient[a + 1] += force * dy; gradient[b + 1] -= force * dy;
        gradient[a + 2] += force * dz; gradient[b + 2] -= force * dz;
      }
    }
    for (const term of terms) pair(...term);
    for (const term of internal) pair(...term, 8, true);
    for (let i = 0; i < atoms.length; i++) {
      for (let axis = 0; axis < 3; axis++) {
        const offset = 3 * i + axis, delta = coords[offset] - origin[offset];
        energy += 0.7 * delta * delta;
        if (gradient) gradient[offset] += 1.4 * delta;
      }
      for (const atom of nearby) {
        const dx = coords[3 * i] - atom.x, dy = coords[3 * i + 1] - atom.y, dz = coords[3 * i + 2] - atom.z;
        const d = Math.max(1e-5, Math.hypot(dx, dy, dz));
        const limit = (radii[atoms[i].element] || 1.7) + (radii[atom.element] || 1.7) - 0.6;
        if (d >= limit) continue;
        energy += 25 * (limit - d) ** 2;
        if (gradient) {
          const force = 50 * (d - limit) / d;
          gradient[3 * i] += force * dx;
          gradient[3 * i + 1] += force * dy;
          gradient[3 * i + 2] += force * dz;
        }
      }
    }
    return { energy, gradient };
  }
  let state = evaluate(true);
  for (let iteration = 0; iteration < 300; iteration++) {
    const force = Math.max(...state.gradient.map(Math.abs));
    if (force < 1e-3) break;
    let step = Math.min(0.04, 0.12 / force), next = null;
    for (let attempt = 0; attempt < 10; attempt++, step *= 0.5) {
      for (let i = 0; i < coords.length; i++) coords[i] -= step * state.gradient[i];
      const candidate = evaluate();
      if (candidate.energy < state.energy - 1e-8) { next = candidate; break; }
      for (let i = 0; i < coords.length; i++) coords[i] += step * state.gradient[i];
    }
    if (!next) break;
    if (state.energy - next.energy < 1e-5) break;
    state = evaluate(true);
  }
  const finalDistance = Math.hypot(coords[3 * start] - coords[3 * end],
    coords[3 * start + 1] - coords[3 * end + 1], coords[3 * start + 2] - coords[3 * end + 2]);
  function volume(points, center, a, b, c) {
    const v = index => [0, 1, 2].map(axis => points[3 * index + axis] - points[3 * center + axis]);
    const x = v(a), y = v(b), z = v(c);
    return x[0] * (y[1] * z[2] - y[2] * z[1]) +
      x[1] * (y[2] * z[0] - y[0] * z[2]) + x[2] * (y[0] * z[1] - y[1] * z[0]);
  }
  if (Math.abs(finalDistance - ideal) > 0.15 || bonds.some(([a, b]) => !changed(a, b) &&
    Math.abs(Math.hypot(coords[3 * a] - coords[3 * b], coords[3 * a + 1] - coords[3 * b + 1],
      coords[3 * a + 2] - coords[3 * b + 2]) - length(xyz(atoms[a]), xyz(atoms[b]))) > 0.2) ||
      adjacent.some((allNeighbors, center) => {
        const neighbors = replace ? allNeighbors : allNeighbors.filter(index => !(center === start && index === end ||
          center === end && index === start));
        if (neighbors.length < 3) return false;
        const [a, b, c] = neighbors;
        const before = volume(origin, center, a, b, c);
        return Math.abs(before) > 0.5 && volume(coords, center, a, b, c) * before < 0.2 * before ** 2;
      })) return null;
  return atoms.map((_, i) => [coords[3 * i], coords[3 * i + 1], coords[3 * i + 2]]);
}

export function addAtomPosition(atoms, bonds, anchor, element, environment = [], order = 1, preferred = null) {
  if (!atoms[anchor] || !covalent[element] || !canGrow(atoms, bonds, anchor, order, element)) return null;
  const origin = xyz(atoms[anchor]);
  const neighbors = bonds.flatMap(([a, b, order = 1]) => a === anchor ? [{ index: b, order }] :
    b === anchor ? [{ index: a, order }] : []);
  const bond = bondLength(atoms[anchor].element, element) - (order === 3 ? 0.23 : order === 2 ? 0.12 : 0);
  const planar = order === 2 || neighbors.some(item => item.order === 2 || item.order === 4) ||
    neighbors.length >= 2 && neighbors.reduce((sum, item) => sum + item.order, 0) >= 3;
  const angle = order === 3 || neighbors.some(item => item.order === 3) ? Math.PI :
    planar ? 2 * Math.PI / 3 : 109.5 * Math.PI / 180;
  const angleTerms = neighbors.map(item => {
    const point = xyz(atoms[item.index]);
    const adjacent = length(origin, point);
    return { point, distance: Math.sqrt(bond ** 2 + adjacent ** 2 - 2 * bond * adjacent * Math.cos(angle)) };
  });
  const excluded = new Set([anchor, ...neighbors.map(item => item.index)]);
  const internal = atoms.flatMap((atom, index) => excluded.has(index) ? [] : [atom]);
  const nearby = environment.filter(atom => length(origin, xyz(atom)) < 8);
  function evaluate(point) {
    let energy = 0;
    const gradient = [0, 0, 0];
    function distanceTerm(other, target, strength, repulsive = false) {
      const dx = point[0] - other[0], dy = point[1] - other[1], dz = point[2] - other[2];
      const distance = Math.max(1e-5, Math.hypot(dx, dy, dz));
      const delta = distance - target;
      if (repulsive && delta >= 0) return;
      energy += strength * delta * delta;
      const slope = 2 * strength * delta / distance;
      gradient[0] += slope * dx; gradient[1] += slope * dy; gradient[2] += slope * dz;
    }
    distanceTerm(origin, bond, 75);
    for (const term of angleTerms) distanceTerm(term.point, term.distance, 18);
    for (const atom of internal) distanceTerm(xyz(atom), (radii[element] + (radii[atom.element] || 1.7)) - 0.55, 18, true);
    for (const atom of nearby) {
      const coordinated = metal.has(atom.element) && ['N', 'O', 'S'].includes(element);
      distanceTerm(xyz(atom), coordinated ? 1.75 : radii[element] + (radii[atom.element] || 1.7) - 0.6, 28, true);
    }
    return { energy, gradient };
  }
  let best = null;
  for (let seed = preferred ? -2 : neighbors.length === 1 ? -1 : 0; seed < 64; seed++) {
    const z = 1 - 2 * (seed + 0.5) / 64;
    const turn = seed * Math.PI * (3 - Math.sqrt(5));
    const r = Math.sqrt(1 - z * z);
    const direction = seed === -2 ? preferred : seed === -1 && neighbors.length === 1 ?
      origin.map((value, axis) => (value - xyz(atoms[neighbors[0].index])[axis]) /
        Math.max(1e-6, length(origin, xyz(atoms[neighbors[0].index])))) :
      [r * Math.cos(turn), r * Math.sin(turn), z];
    let point = origin.map((value, axis) => value + bond * direction[axis]);
    let state = evaluate(point);
    for (let iteration = 0; iteration < 60; iteration++) {
      const force = Math.hypot(...state.gradient);
      if (force < 1e-4) break;
      let step = Math.min(0.04, 0.2 / force), next = null;
      for (let attempt = 0; attempt < 8; attempt++, step *= 0.5) {
        const candidate = point.map((value, axis) => value - step * state.gradient[axis]);
        const score = evaluate(candidate);
        if (score.energy < state.energy - 1e-8) { next = { point: candidate, score }; break; }
      }
      if (!next) break;
      point = next.point; state = next.score;
    }
    const delta = point.map((value, axis) => value - origin[axis]);
    const distance = Math.hypot(...delta);
    const alignment = preferred ? delta.reduce((sum, value, axis) => sum + value * preferred[axis], 0) / distance : 0;
    const score = state.energy + (preferred ? 2 * (1 - alignment) : 0);
    if (!best || score < best.score - 1e-6) best = { point, score };
  }
  return best?.point || null;
}

export function ligandSdf(atoms, bonds, name = 'Ligand') {
  if (!atoms.length || atoms.length > 999 || bonds.length > 999) throw new Error('Ligand size exceeds SDF limits.');
  const lines = [name, 'EvDock', '',
    `${String(atoms.length).padStart(3)}${String(bonds.length).padStart(3)}  0  0  0  0            999 V2000`];
  for (const atom of atoms) lines.push(
    `${atom.x.toFixed(4).padStart(10)}${atom.y.toFixed(4).padStart(10)}${atom.z.toFixed(4).padStart(10)} ${(atom.element[0] + atom.element.slice(1).toLowerCase()).padEnd(3)} 0  0  0  0  0  0  0  0  0  0  0  0`
  );
  for (const [a, b, order = 1] of bonds)
    lines.push(`${String(a + 1).padStart(3)}${String(b + 1).padStart(3)}${String(order).padStart(3)}  0  0  0  0`);
  const charged = atoms.flatMap((atom, index) => atom.formalCharge ? [[index + 1, atom.formalCharge]] : []);
  for (let i = 0; i < charged.length; i += 8) {
    const block = charged.slice(i, i + 8);
    lines.push(`M  CHG${String(block.length).padStart(3)}${block.map(([index, charge]) =>
      `${String(index).padStart(4)}${String(charge).padStart(4)}`).join('')}`);
  }
  return lines.concat('M  END', '$$$$', '').join('\n');
}
