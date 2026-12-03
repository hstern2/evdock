import { addAtomPosition, canGrow } from './ligand-edit.js';

const radius = { C: 1.7, N: 1.55, O: 1.52, S: 1.8, F: 1.47, CL: 1.75, BR: 1.85 };
const xyz = atom => [atom.x, atom.y, atom.z];
const distance = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const unit = a => a.map(value => value / Math.max(1e-8, Math.hypot(...a)));
export const ringTemplates = {
  phenyl: { elements: ['C', 'C', 'C', 'C', 'C', 'C'], doubles: [1, 3, 5], side: 1.4 },
  pyridine: { elements: ['C', 'C', 'C', 'N', 'C', 'C'], doubles: [1, 3, 5], side: 1.4 },
  pyrimidine: { elements: ['C', 'C', 'N', 'C', 'N', 'C'], doubles: [1, 3, 5], side: 1.4 },
  imidazole: { elements: ['C', 'N', 'C', 'C', 'N'], doubles: [0, 2], side: 1.4 },
  furan: { elements: ['C', 'C', 'C', 'O', 'C'], doubles: [1, 4], side: 1.4 },
  cyclohexyl: { elements: ['C', 'C', 'C', 'C', 'C', 'C'], doubles: [], side: 1.54 }
};

export function standaloneRing(kind, center, right, up, environment = []) {
  const ring = ringTemplates[kind];
  if (!ring) return null;
  const normal = unit(cross(right, up));
  const height = kind === 'cyclohexyl' ? 0.35 : 0;
  const ringRadius = (height ? Math.sqrt(ring.side ** 2 - (2 * height) ** 2) : ring.side) /
    (2 * Math.sin(Math.PI / ring.elements.length));
  const nearby = environment.filter(atom => distance(xyz(atom), center) < 8);
  let best = null;
  for (let turn = 0; turn < 16; turn++) for (const lift of [-0.6, 0, 0.6]) {
    const atoms = ring.elements.map((element, i) => {
      const angle = 2 * Math.PI * (i / ring.elements.length + turn / 16);
      const depth = lift + height * (i % 2 ? -1 : 1);
      const point = center.map((value, axis) => value + ringRadius * Math.cos(angle) * right[axis] +
        ringRadius * Math.sin(angle) * up[axis] + depth * normal[axis]);
      return { x: point[0], y: point[1], z: point[2], element };
    });
    let score = lift * lift * 0.2;
    for (const atom of atoms) for (const other of nearby) {
      const limit = (radius[atom.element] || 1.7) + (radius[other.element] || 1.7) - 0.6;
      const overlap = Math.max(0, limit - distance(xyz(atom), xyz(other)));
      score += overlap * overlap;
    }
    if (!best || score < best.score) best = { atoms, score };
  }
  return { atoms: best.atoms, bonds: ring.elements.map((_, i) =>
    [i, (i + 1) % ring.elements.length, ring.doubles.includes(i) ? 2 : 1]) };
}

export function standaloneGroup(kind, center, right, environment = []) {
  if (!['cooh', 'methoxy', 'acetyl', 'amide', 'cf3'].includes(kind)) return null;
  const direction = unit(right);
  const anchor = { x: center[0] - 1.5 * direction[0], y: center[1] - 1.5 * direction[1],
    z: center[2] - 1.5 * direction[2], element: 'C' };
  const result = buildFragment([anchor], [], 0, kind, environment, direction);
  if (!result) return null;
  const first = xyz(result.atoms[1]);
  const offset = center.map((value, axis) => value - first[axis]);
  return { atoms: result.atoms.slice(1).map(atom => ({ ...atom,
    x: atom.x + offset[0], y: atom.y + offset[1], z: atom.z + offset[2] })),
  bonds: result.bonds.filter(([a, b]) => a !== 0 && b !== 0)
    .map(([a, b, order]) => [a - 1, b - 1, order]) };
}

export function fuseRing(atoms, bonds, a, b, kind, environment = []) {
  const ring = ringTemplates[kind];
  if (!ring || !atoms[a] || !atoms[b] || a === b ||
      !bonds.some(([first, second]) => first === a && second === b || first === b && second === a) ||
      !canGrow(atoms, bonds, a, 1, 'C') || !canGrow(atoms, bonds, b, 1, 'C')) return null;
  const n = ring.elements.length;
  const demand = ring.elements.map((_, i) => 2 + Number(ring.doubles.includes(i)) +
    Number(ring.doubles.includes((i + n - 1) % n)));
  const start = xyz(atoms[a]), end = xyz(atoms[b]);
  const length = distance(start, end);
  if (length < 0.9 || length > 1.8) return null;
  const edge = unit(end.map((value, axis) => value - start[axis]));
  const midpoint = start.map((value, axis) => (value + end[axis]) / 2);
  const attached = [];
  for (const [first, second] of bonds) {
    if (first === a && second !== b || first === b && second !== a) attached.push(atoms[second]);
    if (second === a && first !== b || second === b && first !== a) attached.push(atoms[first]);
  }
  const occupied = [0, 0, 0];
  for (const atom of attached) {
    const delta = xyz(atom).map((value, axis) => value - midpoint[axis]);
    const along = delta.reduce((sum, value, axis) => sum + value * edge[axis], 0);
    for (let axis = 0; axis < 3; axis++) occupied[axis] += delta[axis] - along * edge[axis];
  }
  let outward = occupied.map(value => -value);
  if (Math.hypot(...outward) < 0.1) {
    const reference = Math.abs(edge[2]) < 0.8 ? [0, 0, 1] : [0, 1, 0];
    outward = cross(edge, reference);
  }
  outward = unit(outward);
  const around = unit(cross(edge, outward));
  const nearbyExisting = atoms.filter((atom, i) => i !== a && i !== b && distance(xyz(atom), midpoint) < 8);
  const pocket = environment.filter(atom => distance(xyz(atom), midpoint) < 8);
  const side = ring.side;
  let low = 0.01, high = 2 * Math.PI / (n - 1) - 0.01;
  for (let i = 0; i < 30; i++) {
    const angle = (low + high) / 2;
    const radius = side / (2 * Math.sin(angle / 2));
    const closure = (n - 1) * angle + 2 * Math.asin(Math.min(1, length / (2 * radius)));
    if (closure < 2 * Math.PI) low = angle; else high = angle;
  }
  const step = (low + high) / 2;
  const ringRadius = side / (2 * Math.sin(step / 2));
  const apothem = Math.sqrt(Math.max(0, ringRadius ** 2 - (length / 2) ** 2));
  let best = null;
  for (let templateEdge = 0; templateEdge < n; templateEdge++) for (const direction of [-1, 1]) {
    const template = Array.from({ length: n }, (_, i) =>
      (templateEdge + direction * i + n * n) % n);
    if (ring.elements[template[0]] !== atoms[a].element ||
        ring.elements[template[1]] !== atoms[b].element) continue;
    const orders = [1];
    for (let i = 2; i < n; i++) orders.push(demand[template[i]] - orders[i - 2]);
    if (orders.at(-1) !== 1 || orders.some(order => order < 1 || order > 2)) continue;
    for (let turn = 0; turn < 16; turn++) {
      const angle = turn * 2 * Math.PI / 16;
      const outwardTurn = outward.map((value, axis) => value * Math.cos(angle) + around[axis] * Math.sin(angle));
      const center = midpoint.map((value, axis) => value + apothem * outwardTurn[axis]);
      const placed = [];
      for (let i = 2; i < n; i++) {
        const theta = (i - 1) * step;
        const along = length / 2 * Math.cos(theta) + apothem * Math.sin(theta);
        const across = length / 2 * Math.sin(theta) - apothem * Math.cos(theta);
        const point = center.map((value, axis) => value + along * edge[axis] + across * outwardTurn[axis]);
        placed.push({ x: point[0], y: point[1], z: point[2], element: ring.elements[template[i]] });
      }
      let score = attached.length ? 0.4 * (1 - Math.cos(angle)) : 0;
      for (const atom of placed) {
        for (const other of nearbyExisting) {
          const limit = (radius[atom.element] || 1.7) + (radius[other.element] || 1.7) - 1.1;
          const overlap = Math.max(0, limit - distance(xyz(atom), xyz(other)));
          score += 4 * overlap ** 2;
        }
        for (const other of pocket) {
          const limit = (radius[atom.element] || 1.7) + (radius[other.element] || 1.7) - 0.6;
          const overlap = Math.max(0, limit - distance(xyz(atom), xyz(other)));
          score += 4 * overlap ** 2;
        }
      }
      if (!best || score < best.score) best = { score, placed, orders };
    }
  }
  if (!best) return null;
  const added = best.placed.map((_, i) => atoms.length + i);
  const path = [b, ...added, a];
  return { atoms: [...atoms.map(atom => ({ ...atom })), ...best.placed],
    bonds: [...bonds.map(bond => [...bond]), ...best.orders.map((order, i) => [path[i], path[i + 1], order])] };
}

export function buildFragment(atoms, bonds, anchor, kind, environment = [], preferred = null) {
  const nextAtoms = atoms.map(atom => ({ ...atom })), nextBonds = bonds.map(bond => [...bond]);
  function add(parent, element, order = 1, direction = null) {
    if (!canGrow(nextAtoms, nextBonds, parent, order, element)) return -1;
    const point = addAtomPosition(nextAtoms, nextBonds, parent, element, environment, order, direction);
    if (!point?.every(Number.isFinite)) return -1;
    const index = nextAtoms.length;
    nextAtoms.push({ x: point[0], y: point[1], z: point[2], element });
    nextBonds.push([parent, index, order]);
    return index;
  }
  if (kind === 'cooh' || kind === 'acetyl' || kind === 'amide') {
    const carbon = add(anchor, 'C', 1, preferred);
    const terminal = kind === 'cooh' ? 'O' : kind === 'acetyl' ? 'C' : 'N';
    if (carbon < 0 || add(carbon, 'O', 2) < 0 || add(carbon, terminal, 1) < 0) return null;
    return { atoms: nextAtoms, bonds: nextBonds };
  }
  if (kind === 'methoxy') {
    const oxygen = add(anchor, 'O', 1, preferred);
    if (oxygen < 0 || add(oxygen, 'C') < 0) return null;
    return { atoms: nextAtoms, bonds: nextBonds };
  }
  if (kind === 'cf3') {
    const carbon = add(anchor, 'C', 1, preferred);
    if (carbon < 0 || add(carbon, 'F') < 0 || add(carbon, 'F') < 0 || add(carbon, 'F') < 0) return null;
    return { atoms: nextAtoms, bonds: nextBonds };
  }
  const ring = ringTemplates[kind];
  if (!ring) return null;
  const first = add(anchor, 'C', 1, preferred);
  if (first < 0) return null;
  const direction = unit(xyz(nextAtoms[first]).map((value, axis) => value - xyz(nextAtoms[anchor])[axis]));
  const reference = Math.abs(direction[2]) < 0.85 ? [0, 0, 1] : [0, 1, 0];
  const across = unit(cross(direction, reference));
  const normal = unit(cross(direction, across));
  const height = kind === 'cyclohexyl' ? 0.35 : 0;
  const ringRadius = (height ? Math.sqrt(ring.side ** 2 - (2 * height) ** 2) : ring.side) /
    (2 * Math.sin(Math.PI / ring.elements.length));
  const base = xyz(nextAtoms[first]);
  const existing = nextAtoms.slice(0, first).filter((_, i) => i !== anchor);
  const surroundings = existing.concat(environment.filter(atom => distance(xyz(atom), base) < 8));
  let best = null;
  for (let turn = 0; turn < 16; turn++) {
    const angle = turn * Math.PI / 8;
    const side = across.map((value, axis) => value * Math.cos(angle) + normal[axis] * Math.sin(angle));
    const out = normal.map((value, axis) => value * Math.cos(angle) - across[axis] * Math.sin(angle));
    const center = base.map((value, axis) => value + ringRadius * direction[axis]);
    const placed = Array.from({ length: ring.elements.length - 1 }, (_, offset) => {
      const theta = (offset + 1) * 2 * Math.PI / ring.elements.length;
      const point = center.map((value, axis) => value - ringRadius * Math.cos(theta) * direction[axis] +
        ringRadius * Math.sin(theta) * side[axis] +
        height * (Math.cos(3 * theta) - 1) * out[axis]);
      return { x: point[0], y: point[1], z: point[2], element: ring.elements[offset + 1] };
    });
    let score = 0;
    for (const atom of placed) for (const other of surroundings) {
      const limit = (radius[atom.element] || 1.7) + (radius[other.element] || 1.7) - 0.55;
      const overlap = Math.max(0, limit - distance(xyz(atom), xyz(other)));
      score += overlap * overlap;
    }
    if (!best || score < best.score) best = { placed, score };
  }
  nextAtoms.push(...best.placed);
  for (let offset = 0; offset < ring.elements.length; offset++)
    nextBonds.push([first + offset, first + (offset + 1) % ring.elements.length,
      ring.doubles.includes(offset) ? 2 : 1]);
  return { atoms: nextAtoms, bonds: nextBonds };
}
