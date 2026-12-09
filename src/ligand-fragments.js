import { addAtomPosition, canChangeAtom, canGrow } from './ligand-edit.js';
import { aromaticCycles } from './ligand-geometry.js';

const radius = { C: 1.7, N: 1.55, O: 1.52, S: 1.8, F: 1.47, CL: 1.75, BR: 1.85 };
const xyz = atom => [atom.x, atom.y, atom.z];
const distance = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const unit = a => a.map(value => value / Math.max(1e-8, Math.hypot(...a)));
const pegStartsAtCarbon = element => ['O', 'N', 'S'].includes(element);
export function pegUnitsForDistance(distance, anchorElement = 'O') {
  const firstBond = pegStartsAtCarbon(anchorElement) ? 0 : 1.2;
  return Math.max(1, Math.round((distance - firstBond) / 3.5));
}
export function pegFragment(atoms, bonds, anchor, preferred, repeats, preferredSide = null, path = null, target = null) {
  if (!atoms[anchor] || !Number.isInteger(repeats) || repeats < 1) return null;
  const result = { atoms: atoms.map(atom => ({ ...atom })), bonds: bonds.map(bond => [...bond]) };
  const axis = unit(preferred || [1, 0, 0]);
  const reference = Math.abs(axis[2]) < 0.85 ? [0, 0, 1] : [0, 1, 0];
  const sideAlongAxis = preferredSide?.reduce((sum, value, i) => sum + value * axis[i], 0);
  const projectedSide = preferredSide?.map((value, i) => value - axis[i] * sideAlongAxis);
  const side = projectedSide && Math.hypot(...projectedSide) > 1e-4 ?
    unit(projectedSide) : unit(cross(axis, reference));
  const sequence = [
    ...(pegStartsAtCarbon(atoms[anchor].element) ? [] : ['O']),
    ...Array.from({ length: repeats }, () => ['C', 'C', 'O']).flat()
  ];
  if (target !== null) {
    if (!atoms[target] || target === anchor) return null;
    if (pegStartsAtCarbon(atoms[target].element)) sequence.pop();
  }
  const route = path?.length > 1 ? [xyz(atoms[anchor]), ...path.slice(1)] : null;
  const lengths = route?.slice(1).map((point, i) => distance(point, route[i]));
  const total = lengths?.reduce((sum, value) => sum + value, 0) || 0;
  const covalent = { C: 0.77, N: 0.71, O: 0.66, S: 1.04, P: 1.07, F: 0.57, CL: 1.02, BR: 1.20, I: 1.39 };
  let parent = anchor, previousAngle = 35 * Math.PI / 180;
  for (let i = 0; i < sequence.length; i++) {
    const element = sequence[i];
    if (i === 0 && !canGrow(result.atoms, result.bonds, parent, 1, element)) return null;
    const angle = i ? (result.atoms[parent].element === 'O' ? 75.5 : 70.5) * Math.PI / 180 - previousAngle : previousAngle;
    const length = (covalent[result.atoms[parent].element] || 0.77) + covalent[element];
    const start = result.atoms[parent], sign = i % 2 ? -1 : 1;
    let next = { element,
      x: start.x + length * (axis[0] * Math.cos(angle) + side[0] * sign * Math.sin(angle)),
      y: start.y + length * (axis[1] * Math.cos(angle) + side[1] * sign * Math.sin(angle)),
      z: start.z + length * (axis[2] * Math.cos(angle) + side[2] * sign * Math.sin(angle)) };
    if (route && total > 0.01) {
      const progress = total * (i + 1) / (sequence.length + (target === null ? 0 : 1));
      let walked = 0, segment = 0;
      while (segment < lengths.length - 1 && walked + lengths[segment] < progress)
        walked += lengths[segment++];
      const tangent = unit(route[segment + 1].map((value, j) => value - route[segment][j]));
      const center = route[segment].map((value, j) => value + tangent[j] *
        Math.min(1, (progress - walked) / Math.max(lengths[segment], 1e-8)) * lengths[segment]);
      const projection = side.reduce((sum, value, j) => sum + value * tangent[j], 0);
      const transverse = side.map((value, j) => value - projection * tangent[j]);
      const normal = Math.hypot(...transverse) > 0.1 ? unit(transverse) :
        unit(cross(tangent, Math.abs(tangent[2]) < 0.85 ? [0, 0, 1] : [0, 1, 0]));
      next = { element, x: center[0] + sign * 0.45 * normal[0],
        y: center[1] + sign * 0.45 * normal[1], z: center[2] + sign * 0.45 * normal[2] };
    }
    const index = result.atoms.length;
    result.atoms.push(next);
    result.bonds.push([parent, index, 1]);
    parent = index;
    previousAngle = angle;
  }
  if (target !== null) {
    if (!canGrow(result.atoms, result.bonds, target, 1, result.atoms[parent].element)) return null;
    result.bonds.push([parent, target, 1]);
  }
  return result;
}
export const ringTemplates = {
  phenyl: { elements: ['C', 'C', 'C', 'C', 'C', 'C'], doubles: [1, 3, 5], side: 1.4 },
  pyridine: { elements: ['C', 'C', 'C', 'N', 'C', 'C'], doubles: [1, 3, 5], side: 1.4 },
  pyrimidine: { elements: ['C', 'C', 'N', 'C', 'N', 'C'], doubles: [1, 3, 5], side: 1.4 },
  imidazole: { elements: ['C', 'N', 'C', 'C', 'N'], doubles: [0, 2], side: 1.4 },
  furan: { elements: ['C', 'C', 'C', 'O', 'C'], doubles: [1, 4], side: 1.4 },
  thiophene: { elements: ['C', 'C', 'C', 'S', 'C'], doubles: [1, 4], side: 1.42 },
  cyclopentyl: { elements: ['C', 'C', 'C', 'C', 'C'], doubles: [], side: 1.54 },
  cyclohexyl: { elements: ['C', 'C', 'C', 'C', 'C', 'C'], doubles: [], side: 1.54 },
  piperidine: { elements: ['C', 'C', 'C', 'N', 'C', 'C'], doubles: [], side: 1.52 },
  morpholine: { elements: ['C', 'C', 'O', 'C', 'C', 'N'], doubles: [], side: 1.5 }
};

export function standaloneBond(center, right, up, environment = [], preferred = null) {
  if (preferred) return { atoms: [0, 1].map(index => {
    const point = center.map((value, axis) => value + index * 1.54 * preferred[axis]);
    return { x: point[0], y: point[1], z: point[2], element: 'C' };
  }), bonds: [[0, 1, 1]] };
  const nearby = environment.filter(atom => distance(xyz(atom), center) < 8);
  const normal = unit(cross(right, up));
  let best = null;
  for (let turn = 0; turn < 16; turn++) for (const lift of [-0.5, 0, 0.5]) {
    const angle = turn * Math.PI / 8;
    const direction = right.map((value, axis) => value * Math.cos(angle) + up[axis] * Math.sin(angle));
    const atoms = [-1, 1].map(sign => {
      const point = center.map((value, axis) => value + sign * 0.77 * direction[axis] + lift * normal[axis]);
      return { x: point[0], y: point[1], z: point[2], element: 'C' };
    });
    let score = 0.1 * (1 - Math.cos(angle)) + 0.2 * lift * lift;
    for (const atom of atoms) for (const other of nearby) {
      const overlap = Math.max(0, 2.8 - distance(xyz(atom), xyz(other)));
      score += 4 * overlap * overlap;
    }
    if (!best || score < best.score) best = { atoms, score };
  }
  return { atoms: best.atoms, bonds: [[0, 1, 1]] };
}

export function standaloneFragment(kind, center, right, up, environment = [], preferred = null, repeats = 1, pegSide = null) {
  if (kind === 'bond') return standaloneBond(center, right, up, environment, preferred);
  if (kind === 'peg') return pegFragment([
    { x: center[0], y: center[1], z: center[2], element: 'O' }
  ], [], 0, preferred || right, repeats, pegSide || up);
  if (ringTemplates[kind]) return standaloneRing(kind, center, right, up, environment);
  const root = { x: center[0], y: center[1], z: center[2],
    element: kind === 'methoxy' ? 'O' : kind === 'cf3' || kind === 'cooh' ||
      kind === 'acetyl' || kind === 'amide' ? 'C' : kind };
  if (['C', 'N', 'O', 'S', 'F', 'CL', 'BR', 'P', 'I'].includes(kind))
    return { atoms: [root], bonds: [] };
  if (['cf3', 'cooh', 'methoxy', 'acetyl', 'amide'].includes(kind))
    return buildFragment([root], [], 0, kind, environment, null, true);
  return null;
}

export function standaloneRing(kind, center, right, up, environment = []) {
  const ring = ringTemplates[kind];
  if (!ring) return null;
  const normal = unit(cross(right, up));
  const height = ['cyclohexyl', 'piperidine', 'morpholine'].includes(kind) ? 0.35 :
    kind === 'cyclopentyl' ? 0.35 : 0;
  const ringRadius = (height ? Math.sqrt(ring.side ** 2 - (2 * height) ** 2) : ring.side) /
    (2 * Math.sin(Math.PI / ring.elements.length));
  const nearby = environment.filter(atom => distance(xyz(atom), center) < 8);
  let best = null;
  for (let turn = 0; turn < 16; turn++) for (const lift of [-0.6, 0, 0.6]) {
    const atoms = ring.elements.map((element, i) => {
      const angle = 2 * Math.PI * (i / ring.elements.length + turn / 16);
      const depth = lift + (kind === 'cyclopentyl' ? height * Math.cos(4 * Math.PI * i / 5) :
        height * (i % 2 ? -1 : 1));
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
  const sharedAromatic = ring.doubles.length && aromaticCycles(atoms, bonds).find(cycle =>
    cycle.some((index, i) => index === a && cycle[(i + 1) % cycle.length] === b ||
      index === b && cycle[(i + 1) % cycle.length] === a));
  const attached = [];
  const neighborsA = [], neighborsB = [];
  for (const [first, second] of bonds) {
    if (first === a && second !== b || second === a && first !== b)
      neighborsA.push(atoms[first === a ? second : first]);
    if (first === b && second !== a || second === b && first !== a)
      neighborsB.push(atoms[first === b ? second : first]);
  }
  attached.push(...neighborsA, ...neighborsB);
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
  if (sharedAromatic) {
    const [first, second, third] = sharedAromatic.slice(0, 3).map(i => xyz(atoms[i]));
    const normal = unit(cross(second.map((value, axis) => value - first[axis]),
      third.map((value, axis) => value - first[axis])));
    const depth = outward.reduce((sum, value, axis) => sum + value * normal[axis], 0);
    outward = outward.map((value, axis) => value - depth * normal[axis]);
    if (Math.hypot(...outward) < 0.1) outward = cross(normal, edge);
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
  const turns = sharedAromatic ? [0] : Array.from({ length: 16 }, (_, i) => i);
  let best = null;
  for (let templateEdge = 0; templateEdge < n; templateEdge++) for (const direction of [-1, 1]) {
    const template = Array.from({ length: n }, (_, i) =>
      (templateEdge + direction * i + n * n) % n);
    if (ring.elements[template[0]] !== atoms[a].element ||
        ring.elements[template[1]] !== atoms[b].element) continue;
    const orders = [1];
    for (let i = 2; i < n; i++) orders.push(demand[template[i]] - orders[i - 2]);
    if (orders.at(-1) !== 1 || orders.some(order => order < 1 || order > 2)) continue;
    for (const turn of turns) for (const pucker of ring.doubles.length ? [0] : [-0.4, 0.4]) {
      const angle = turn * 2 * Math.PI / 16;
      const outwardTurn = outward.map((value, axis) => value * Math.cos(angle) + around[axis] * Math.sin(angle));
      const normal = unit(cross(edge, outwardTurn));
      const center = midpoint.map((value, axis) => value + apothem * outwardTurn[axis]);
      const placed = [];
      for (let i = 2; i < n; i++) {
        const theta = (i - 1) * step;
        const along = length / 2 * Math.cos(theta) + apothem * Math.sin(theta);
        const across = length / 2 * Math.sin(theta) - apothem * Math.cos(theta);
        const point = center.map((value, axis) => value + along * edge[axis] + across * outwardTurn[axis] +
          pucker * (i % 2 ? 1 : -1) * normal[axis]);
        placed.push({ x: point[0], y: point[1], z: point[2], element: ring.elements[template[i]] });
      }
      let score = attached.length ? 0.4 * (1 - Math.cos(angle)) : 0;
      for (const [junction, newAtom, neighbors] of [[atoms[a], placed.at(-1), neighborsA],
        [atoms[b], placed[0], neighborsB]]) {
        const addedDirection = unit(xyz(newAtom).map((value, axis) => value - xyz(junction)[axis]));
        for (const neighbor of neighbors) {
          const existingDirection = unit(xyz(neighbor).map((value, axis) => value - xyz(junction)[axis]));
          const cosine = addedDirection.reduce((sum, value, axis) => sum + value * existingDirection[axis], 0);
          score += 2 * (cosine + (ring.doubles.length ? 0.5 : 1 / 3)) ** 2;
        }
      }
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

export function buildFragment(atoms, bonds, anchor, kind, environment = [], preferred = null, replaceRoot = false, repeats = 1, pegSide = null) {
  if (kind === 'peg') return pegFragment(atoms, bonds, anchor, preferred, repeats, pegSide);
  const nextAtoms = atoms.map(atom => ({ ...atom })), nextBonds = bonds.map(bond => [...bond]);
  const rootElement = kind === 'methoxy' ? 'O' : 'C';
  if (replaceRoot) {
    if (!['cooh', 'methoxy', 'acetyl', 'amide', 'cf3'].includes(kind) ||
        !canChangeAtom(nextAtoms, nextBonds, anchor, rootElement)) return null;
    nextAtoms[anchor].element = rootElement;
    nextAtoms[anchor].formalCharge = 0;
  }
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
    const carbon = replaceRoot ? anchor : add(anchor, 'C', 1, preferred);
    const terminal = kind === 'cooh' ? 'O' : kind === 'acetyl' ? 'C' : 'N';
    if (carbon < 0 || add(carbon, 'O', 2) < 0 || add(carbon, terminal, 1) < 0) return null;
    return { atoms: nextAtoms, bonds: nextBonds };
  }
  if (kind === 'methoxy') {
    const oxygen = replaceRoot ? anchor : add(anchor, 'O', 1, preferred);
    if (oxygen < 0 || add(oxygen, 'C') < 0) return null;
    return { atoms: nextAtoms, bonds: nextBonds };
  }
  if (kind === 'cf3') {
    const carbon = replaceRoot ? anchor : add(anchor, 'C', 1, preferred);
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
  const height = ['cyclohexyl', 'piperidine', 'morpholine'].includes(kind) ? 0.35 :
    kind === 'cyclopentyl' ? 0.2 : 0;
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
