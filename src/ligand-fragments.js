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
  if (kind === 'oh' || kind === 'nh2' || kind === 'carbonyl') {
    const element = kind === 'nh2' ? 'N' : 'O';
    const order = kind === 'carbonyl' ? 2 : 1;
    return add(anchor, element, order, preferred) < 0 ? null : { atoms: nextAtoms, bonds: nextBonds };
  }
  if (kind === 'cooh') {
    const carbon = add(anchor, 'C', 1, preferred);
    if (carbon < 0 || add(carbon, 'O', 2) < 0 || add(carbon, 'O', 1) < 0) return null;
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
