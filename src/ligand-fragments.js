import { addAtomPosition, canGrow } from './ligand-edit.js';

const radius = { C: 1.7, N: 1.55, O: 1.52, S: 1.8, F: 1.47, CL: 1.75, BR: 1.85 };
const xyz = atom => [atom.x, atom.y, atom.z];
const distance = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const unit = a => a.map(value => value / Math.max(1e-8, Math.hypot(...a)));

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
  if (kind !== 'phenyl' && kind !== 'cyclohexyl') return null;
  const first = add(anchor, 'C', 1, preferred);
  if (first < 0) return null;
  const direction = unit(xyz(nextAtoms[first]).map((value, axis) => value - xyz(nextAtoms[anchor])[axis]));
  const reference = Math.abs(direction[2]) < 0.85 ? [0, 0, 1] : [0, 1, 0];
  const across = unit(cross(direction, reference));
  const normal = unit(cross(direction, across));
  const aromatic = kind === 'phenyl';
  const height = aromatic ? 0 : 0.35;
  const ringRadius = aromatic ? 1.4 : Math.sqrt(1.54 ** 2 - (2 * height) ** 2);
  const base = xyz(nextAtoms[first]);
  const existing = nextAtoms.slice(0, first).filter((_, i) => i !== anchor);
  const surroundings = existing.concat(environment.filter(atom => distance(xyz(atom), base) < 8));
  let best = null;
  for (let turn = 0; turn < 16; turn++) {
    const angle = turn * Math.PI / 8;
    const side = across.map((value, axis) => value * Math.cos(angle) + normal[axis] * Math.sin(angle));
    const out = normal.map((value, axis) => value * Math.cos(angle) - across[axis] * Math.sin(angle));
    const center = base.map((value, axis) => value + ringRadius * direction[axis]);
    const ring = Array.from({ length: 5 }, (_, offset) => {
      const theta = (offset + 1) * Math.PI / 3;
      const point = center.map((value, axis) => value - ringRadius * Math.cos(theta) * direction[axis] +
        ringRadius * Math.sin(theta) * side[axis] +
        height * (Math.cos(3 * theta) - 1) * out[axis]);
      return { x: point[0], y: point[1], z: point[2], element: 'C' };
    });
    let score = 0;
    for (const atom of ring) for (const other of surroundings) {
      const limit = radius.C + (radius[other.element] || 1.7) - 0.55;
      const overlap = Math.max(0, limit - distance(xyz(atom), xyz(other)));
      score += overlap * overlap;
    }
    if (!best || score < best.score) best = { ring, score };
  }
  nextAtoms.push(...best.ring);
  for (let offset = 0; offset < 6; offset++)
    nextBonds.push([first + offset, first + (offset + 1) % 6, aromatic && offset % 2 ? 2 : 1]);
  return { atoms: nextAtoms, bonds: nextBonds };
}
