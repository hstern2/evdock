import { Quaternion, Vector3 } from 'three';
import { addAtomPosition, canGrow } from './ligand-edit.js';

const radii = { C: 1.7, N: 1.55, O: 1.52, S: 1.8, P: 1.8, F: 1.47, CL: 1.75, BR: 1.85, I: 1.98 };
const vector = atom => new Vector3(atom.x, atom.y, atom.z);
const radius = atom => radii[atom.element] || 1.7;
const cell = 6;
const key = point => `${Math.floor(point.x / cell)}|${Math.floor(point.y / cell)}|${Math.floor(point.z / cell)}`;

export function joinLigandPose(aAtoms, aBonds, aIndex, bAtoms, bBonds, bIndex, environment = []) {
  if (!canGrow(aAtoms, aBonds, aIndex, 1, bAtoms[bIndex]?.element) ||
      !canGrow(bAtoms, bBonds, bIndex, 1, aAtoms[aIndex]?.element)) return null;
  const anchor = vector(aAtoms[aIndex]), original = vector(bAtoms[bIndex]);
  const preferred = original.clone().sub(anchor);
  if (preferred.lengthSq() < 1e-6) preferred.set(1, 0, 0);
  preferred.normalize();
  const position = addAtomPosition(aAtoms, aBonds, aIndex, bAtoms[bIndex].element,
    environment, 1, preferred.toArray());
  if (!position) return null;
  const target = new Vector3(...position), axis = target.clone().sub(anchor).normalize();
  const neighbors = bBonds.flatMap(([a, b, order = 1]) => a === bIndex ? [{ index: b, order }] :
    b === bIndex ? [{ index: a, order }] : []);
  const first = neighbors[0];
  const source = first ? vector(bAtoms[first.index]).sub(original).normalize() : null;
  const linear = neighbors.some(item => item.order === 3);
  const planar = neighbors.some(item => item.order === 2 || item.order === 4) ||
    neighbors.length >= 2 && neighbors.reduce((sum, item) => sum + item.order, 0) >= 3;
  const angle = linear ? Math.PI : planar ? 2 * Math.PI / 3 : 109.5 * Math.PI / 180;
  const reference = Math.abs(axis.z) < 0.9 ? new Vector3(0, 0, 1) : new Vector3(0, 1, 0);
  const across = new Vector3().crossVectors(axis, reference).normalize();
  const up = new Vector3().crossVectors(axis, across).normalize();
  const fixed = [...aAtoms, ...environment], grid = new Map();
  for (let i = 0; i < fixed.length; i++) {
    const bucket = key(fixed[i]);
    if (!grid.has(bucket)) grid.set(bucket, []);
    grid.get(bucket).push(i);
  }
  const point = new Vector3();
  function score(atoms) {
    let energy = 0;
    for (let i = 0; i < atoms.length; i++) {
      const atom = atoms[i], base = [Math.floor(atom.x / cell), Math.floor(atom.y / cell), Math.floor(atom.z / cell)];
      for (let x = -1; x <= 1; x++) for (let y = -1; y <= 1; y++) for (let z = -1; z <= 1; z++) {
        for (const j of grid.get(`${base[0] + x}|${base[1] + y}|${base[2] + z}`) || []) {
          if (i === bIndex && j === aIndex) continue;
          const other = fixed[j];
          const distance = Math.hypot(atom.x - other.x, atom.y - other.y, atom.z - other.z);
          const overlap = radius(atom) + radius(other) - 0.6 - distance;
          if (overlap > 0) energy += 25 * overlap * overlap;
          else if (distance < 4.5) energy -= 0.03 * (4.5 - distance);
        }
      }
    }
    const towardA = anchor.clone().sub(target).normalize();
    for (const neighbor of neighbors.slice(1)) {
      const direction = vector(atoms[neighbor.index]).sub(vector(atoms[bIndex])).normalize();
      const delta = direction.dot(towardA) - Math.cos(angle);
      energy += 12 * delta * delta;
    }
    return energy;
  }
  let best = null;
  const turns = first && !linear ? 12 : 1, spins = first && bAtoms.length > 2 ? 4 : 1;
  for (let turn = 0; turn < turns; turn++) {
    const phi = turn * 2 * Math.PI / turns;
    const desired = axis.clone().multiplyScalar(-Math.cos(angle))
      .addScaledVector(across, Math.sin(angle) * Math.cos(phi))
      .addScaledVector(up, Math.sin(angle) * Math.sin(phi));
    const align = first ? new Quaternion().setFromUnitVectors(source, desired) : new Quaternion();
    for (let spin = 0; spin < spins; spin++) {
      const rotation = first ? new Quaternion().setFromAxisAngle(desired, spin * 2 * Math.PI / spins).multiply(align) : align;
      const placed = bAtoms.map(atom => {
        point.copy(vector(atom)).sub(original).applyQuaternion(rotation).add(target);
        return { ...atom, x: point.x, y: point.y, z: point.z };
      });
      const movement = placed.reduce((sum, atom, i) => sum + vector(atom).distanceToSquared(vector(bAtoms[i])), 0) /
        placed.length;
      const energy = score(placed) + 0.01 * movement;
      if (!best || energy < best.energy) best = { atoms: placed, energy };
    }
  }
  return best?.atoms || null;
}
