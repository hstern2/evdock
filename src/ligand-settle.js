import { planarizeSp2Geometry } from './ligand-geometry.js';
import { coordinatesMetal, vdwRadius } from './elements.js';

const moved = (a, b) => Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z);

// True when a remembered stereocentre has the opposite handedness to the one recorded for it.
export function hasInvertedStereo(atoms, designated) {
  return designated.some(([j, a, b, c, sign]) => {
    if (![j, a, b, c].every(index => atoms[index])) return false;
    const [u, v, w] = [a, b, c].map(index => [atoms[index].x - atoms[j].x, atoms[index].y - atoms[j].y,
      atoms[index].z - atoms[j].z]);
    return sign * (u[0] * (v[1] * w[2] - v[2] * w[1]) + u[1] * (v[2] * w[0] - v[0] * w[2]) +
      u[2] * (v[0] * w[1] - v[1] * w[0])) < 0;
  });
}

// Clash count with the same definition optimizeLigand reports as before/after: heavy ligand atoms against every
// environment atom closer than the summed vdW radii - 0.6 (1.75 for metal coordination).
export function clashCount(atoms, environment) {
  let count = 0;
  for (const atom of atoms) {
    if (atom.element === 'H' || atom.element === 'D') continue;
    for (const other of environment) {
      const dx = atom.x - other.x, dy = atom.y - other.y, dz = atom.z - other.z;
      const limit = coordinatesMetal(other.element, atom.element) ? 1.75 :
        vdwRadius(atom.element) + vdwRadius(other.element) - 0.6;
      if (dx * dx + dy * dy + dz * dz < limit * limit) count++;
    }
  }
  return count;
}

const withPositions = (atoms, positions) => atoms.map((atom, i) => ({ ...atom,
  x: positions[i][0], y: positions[i][1], z: positions[i][2] }));

// Pocket refinement does not itself keep sp2 centres flat, so a refined pose is not a fixed point of the planarity
// projection that every later click applies first. Alternate the two here until they agree, so the first click
// already returns the pose a second click would leave alone. A projection is only taken when it adds no clashes
// and keeps designated stereochemistry; otherwise the refined pose stands as is.
// `refine(pose)` returns { positions, before, after } or null; the returned `after` always counts the clashes of
// the returned positions.
export function settleRefinement(start, bonds, environment, designated, refine, hasTime = () => true) {
  let result = refine(start);
  if (!result) return null;
  const first = result;
  for (let round = 0; round < 4 && hasTime(); round++) {
    const pose = withPositions(start, result.positions);
    const flat = planarizeSp2Geometry(pose, bonds);
    if (!flat.some((atom, i) => moved(atom, pose[i]) > 1e-6)) break;
    const flatClashes = clashCount(flat, environment);
    if (flatClashes > clashCount(pose, environment) || hasInvertedStereo(flat, designated)) break;
    const next = refine(flat);
    if (!next) {
      result = { positions: flat.map(atom => [atom.x, atom.y, atom.z]), before: first.before, after: flatClashes };
      break;
    }
    result = { positions: next.positions, before: first.before, after: next.after };
  }
  return result;
}
