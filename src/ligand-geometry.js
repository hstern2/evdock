import { idealBondLength, vdwRadius } from './elements.js';
import { minimizeLbfgs } from './lbfgs.js';
const radians = Math.PI / 180;
const pairKey = (a, b) => a < b ? `${a}:${b}` : `${b}:${a}`;
const volume = (xyz, a, b, c, d) => {
  const ax = xyz[3 * b] - xyz[3 * a], ay = xyz[3 * b + 1] - xyz[3 * a + 1], az = xyz[3 * b + 2] - xyz[3 * a + 2];
  const bx = xyz[3 * c] - xyz[3 * a], by = xyz[3 * c + 1] - xyz[3 * a + 1], bz = xyz[3 * c + 2] - xyz[3 * a + 2];
  const cx = xyz[3 * d] - xyz[3 * a], cy = xyz[3 * d + 1] - xyz[3 * a + 1], cz = xyz[3 * d + 2] - xyz[3 * a + 2];
  return ax * (by * cz - bz * cy) + ay * (bz * cx - bx * cz) + az * (bx * cy - by * cx);
};

export function aromaticCycles(atoms, bonds) {
  const graph = atoms.map(() => []), doubleCount = atoms.map(() => 0), piCount = atoms.map(() => 0);
  for (const [a, b, order = 1] of bonds) {
    if (!graph[a] || !graph[b] || a === b) continue;
    graph[a].push([b, order]); graph[b].push([a, order]);
    if (order >= 2) {
      doubleCount[a]++; doubleCount[b]++;
      // Double bonds to carbon or nitrogen keep a ring atom in the π system (C=O does not).
      if (['C', 'N'].includes(atoms[b].element)) piCount[a]++;
      if (['C', 'N'].includes(atoms[a].element)) piCount[b]++;
    }
  }
  // Hückel count as RDKit does it: a ring is aromatic with 6 π electrons. Atoms with a double bond to C or N give 1,
  // a carbonyl carbon 0, and a lone-pair donor (pyrrole N, furan O, thiophene S) 2; anything else rules it out.
  const contribution = i => {
    if (doubleCount[i]) return piCount[i] ? 1 : atoms[i].element === 'C' ? 0 : null;
    const { element } = atoms[i];
    return element === 'N' && graph[i].length >= 2 || ['O', 'S'].includes(element) && graph[i].length === 2 ? 2 : null;
  };
  const aromaticElectrons = path => {
    let total = 0;
    for (const i of path) { const value = contribution(i); if (value === null) return 0; total += value; }
    return total;
  };
  const found = new Map();
  // Bond lengths stand in for missing bond orders only when no bond order above 1 is recorded at all.
  const ordersMissing = !bonds.some(([, , order = 1]) => order >= 2);
  for (let start = 0; start < atoms.length; start++) {
    const walk = (path, doubleBonds) => {
      const last = path.at(-1);
      for (const [next, order] of graph[last]) {
        if (next === start && path.length >= 5 && path.length <= 6) {
          const count = doubleBonds + (order >= 2);
          const lengths = path.map((index, i) => {
            const a = atoms[index], b = atoms[path[(i + 1) % path.length]];
            return Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z);
          }).sort((a, b) => a - b);
          // Bond orders may be missing, so a six-ring of short C/N bonds also counts as aromatic.
          // Rings with O or S (dioxane, morpholine) cannot be six-membered aromatics.
          const shortRing = ordersMissing && path.length === 6 && lengths[2] < 1.47 && lengths[0] > 1.2 &&
            path.every(i => atoms[i].element === 'C' || atoms[i].element === 'N');
          if (ordersMissing ? count < 2 && !shortRing || !shortRing &&
              path.some(i => atoms[i].element === 'C' && !doubleCount[i]) : aromaticElectrons(path) !== 6) continue;
          const key = [...path].sort((a, b) => a - b).join(':');
          if (!found.has(key)) found.set(key, path);
        } else if (next > start && path.length < 6 && !path.includes(next))
          walk([...path, next], doubleBonds + (order >= 2));
      }
    };
    walk([start], 0);
  }
  return [...found.values()];
}

// A closed trivalent carbon cage has no degree-two rim. Peeling that rim
// distinguishes curved fullerenes from ordinary flat fused aromatic sheets.
export function curvedCageAtoms(atoms, bonds) {
  const neighbors = atoms.map(() => []);
  for (const [a, b] of bonds) if (a !== b && atoms[a]?.element === 'C' && atoms[b]?.element === 'C') {
    neighbors[a].push(b); neighbors[b].push(a);
  }
  const degree = neighbors.map(list => list.length);
  const queue = degree.flatMap((value, i) => value > 0 && value < 3 ? [i] : []);
  for (let head = 0; head < queue.length; head++) {
    const i = queue[head];
    if (degree[i] >= 3 || degree[i] === 0) continue;
    degree[i] = 0;
    for (const j of neighbors[i]) if (degree[j] > 0 && --degree[j] > 0 && degree[j] < 3) queue.push(j);
  }
  const cage = new Set(), seen = new Set();
  for (let i = 0; i < atoms.length; i++) {
    if (degree[i] < 3 || seen.has(i)) continue;
    const component = [i]; seen.add(i);
    for (const vertex of component) for (const next of neighbors[vertex])
      if (degree[next] >= 3 && !seen.has(next)) { seen.add(next); component.push(next); }
    if (component.length >= 20) for (const index of component) cage.add(index);
  }
  return cage;
}

export function hasDistortedAromaticBonds(atoms, bonds, tolerance = 0.06) {
  const cage = curvedCageAtoms(atoms, bonds);
  const edges = new Set(aromaticCycles(atoms, bonds).flatMap(cycle => cycle.map((index, i) =>
    pairKey(index, cycle[(i + 1) % cycle.length]))));
  return bonds.some(([a, b]) => !(cage.has(a) && cage.has(b)) && edges.has(pairKey(a, b)) &&
    Math.abs(Math.hypot(atoms[a].x - atoms[b].x, atoms[a].y - atoms[b].y, atoms[a].z - atoms[b].z) -
      idealBondLength(atoms[a].element, atoms[b].element, 4, true)) > tolerance);
}

export function hasDistortedBondLengths(atoms, bonds, tolerance = 0.08) {
  const cage = curvedCageAtoms(atoms, bonds);
  const aromaticEdges = new Set(aromaticCycles(atoms, bonds).flatMap(cycle =>
    cycle.map((index, i) => pairKey(index, cycle[(i + 1) % cycle.length]))));
  for (const [a, b, order = 1] of bonds) {
    if (!atoms[a] || !atoms[b] || cage.has(a) && cage.has(b)) continue;
    const key = pairKey(a, b);
    const ideal = idealBondLength(atoms[a].element, atoms[b].element, order, aromaticEdges.has(key));
    if (Math.abs(Math.hypot(atoms[a].x - atoms[b].x, atoms[a].y - atoms[b].y,
      atoms[a].z - atoms[b].z) - ideal) > tolerance) return true;
  }
  return false;
}

function planarBonds(atoms, bonds) {
  const carbonyl = new Set();
  const result = [];
  for (const [a, b, order] of bonds) {
    if (order === 2 || order === 4) result.push([a, b]);
    if (order === 2 && atoms[a]?.element === 'C' && ['O', 'S'].includes(atoms[b]?.element))
      carbonyl.add(a);
    if (order === 2 && atoms[b]?.element === 'C' && ['O', 'S'].includes(atoms[a]?.element))
      carbonyl.add(b);
  }
  for (const [a, b, order] of bonds) if (order === 1) {
    if (carbonyl.has(a) && atoms[b]?.element === 'N') result.push([a, b]);
    if (carbonyl.has(b) && atoms[a]?.element === 'N') result.push([b, a]);
  }
  return result;
}

export function sp2Centers(atoms, bonds, cycles = aromaticCycles(atoms, bonds)) {
  const centers = new Set(), multiple = atoms.map(() => 0), triple = new Set();
  for (const [a, b, order] of bonds) if ((order === 2 || order === 4) && atoms[a] && atoms[b]) {
    multiple[a]++; multiple[b]++;
  } else if (order === 3 && atoms[a] && atoms[b]) {
    triple.add(a); triple.add(b);
  }
  const degree = atoms.map(() => 0);
  for (const [a, b] of bonds) if (atoms[a] && atoms[b]) { degree[a]++; degree[b]++; }
  // Sulfoxide, sulfone, and phosphoryl centers are pyramidal or tetrahedral, never trigonal planar.
  for (let i = 0; i < atoms.length; i++) if (multiple[i] === 1 && !triple.has(i) && degree[i] <= 3 &&
      atoms[i].element !== 'S' && atoms[i].element !== 'P') centers.add(i);
  for (const cycle of cycles) for (const index of cycle) centers.add(index);
  for (const [carbon, nitrogen] of planarBonds(atoms, bonds))
    if (atoms[carbon]?.element === 'C' && atoms[nitrogen]?.element === 'N') centers.add(nitrogen);
  return centers;
}

// `maxOffset` is the largest out-of-plane distance it will correct; larger offsets are distortion for the relaxer.
export function planarizeSp2Geometry(atoms, bonds, maxOffset = 0.25) {
  const cage = curvedCageAtoms(atoms, bonds);
  const cycles = aromaticCycles(atoms, bonds).filter(cycle => !cycle.every(i => cage.has(i)));
  const sp2 = sp2Centers(atoms, bonds, cycles);
  for (const index of cage) sp2.delete(index);
  if (!sp2.size) return atoms;
  const result = atoms.map(atom => ({ ...atom }));
  const ringEdges = new Set(cycles.flatMap(cycle => cycle.map((index, i) =>
    pairKey(index, cycle[(i + 1) % cycle.length]))));
  const flatBonds = planarBonds(atoms, bonds).filter(([a, b]) =>
    !(cage.has(a) && cage.has(b)) && !ringEdges.has(pairKey(a, b)));
  const neighbors = atoms.map(() => []);
  for (const [a, b] of bonds) if (neighbors[a] && neighbors[b]) {
    neighbors[a].push(b); neighbors[b].push(a);
  }
  const project = (index, a, b, c, bondedTo) => {
    const p = result[a], q = result[b], r = result[c], target = result[index];
    const bonded = result[bondedTo];
    const originalLength = Math.hypot(target.x - bonded.x, target.y - bonded.y, target.z - bonded.z);
    const ux = q.x - p.x, uy = q.y - p.y, uz = q.z - p.z;
    const vx = r.x - p.x, vy = r.y - p.y, vz = r.z - p.z;
    const nx = uy * vz - uz * vy, ny = uz * vx - ux * vz, nz = ux * vy - uy * vx;
    const length2 = nx * nx + ny * ny + nz * nz;
    // Nearly collinear atoms define no usable plane, and a large offset is distortion for the relaxer, not non-planarity.
    if (length2 < 0.04 * (ux * ux + uy * uy + uz * uz) * (vx * vx + vy * vy + vz * vz)) return;
    const depth = ((target.x - p.x) * nx + (target.y - p.y) * ny + (target.z - p.z) * nz) / length2;
    if (Math.abs(depth) * Math.sqrt(length2) > maxOffset) return;
    target.x -= depth * nx; target.y -= depth * ny; target.z -= depth * nz;
    const projectedLength = Math.hypot(target.x - bonded.x, target.y - bonded.y, target.z - bonded.z);
    if (projectedLength > 1e-8) {
      const scale = originalLength / projectedLength;
      target.x = bonded.x + (target.x - bonded.x) * scale;
      target.y = bonded.y + (target.y - bonded.y) * scale;
      target.z = bonded.z + (target.z - bonded.z) * scale;
    }
  };
  for (let pass = 0; pass < 4; pass++) {
    for (const cycle of cycles) {
      const center = [0, 0, 0], normal = [0, 0, 0];
      for (const i of cycle) {
        center[0] += result[i].x; center[1] += result[i].y; center[2] += result[i].z;
      }
      for (let axis = 0; axis < 3; axis++) center[axis] /= cycle.length;
      for (let k = 0; k < cycle.length; k++) {
        const a = result[cycle[k]], b = result[cycle[(k + 1) % cycle.length]];
        normal[0] += (a.y - b.y) * (a.z + b.z);
        normal[1] += (a.z - b.z) * (a.x + b.x);
        normal[2] += (a.x - b.x) * (a.y + b.y);
      }
      const length = Math.hypot(...normal);
      if (length < 1e-8) continue;
      for (const i of cycle) {
        const atom = result[i];
        const depth = ((atom.x - center[0]) * normal[0] +
          (atom.y - center[1]) * normal[1] + (atom.z - center[2]) * normal[2]) / length ** 2;
        atom.x -= depth * normal[0]; atom.y -= depth * normal[1]; atom.z -= depth * normal[2];
      }
    }
    for (const center of sp2) {
      const attached = neighbors[center];
      if (attached.length < 3) continue;
      const cycle = cycles.find(path => path.includes(center));
      if (cycle) {
        const at = cycle.indexOf(center);
        const first = cycle[(at + 1) % cycle.length];
        const second = cycle[(at + cycle.length - 1) % cycle.length];
        for (const other of attached) if (other !== first && other !== second)
          project(other, center, first, second, center);
      } else {
        for (const other of attached.slice(2)) project(other, center, attached[0], attached[1], center);
      }
    }
    for (const [a, b] of flatBonds) {
      const left = neighbors[a].filter(index => index !== b);
      const right = neighbors[b].filter(index => index !== a);
      if (!left.length || !right.length) continue;
      for (const index of right) project(index, a, b, left[0], b);
    }
  }
  return result;
}

// Angle between two substituents of a tetrahedral S or P: wide between two double-bonded oxygens.
const sulfonylAngle = (first, second) => first === 2 && second === 2 ? 119 : first === 2 || second === 2 ? 108 : 107;

export function relaxAddedGeometry(atoms, bonds, fixedCount, environment = [], ring = null, maxIterations = 180) {
  if (!atoms?.length || fixedCount >= atoms.length &&
      !Number.isInteger(ring?.editedAtom) && !ring?.editedAtoms?.length) return atoms;
  const count = atoms.length;
  const original = Float64Array.from(atoms.flatMap(atom => [atom.x, atom.y, atom.z]));
  const coords = original.slice();
  const neighbors = Array.from({ length: count }, () => []);
  const terms = [], bondTerms = [], excluded = new Set();
  const aromaticRings = aromaticCycles(atoms, bonds);
  const cage = curvedCageAtoms(atoms, bonds);
  const aromaticEdges = new Set();
  const aromaticAngles = new Map();
  const aromaticOpenings = new Map();
  for (const cycle of aromaticRings) for (let i = 0; i < cycle.length; i++) {
    aromaticEdges.add(pairKey(cycle[i], cycle[(i + 1) % cycle.length]));
    aromaticOpenings.set(cycle[i], 180 - 360 / cycle.length);
    aromaticAngles.set(`${cycle[i]}:${pairKey(cycle[(i + cycle.length - 1) % cycle.length],
      cycle[(i + 1) % cycle.length])}`, 180 - 360 / cycle.length);
  }
  const ringAtoms = ring?.size ? new Set(ring.fused ?
    [ring.a, ring.b, ...Array.from({ length: count - fixedCount }, (_, i) => fixedCount + i)] :
    Array.from({ length: ring.size }, (_, i) => ring.start + i)) : null;
  const ringPath = ring?.size === 5 && !ring.aromatic ? ring.fused ?
    [ring.a, ring.b, ...Array.from({ length: count - fixedCount }, (_, i) => fixedCount + i)] :
    Array.from({ length: 5 }, (_, i) => ring.start + i) : [];
  const torsions = ringPath.flatMap((_, i) => {
    const indices = Array.from({ length: 4 }, (_, offset) => ringPath[(i + offset) % 5]);
    const target = volume(original, ...indices);
    return Math.abs(target) > 0.2 ? [{ indices, target, strength: 0.25 }] : [];
  });
  for (const cycle of aromaticRings.filter(path => !path.every(i => cage.has(i)))) for (let i = 0; i < cycle.length; i++)
    torsions.push({ indices: Array.from({ length: 4 }, (_, offset) => cycle[(i + offset) % cycle.length]),
      target: 0, strength: 8 });
  const sp2 = sp2Centers(atoms, bonds, aromaticRings);
  for (const index of cage) sp2.delete(index);
  // Only sp centers (alkyne, nitrile, allene, CO2) are linear; sulfonyl and phosphoryl are not.
  const multiple = atoms.map(() => 0), degree = atoms.map(() => 0);
  for (const [a, b, order] of bonds) if (atoms[a] && atoms[b]) {
    degree[a]++; degree[b]++;
    if (order === 2 || order === 3) { multiple[a] += order - 1; multiple[b] += order - 1; }
  }
  const linear = index => multiple[index] >= 2 && degree[index] === 2;
  const bondLength = (a, b, order) => cage.has(a) && cage.has(b) ?
    Math.hypot(atoms[a].x - atoms[b].x, atoms[a].y - atoms[b].y, atoms[a].z - atoms[b].z) :
    conjugated(a, b, order, idealBondLength(atoms[a].element, atoms[b].element, order, aromaticEdges.has(pairKey(a, b))));
  // Single bonds next to sp2 or sp centers are shorter than the covalent-radius sum (amide C-N, biaryl, aryl ether).
  const unsaturated = index => sp2.has(index) || linear(index);
  // Typical lengths where the covalent-radius sum is off by more than 0.04 Å.
  const knownLengths = { 'O-S-2': 1.45, 'O-P-2': 1.48, 'N-S-1': 1.65, 'C-CL-1': 1.74, 'BR-C-1': 1.90, 'C-I-1': 2.10 };
  function conjugated(a, b, order, length) {
    const known = knownLengths[`${[atoms[a].element, atoms[b].element].sort().join('-')}-${order}`];
    if (known) return known;
    if (order !== 1 || aromaticEdges.has(pairKey(a, b))) return length;
    const first = atoms[a].element, second = atoms[b].element;
    const hetero = first !== 'C' || second !== 'C';
    if (hetero) return (first === 'C' && unsaturated(a) || second === 'C' && unsaturated(b)) &&
      ['N', 'O', 'S'].includes(first === 'C' ? second : first) ? length - 0.08 : length;
    return unsaturated(a) && unsaturated(b) ? length - 0.07 : unsaturated(a) || unsaturated(b) ? length - 0.03 : length;
  }
  for (const [a, b, order = 1] of bonds) {
    if (!atoms[a] || !atoms[b] || a === b) continue;
    const ideal = bondLength(a, b, order);
    neighbors[a].push([b, ideal, order]);
    neighbors[b].push([a, ideal, order]);
    excluded.add(pairKey(a, b));
    bondTerms.push([a, b, ideal, aromaticEdges.has(pairKey(a, b)) ? 500 : 150, false]);
  }
  const smallRingAngles = new Map();
  for (let center = 0; center < count; center++) {
    const attached = neighbors[center].map(([index]) => index);
    for (let i = 0; i < attached.length; i++) for (let j = i + 1; j < attached.length; j++) {
      const a = attached[i], b = attached[j];
      const angle = neighbors[a].some(([index]) => index === b) ? 60 :
        neighbors[a].some(([index]) => index !== center &&
          neighbors[b].some(([other]) => other === index)) ? 90 : null;
      if (angle) smallRingAngles.set(`${center}:${pairKey(a, b)}`, angle);
    }
  }
  for (const center of sp2) {
    const attached = neighbors[center];
    if (attached.length < 3) continue;
    for (let i = 2; i < attached.length; i++)
      torsions.push({ indices: [center, attached[0][0], attached[1][0], attached[i][0]],
        target: 0, strength: 8 });
  }
  for (const [a, b] of planarBonds(atoms, bonds)) {
    if (cage.has(a) && cage.has(b)) continue;
    if (aromaticEdges.has(pairKey(a, b))) continue;
    const left = neighbors[a].filter(([index]) => index !== b);
    const right = neighbors[b].filter(([index]) => index !== a);
    for (const [i] of left) for (const [j] of right)
      torsions.push({ indices: [a, b, i, j], target: 0, strength: 8 });
  }
  // Keep tetrahedral carbons from inverting: a hinge on the signed volume of three of their neighbors.
  for (let center = 0; center < count; center++) {
    const attached = neighbors[center];
    if (atoms[center].element !== 'C' || attached.length < 3 || sp2.has(center) || cage.has(center)) continue;
    const indices = [center, attached[0][0], attached[1][0], attached[2][0]], keep = volume(original, ...indices);
    if (Math.abs(keep) > 0.5) torsions.push({ indices, target: 0.7 * keep, strength: 10, keep });
  }
  const mobile = atoms.map((_, i) => i >= fixedCount);
  if (ring?.fused || Number.isInteger(ring?.editedAtom) || ring?.editedAtoms?.length) {
    const queue = ring?.fused ? [[ring.a, 0], [ring.b, 0]] :
      (ring.editedAtoms || [ring.editedAtom]).map(index => [index, 0]);
    const visited = new Set();
    for (const [index, depth] of queue) {
      if (index < 0 || index >= fixedCount || visited.has(index)) continue;
      visited.add(index);
      mobile[index] = true;
      if (depth < 2) for (const [neighbor] of neighbors[index]) queue.push([neighbor, depth + 1]);
    }
  }
  const moving = mobile.flatMap((yes, i) => yes ? [i] : []);
  for (const term of bondTerms) if (mobile[term[0]] || mobile[term[1]]) terms.push(term);
  for (let center = 0; center < count; center++) {
    const attached = neighbors[center];
    for (let i = 0; i < attached.length; i++) for (let j = i + 1; j < attached.length; j++) {
      const [a, first, firstOrder] = attached[i], [b, second, secondOrder] = attached[j];
      excluded.add(pairKey(a, b));
      if (!mobile[a] && !mobile[b] && !mobile[center]) continue;
      const element = atoms[center].element;
      const inRing = ringAtoms?.has(center) && ringAtoms.has(a) && ringAtoms.has(b);
      const aromaticAngle = inRing && ring.aromatic ? 180 - 360 / ring.size :
        aromaticAngles.get(`${center}:${pairKey(a, b)}`);
      const smallRingAngle = smallRingAngles.get(`${center}:${pairKey(a, b)}`);
      if (smallRingAngle === 60) continue; // Three bond lengths already fix this angle.
      const angle = aromaticAngle ?? smallRingAngle ??
        (linear(center) ? 180 :
        sp2.has(center) ? attached.length === 3 && aromaticOpenings.has(center) ?
          (360 - aromaticOpenings.get(center)) / 2 : 120 :
        ['S', 'P'].includes(element) && attached.length > 2 ? sulfonylAngle(firstOrder, secondOrder) :
        element === 'O' ? (unsaturated(a) || unsaturated(b) ? 117 : 111) :
        element === 'N' ? (attached.length === 2 && (unsaturated(a) || unsaturated(b)) ? 120 :
          attached.length === 2 ? 109.5 : 110) :
        element === 'S' && attached.length <= 2 ? 100 : 109.5);
      const target = cage.has(center) && cage.has(a) && cage.has(b) ?
        Math.hypot(atoms[a].x - atoms[b].x, atoms[a].y - atoms[b].y, atoms[a].z - atoms[b].z) :
        Math.sqrt(first ** 2 + second ** 2 - 2 * first * second * Math.cos(angle * radians));
      terms.push([a, b, target, 60, false]);
      // A perfectly straight seed has zero transverse gradient for a bent angle.
      if (angle < 160 && (mobile[b] || mobile[a])) {
        const ax = coords[3 * a] - coords[3 * center], ay = coords[3 * a + 1] - coords[3 * center + 1];
        const az = coords[3 * a + 2] - coords[3 * center + 2];
        const bx = coords[3 * b] - coords[3 * center], by = coords[3 * b + 1] - coords[3 * center + 1];
        const bz = coords[3 * b + 2] - coords[3 * center + 2];
        const cross = Math.hypot(ay * bz - az * by, az * bx - ax * bz, ax * by - ay * bx);
        if (cross < 1e-4 && ax * bx + ay * by + az * bz < 0) {
          const index = mobile[b] ? b : a;
          const [px, py, pz] = Math.hypot(ax, ay) > 1e-4 ? [-ay, ax, 0] : [0, -az, ay];
          const norm = Math.hypot(px, py, pz) || 1;
          coords[3 * index] += 0.15 * px / norm;
          coords[3 * index + 1] += 0.15 * py / norm;
          coords[3 * index + 2] += 0.15 * pz / norm;
        }
      }
    }
  }
  // The coarse repulsion is for more distant pairs. Bonded 1–4 pairs have
  // constrained geometry already and can be naturally close in bridged rings.
  for (let a = 0; a < count; a++) for (const [first] of neighbors[a])
    for (const [second] of neighbors[first]) for (const [third] of neighbors[second])
      excluded.add(pairKey(a, third));
  for (const b of moving) for (let a = 0; a < count; a++) {
    if (a === b || mobile[a] && a > b) continue;
    if (cage.has(a) && cage.has(b)) continue;
    if (excluded.has(pairKey(a, b))) continue;
    if (Math.hypot(atoms[a].x - atoms[b].x, atoms[a].y - atoms[b].y, atoms[a].z - atoms[b].z) > 8) continue;
    terms.push([a, b, vdwRadius(atoms[a].element) + vdwRadius(atoms[b].element) - 0.7, 5, true]);
  }
  const pocket = environment.filter(atom => moving.some(index =>
    Math.hypot(atom.x - atoms[index].x, atom.y - atoms[index].y, atom.z - atoms[index].z) < 7));
  function evaluate(xyz, gradient = null) {
    let energy = 0;
    const addPair = (a, b, target, strength, oneSided = false) => {
      const ai = 3 * a, bi = 3 * b;
      const dx = xyz[ai] - xyz[bi], dy = xyz[ai + 1] - xyz[bi + 1], dz = xyz[ai + 2] - xyz[bi + 2];
      const length = Math.max(1e-6, Math.hypot(dx, dy, dz)), delta = length - target;
      if (oneSided && delta >= 0) return;
      energy += strength * delta * delta;
      if (!gradient) return;
      const scale = 2 * strength * delta / length;
      if (mobile[a]) {
        gradient[ai] += scale * dx; gradient[ai + 1] += scale * dy; gradient[ai + 2] += scale * dz;
      }
      if (mobile[b]) {
        gradient[bi] -= scale * dx; gradient[bi + 1] -= scale * dy; gradient[bi + 2] -= scale * dz;
      }
    };
    for (const [a, b, target, strength, oneSided] of terms) addPair(a, b, target, strength, oneSided);
    for (const { indices: [a, b, c, d], target, strength, keep } of torsions) {
      const current = volume(xyz, a, b, c, d);
      if (keep && current / keep >= 0.7) continue;
      const delta = current - target;
      energy += strength * delta * delta;
      if (!gradient) continue;
      const ax = xyz[3 * b] - xyz[3 * a], ay = xyz[3 * b + 1] - xyz[3 * a + 1], az = xyz[3 * b + 2] - xyz[3 * a + 2];
      const bx = xyz[3 * c] - xyz[3 * a], by = xyz[3 * c + 1] - xyz[3 * a + 1], bz = xyz[3 * c + 2] - xyz[3 * a + 2];
      const cx = xyz[3 * d] - xyz[3 * a], cy = xyz[3 * d + 1] - xyz[3 * a + 1], cz = xyz[3 * d + 2] - xyz[3 * a + 2];
      const vectors = [
        [by * cz - bz * cy, bz * cx - bx * cz, bx * cy - by * cx],
        [cy * az - cz * ay, cz * ax - cx * az, cx * ay - cy * ax],
        [ay * bz - az * by, az * bx - ax * bz, ax * by - ay * bx]
      ];
      for (let axis = 0; axis < 3; axis++) {
        const scale = 2 * strength * delta;
        if (mobile[b]) gradient[3 * b + axis] += scale * vectors[0][axis];
        if (mobile[c]) gradient[3 * c + axis] += scale * vectors[1][axis];
        if (mobile[d]) gradient[3 * d + axis] += scale * vectors[2][axis];
        if (mobile[a]) gradient[3 * a + axis] -= scale * (vectors[0][axis] + vectors[1][axis] + vectors[2][axis]);
      }
    }
    for (const a of moving) {
      const offset = 3 * a;
      for (const other of pocket) {
        const dx = xyz[offset] - other.x, dy = xyz[offset + 1] - other.y, dz = xyz[offset + 2] - other.z;
        const length = Math.max(1e-6, Math.hypot(dx, dy, dz));
        const delta = length - vdwRadius(atoms[a].element) - vdwRadius(other.element) + 0.6;
        if (delta >= 0) continue;
        energy += 8 * delta * delta;
        if (gradient) {
          const scale = 16 * delta / length;
          gradient[offset] += scale * dx; gradient[offset + 1] += scale * dy; gradient[offset + 2] += scale * dz;
        }
      }
      for (let axis = 0; axis < 3; axis++) {
        const delta = xyz[offset + axis] - original[offset + axis];
        const tether = a < fixedCount ? 4 : 0.08;
        energy += tether * delta * delta;
        if (gradient) gradient[offset + axis] += 2 * tether * delta;
      }
    }
    return energy;
  }
  minimizeLbfgs(coords, (xyz, gradient) => evaluate(xyz, gradient), { iterations: maxIterations, maxStep: 0.3 });
  const final = atoms.map((atom, i) => !mobile[i] ? atom :
    { ...atom, x: coords[3 * i], y: coords[3 * i + 1], z: coords[3 * i + 2] });
  return planarizeSp2Geometry(final, bonds);
}

export function relaxLigandGeometry(atoms, bonds) {
  if (!bonds.length) return atoms;
  let current = atoms;
  for (let pass = 0; pass < 3; pass++) {
    const next = relaxAddedGeometry(current, bonds, 0);
    const moved = next.some((atom, i) =>
      Math.hypot(atom.x - current[i].x, atom.y - current[i].y, atom.z - current[i].z) > 1e-3);
    current = next;
    if (!moved) break;
  }
  return current;
}
