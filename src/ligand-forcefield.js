// Geometry-only force field for ligands, ported from the AMSR conformer optimizer (conf.py / conf_util.c).
// Terms: bond lengths, bond angles, planarity, chirality, E/Z and ring planarity torsions, and linearity.
// There is no torsion potential, so rotatable bonds stay free. Hydrogens are implicit: ideals come from
// heavy-atom hybridization and bond orders only. Energies are in arbitrary units, not kcal/mol.
import { valenceFor, vdwRadius, idealBondLength } from './elements.js';
import { aromaticCycles, curvedCageAtoms, sp2Centers } from './ligand-geometry.js';
import { minimizeLbfgs } from './lbfgs.js';

export const weights = { bond: 5, angle: 2, planar: 5, chiral: 10, torsion: 0.3, linear: 20, repulsion: 5, tether: 0 };

// Typical bond lengths (Å) by sorted element pair and bond order (1.5 is aromatic); from AMSR.
const lengthTable = Object.fromEntries(Object.entries({
  'BR-C-1': 1.94, 'C-C-1': 1.54, 'C-C-1.5': 1.40, 'C-C-2': 1.34, 'C-C-3': 1.20, 'C-CL-1': 1.77, 'C-F-1': 1.35,
  'C-I-1': 2.14, 'C-N-1': 1.47, 'C-N-1.5': 1.34, 'C-N-2': 1.29, 'C-N-3': 1.16, 'C-O-1': 1.43, 'C-O-1.5': 1.33,
  'C-O-2': 1.23, 'C-S-1': 1.81, 'C-S-1.5': 1.73, 'C-S-2': 1.60, 'N-N-1': 1.45, 'N-N-1.5': 1.35, 'N-N-2': 1.25,
  'N-N-3': 1.10, 'N-O-1': 1.40, 'N-O-1.5': 1.28, 'N-O-2': 1.21, 'N-S-1': 1.65, 'N-S-1.5': 1.63, 'N-S-2': 1.54,
  'O-O-1': 1.48, 'O-P-1': 1.63, 'O-P-2': 1.48, 'O-S-2': 1.43, 'N-P-1': 1.68
}));
const pairKey = (a, b) => a < b ? `${a}:${b}` : `${b}:${a}`;
const elementKey = (first, second, order) => `${[first, second].sort().join('-')}-${order}`;
const deg = Math.PI / 180;

// Smallest ring through each bond, up to `maxSize` atoms.
function smallRings(neighbors, maxSize = 8) {
  const found = new Map();
  for (let a = 0; a < neighbors.length; a++) for (const [b] of neighbors[a]) {
    if (b < a) continue;
    const parent = new Map([[a, -1]]), queue = [a];
    let reached = false;
    for (let head = 0; head < queue.length && !reached; head++) {
      const node = queue[head];
      let depth = 0;
      for (let p = node; p !== -1; p = parent.get(p)) depth++;
      if (depth >= maxSize) continue;
      for (const [next] of neighbors[node]) {
        if (node === a && next === b || parent.has(next)) continue;
        parent.set(next, node);
        if (next === b) { reached = true; break; }
        queue.push(next);
      }
    }
    if (!reached) continue;
    const ring = [];
    for (let p = b; p !== -1; p = parent.get(p)) ring.push(p);
    const key = [...ring].sort((x, y) => x - y).join(':');
    if (!found.has(key)) found.set(key, ring);
  }
  return [...found.values()];
}

// Builds the restraint lists for a heavy-atom ligand graph, using the input geometry only to choose chirality
// and E/Z senses and to keep curved fullerene cages as they are.
export function buildTerms(atoms, bonds, designated = []) {
  const count = atoms.length;
  const neighbors = Array.from({ length: count }, () => []);
  for (const [a, b, order = 1] of bonds) if (atoms[a] && atoms[b] && a !== b) {
    neighbors[a].push([b, order]); neighbors[b].push([a, order]);
  }
  const position = index => [atoms[index].x, atoms[index].y, atoms[index].z];
  const distance = (a, b) => Math.hypot(atoms[a].x - atoms[b].x, atoms[a].y - atoms[b].y, atoms[a].z - atoms[b].z);
  const aromaticRings = aromaticCycles(atoms, bonds);
  const cage = curvedCageAtoms(atoms, bonds);
  const aromaticEdges = new Set(aromaticRings.flatMap(cycle =>
    cycle.map((index, i) => pairKey(index, cycle[(i + 1) % cycle.length]))));
  const rings = smallRings(neighbors);
  const sp2 = sp2Centers(atoms, bonds, aromaticRings);
  for (const index of cage) sp2.delete(index);
  const multiple = atoms.map((_, i) => neighbors[i].reduce((sum, [, order]) => sum + (order === 2 || order === 3 ? order - 1 : 0), 0));
  const linear = index => multiple[index] >= 2 && neighbors[index].length === 2 && !cage.has(index);
  const unsaturated = index => sp2.has(index) || linear(index);
  // A nitrogen or oxygen next to a conjugated carbon shares its lone pair, so it is flat (amide, aniline, ester).
  const conjugated = index => ['N', 'O'].includes(atoms[index].element) && !sp2.has(index) &&
    neighbors[index].some(([other]) => atoms[other].element === 'C' && unsaturated(other));
  const flat = index => sp2.has(index) || conjugated(index);
  const impliedHydrogens = index => {
    const valence = valenceFor(atoms[index].element, atoms[index].formalCharge || 0);
    return valence === undefined ? 0 : Math.max(0, valence - neighbors[index].reduce((sum, [, order]) =>
      sum + (aromaticEdges.size && order === 4 ? 1.5 : order), 0));
  };

  const terms = { bonds: [], angles: [], planar: [], chiral: [], torsions: [], linear: [], repulsion: [] };

  // Bond lengths: AMSR's table, with resonance-shortened single bonds between two flat atoms.
  const bondOrder = (a, b, order) => aromaticEdges.has(pairKey(a, b)) || order === 4 ? 1.5 : order;
  function idealLength(a, b, order) {
    if (cage.has(a) && cage.has(b)) return distance(a, b);
    const first = atoms[a].element, second = atoms[b].element, bo = bondOrder(a, b, order);
    if (bo === 1 && flat(a) && flat(b)) {
      const single = lengthTable[elementKey(first, second, 1)], aromatic = lengthTable[elementKey(first, second, 1.5)];
      if (single && aromatic) return 0.5 * (single + aromatic);
    }
    return lengthTable[elementKey(first, second, bo)] ?? idealBondLength(first, second, order, bo === 1.5);
  }
  for (let a = 0; a < count; a++) for (const [b, order] of neighbors[a]) if (b > a)
    terms.bonds.push([a, b, idealLength(a, b, order)]);

  // Bond angles.
  const ringsAround = (a, b, c) => rings.filter(ring => ring.includes(a) && ring.includes(b) && ring.includes(c));
  function idealAngle(a, b, c) {
    const element = atoms[b].element, around = neighbors[b].length;
    const common = ringsAround(a, b, c).map(ring => ring.length);
    const size = common.length ? Math.min(...common) : 0;
    const polygon = size ? (size - 2) * 180 / size : 0;
    if (size && (flat(b) || linear(b)) && size <= 6) return polygon;
    if (size && !flat(b) && size <= 4 && polygon < 109.5) return polygon;
    if (size === 5 && !flat(b) && ringsAround(a, b, c).some(ring => ring.some(i => i !== b && sp2.has(i)))) return polygon;
    if (['S', 'P'].includes(element) && around > 2) {
      const doubled = [a, c].filter(i => neighbors[b].some(([other, order]) => other === i && order === 2)).length;
      return doubled === 2 ? 119 : doubled === 1 ? 108 : 107;
    }
    if (flat(b)) {
      if (around === 2 && impliedHydrogens(b) > 0 && !(unsaturated(a) && unsaturated(c))) return 126;
      if (element === 'O') return 117;
      return 120;
    }
    if (element === 'O') return unsaturated(a) || unsaturated(c) ? 117 : 111;
    if (element === 'N') return around === 2 ? 109.5 : 110;
    if (element === 'S') return around <= 2 ? 99 : 109.5;
    if (around === 2 && impliedHydrogens(b) > 0) return 112;
    return 109.5;
  }
  const angleIndex = new Map();
  for (let b = 0; b < count; b++) {
    if (linear(b)) continue;
    const others = neighbors[b].map(([index]) => index);
    for (let i = 0; i < others.length; i++) for (let j = i + 1; j < others.length; j++) {
      const a = others[i], c = others[j];
      if (rings.some(ring => ring.length === 3 && ring.includes(a) && ring.includes(b) && ring.includes(c))) continue;
      let ideal = idealAngle(a, b, c);
      if (cage.has(a) && cage.has(b) && cage.has(c)) {
        const [va, vb, vc] = [a, b, c].map(position);
        const u = va.map((v, k) => v - vb[k]), w = vc.map((v, k) => v - vb[k]);
        ideal = Math.acos(Math.max(-1, Math.min(1, (u[0] * w[0] + u[1] * w[1] + u[2] * w[2]) / (Math.hypot(...u) * Math.hypot(...w))))) / deg;
      }
      if (!angleIndex.has(b)) angleIndex.set(b, []);
      angleIndex.get(b).push(terms.angles.length);
      terms.angles.push([a, b, c, ideal]);
    }
  }
  // A trigonal center's three angles must sum to 360°; spread any shortfall over angles no small ring fixes.
  for (const [b, indices] of angleIndex) {
    if (!sp2.has(b) || indices.length !== 3) continue;
    const total = indices.reduce((sum, k) => sum + terms.angles[k][3], 0);
    if (Math.abs(total - 360) < 1) continue;
    const free = indices.filter(k => {
      const [a, , c] = terms.angles[k];
      return !ringsAround(a, b, c).some(ring => ring.length <= 6);
    });
    for (const k of free) terms.angles[k][3] += (360 - total) / free.length;
  }

  // Planarity of flat centers with three or more neighbors, and of sulfonamide nitrogen.
  for (let j = 0; j < count; j++) {
    const around = neighbors[j].map(([index]) => index);
    if (around.length < 3 || cage.has(j)) continue;
    if (flat(j) || atoms[j].element === 'N' && around.some(i => atoms[i].element === 'S'))
      terms.planar.push([j, around[0], around[1], around[2]]);
  }
  for (let b = 0; b < count; b++) if (linear(b)) terms.linear.push([neighbors[b][0][0], b, neighbors[b][1][0]]);

  // Chirality: keep each tetrahedral carbon's handedness from the input, with an ideal-sized target volume.
  const volume = (center, a, b, c) => {
    const [pc, pa, pb, pd] = [center, a, b, c].map(position);
    const u = pa.map((v, k) => v - pc[k]), v = pb.map((value, k) => value - pc[k]), w = pd.map((value, k) => value - pc[k]);
    return u[0] * (v[1] * w[2] - v[2] * w[1]) + u[1] * (v[2] * w[0] - v[0] * w[2]) + u[2] * (v[0] * w[1] - v[1] * w[0]);
  };
  // A designated stereo record [center, a, b, c, sign] (from when the molecule was loaded) wins over the sign
  // read from the current, possibly distorted, geometry. It applies while a, b, c are still bonded to the center.
  const designation = new Map(designated.filter(([j, a, b, c]) => [a, b, c].every(i =>
    neighbors[j]?.some(([other]) => other === i))).map(record => [record[0], record]));
  for (let j = 0; j < count; j++) {
    let around = neighbors[j].map(([index]) => index);
    if (atoms[j].element !== 'C' || around.length < 3 || flat(j) || cage.has(j)) continue;
    const record = designation.get(j);
    if (record) around = [...record.slice(1, 4), ...around.filter(i => !record.slice(1, 4).includes(i))];
    const input = record ? record[4] : volume(j, around[0], around[1], around[2]);
    if (!record && Math.abs(input) < 0.5) continue;
    const sign = Math.sign(input);
    const lengths = around.slice(0, 3).map(i => idealLength(j, i, neighbors[j].find(([index]) => index === i)[1]));
    const target = sign * 2.5 * lengths[0] * lengths[1] * lengths[2] / 1.54 ** 3;
    terms.chiral.push([j, around[0], around[1], around[2], sign, target]);
    if (around.length >= 4) terms.chiral.push([j, around[0], around[1], around[3], -sign, -target]);
  }

  // Torsions that are really planarity: E/Z double bonds and consecutive flat atoms in small rings.
  const torsionOf = ([a, b, c, d]) => {
    const [p0, p1, p2, p3] = [a, b, c, d].map(position);
    const sub = (x, y) => x.map((v, k) => v - y[k]);
    const cross = (x, y) => [x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]];
    const b1 = sub(p1, p0), b2 = sub(p2, p1), b3 = sub(p3, p2), n1 = cross(b1, b2), n2 = cross(b2, b3);
    const length = Math.hypot(...b2) || 1, m = cross(n1, n2);
    return Math.atan2((m[0] * b2[0] + m[1] * b2[1] + m[2] * b2[2]) / length, n1[0] * n2[0] + n1[1] * n2[1] + n1[2] * n2[2]) / deg;
  };
  const doubleBonded = new Set();
  for (let b = 0; b < count; b++) for (const [c, order] of neighbors[b]) if (c > b && order === 2 && !aromaticEdges.has(pairKey(b, c)) &&
      !cage.has(b) && !cage.has(c)) {
    doubleBonded.add(pairKey(b, c));
    const left = neighbors[b].find(([index]) => index !== c), right = neighbors[c].find(([index]) => index !== b);
    if (!left || !right) continue;
    const quad = [left[0], b, c, right[0]];
    terms.torsions.push([...quad, Math.abs(torsionOf(quad)) < 90 ? 0 : 180]);
  }
  for (const ring of rings.filter(path => path.length <= 7 && !path.every(i => cage.has(i)))) {
    // `ring` is stored as a path from one bonded atom to its partner, so consecutive entries are bonded.
    const n = ring.length;
    for (let i = 0; i < n; i++) {
      const quad = [0, 1, 2, 3].map(offset => ring[(i + offset) % n]);
      if (quad.every(index => sp2.has(index)) && !doubleBonded.has(pairKey(quad[1], quad[2])))
        terms.torsions.push([...quad, 0]);
    }
  }

  // Soft repulsion between atoms more than three bonds apart.
  const near = atoms.map(() => new Set());
  for (let start = 0; start < count; start++) {
    let layer = [start];
    const seen = new Set([start]);
    for (let depth = 0; depth < 3; depth++) {
      const next = [];
      for (const node of layer) for (const [other] of neighbors[node]) if (!seen.has(other)) { seen.add(other); next.push(other); }
      layer = next;
    }
    near[start] = seen;
  }
  for (let a = 0; a < count; a++) for (let b = a + 1; b < count; b++) {
    if (near[a].has(b) || cage.has(a) && cage.has(b) || distance(a, b) > 8) continue;
    terms.repulsion.push([a, b, vdwRadius(atoms[a].element) + vdwRadius(atoms[b].element) - 0.7]);
  }
  return terms;
}

const sub3 = (x, i, j) => [x[3 * i] - x[3 * j], x[3 * i + 1] - x[3 * j + 1], x[3 * i + 2] - x[3 * j + 2]];
const cross3 = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const dot3 = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const norm3 = a => Math.hypot(a[0], a[1], a[2]);
const add = (gradient, i, v) => { gradient[3 * i] += v[0]; gradient[3 * i + 1] += v[1]; gradient[3 * i + 2] += v[2]; };

// Energy and gradient of all terms (a port of AMSR's cost_and_grad).
export function evaluateTerms(x, gradient, terms, origin = null, w = weights) {
  let energy = 0;
  for (const [i, j, ideal] of terms.bonds) {
    const d = sub3(x, i, j), dist = norm3(d);
    if (dist < 1e-10) continue;
    const r = w.bond * (dist - ideal);
    energy += r * r;
    const scale = 2 * w.bond * r / dist;
    add(gradient, i, d.map(v => scale * v)); add(gradient, j, d.map(v => -scale * v));
  }
  for (const [a, b, c, ideal] of terms.angles) {
    const v1 = sub3(x, a, b), v2 = sub3(x, c, b), n1 = norm3(v1), n2 = norm3(v2);
    if (n1 < 1e-10 || n2 < 1e-10) continue;
    const length = 0.5 * (n1 + n2), cosine = Math.max(-1, Math.min(1, dot3(v1, v2) / (n1 * n2)));
    const theta = Math.acos(cosine), half = (theta - ideal * deg) / 2, sine = Math.sin(half), cosHalf = Math.cos(half);
    const r = w.angle * 2 * length * sine;
    energy += r * r;
    const sinTheta = Math.sin(theta);
    if (sinTheta < 1e-10) continue;
    const u1 = v1.map(v => v / n1), u2 = v2.map(v => v / n2);
    const drTheta = w.angle * length * cosHalf, drLength = w.angle * 2 * sine, scale = 2 * r;
    const da = u1.map((v, k) => (cosine * v - u2[k]) / (sinTheta * n1));
    const dc = u2.map((v, k) => (cosine * v - u1[k]) / (sinTheta * n2));
    add(gradient, a, da.map((v, k) => scale * (drTheta * v + drLength * 0.5 * u1[k])));
    add(gradient, c, dc.map((v, k) => scale * (drTheta * v + drLength * 0.5 * u2[k])));
    add(gradient, b, da.map((v, k) => scale * (drTheta * -(v + dc[k]) - drLength * 0.5 * (u1[k] + u2[k]))));
  }
  for (const [j, a, b, c] of terms.planar) {
    const v1 = sub3(x, a, j), v2 = sub3(x, b, j), v3 = sub3(x, c, j);
    const c23 = cross3(v2, v3), c31 = cross3(v3, v1), c12 = cross3(v1, v2);
    const volume = dot3(v1, c23), n1 = norm3(v1), n2 = norm3(v2), n3 = norm3(v3), norm = n1 * n2 * n3 + 1e-10;
    const r = w.planar * volume / norm;
    energy += r * r;
    const inverse = 1 / norm, q = volume * inverse, scale = 2 * r * w.planar;
    const ga = c23.map((v, k) => scale * (v * inverse - (n1 > 1e-10 ? q * n2 * n3 / n1 * v1[k] * inverse : 0)));
    const gb = c31.map((v, k) => scale * (v * inverse - (n2 > 1e-10 ? q * n1 * n3 / n2 * v2[k] * inverse : 0)));
    const gc = c12.map((v, k) => scale * (v * inverse - (n3 > 1e-10 ? q * n1 * n2 / n3 * v3[k] * inverse : 0)));
    add(gradient, a, ga); add(gradient, b, gb); add(gradient, c, gc);
    add(gradient, j, ga.map((v, k) => -(v + gb[k] + gc[k])));
  }
  for (const [j, a, b, c, sign, target] of terms.chiral) {
    const v1 = sub3(x, a, j), v2 = sub3(x, b, j), v3 = sub3(x, c, j), c23 = cross3(v2, v3);
    const raw = sign * (target - dot3(v1, c23));
    if (raw <= 0) continue;
    const r = w.chiral * raw;
    energy += r * r;
    const scale = 2 * r * -w.chiral * sign;
    const ga = c23.map(v => scale * v), gb = cross3(v3, v1).map(v => scale * v), gc = cross3(v1, v2).map(v => scale * v);
    add(gradient, a, ga); add(gradient, b, gb); add(gradient, c, gc);
    add(gradient, j, ga.map((v, k) => -(v + gb[k] + gc[k])));
  }
  for (const [s0, s1, s2, s3, target] of terms.torsions) {
    const b1 = sub3(x, s1, s0), b2 = sub3(x, s2, s1), b3 = sub3(x, s3, s2), n1 = cross3(b1, b2), n2 = cross3(b2, b3);
    const n1n = norm3(n1), n2n = norm3(n2), b2n = norm3(b2);
    if (n1n < 1e-10 || n2n < 1e-10 || b2n < 1e-10) continue;
    const inverse = 1 / (n1n * n2n), m = cross3(n1, n2);
    let diff = Math.atan2(dot3(m, b2) * inverse / b2n, dot3(n1, n2) * inverse) / deg - target;
    while (diff >= 180) diff -= 360;
    while (diff < -180) diff += 360;
    const r = w.torsion * diff;
    energy += r * r;
    const f0 = -b2n / (n1n * n1n), f3 = b2n / (n2n * n2n);
    const d0 = n1.map(v => f0 * v), d3 = n2.map(v => f3 * v);
    const c1 = dot3(b1, b2) / (b2n * b2n), c2 = dot3(b3, b2) / (b2n * b2n);
    const d1 = d0.map((v, k) => -(c1 + 1) * v + c2 * d3[k]), d2 = d0.map((v, k) => c1 * v - (c2 + 1) * d3[k]);
    const scale = 2 * w.torsion * r / deg;
    add(gradient, s0, d0.map(v => scale * v)); add(gradient, s1, d1.map(v => scale * v));
    add(gradient, s2, d2.map(v => scale * v)); add(gradient, s3, d3.map(v => scale * v));
  }
  for (const [a, b, c] of terms.linear) {
    const v1 = sub3(x, a, b), v2 = sub3(x, c, b), n1sq = dot3(v1, v1), n2sq = dot3(v2, v2), d12 = dot3(v1, v2);
    const denominator = n1sq * n2sq + 1e-20, sin2 = (n1sq * n2sq - d12 * d12) / denominator, w2 = w.linear * w.linear;
    energy += w2 * sin2;
    const inverse = 1 / denominator;
    const da = v1.map((v, k) => w2 * 2 * ((n2sq * v - d12 * v2[k]) * inverse - sin2 * v / n1sq));
    const dc = v2.map((v, k) => w2 * 2 * ((n1sq * v - d12 * v1[k]) * inverse - sin2 * v / n2sq));
    add(gradient, a, da); add(gradient, c, dc); add(gradient, b, da.map((v, k) => -(v + dc[k])));
  }
  for (const [a, b, minimum] of terms.repulsion) {
    const d = sub3(x, a, b), dist = Math.max(1e-6, norm3(d)), delta = dist - minimum;
    if (delta >= 0) continue;
    energy += w.repulsion * delta * delta;
    const scale = 2 * w.repulsion * delta / dist;
    add(gradient, a, d.map(v => scale * v)); add(gradient, b, d.map(v => -scale * v));
  }
  if (origin) for (let k = 0; k < x.length; k++) {
    const delta = x[k] - origin[k];
    energy += w.tether * delta * delta;
    gradient[k] += 2 * w.tether * delta;
  }
  return energy;
}

// Relaxes a heavy-atom ligand to ideal bond lengths and angles, keeping stereochemistry and planarity.
export function relaxMolecule(atoms, bonds, { iterations = 300, stereo = [] } = {}) {
  if (!atoms?.length || !bonds?.length) return atoms;
  const terms = buildTerms(atoms, bonds, stereo);
  const origin = Float64Array.from(atoms.flatMap(atom => [atom.x, atom.y, atom.z]));
  const x = origin.slice();
  minimizeLbfgs(x, (xyz, gradient) => evaluateTerms(xyz, gradient, terms, origin), { iterations, maxStep: 0.3 });
  return atoms.map((atom, i) => ({ ...atom, x: x[3 * i], y: x[3 * i + 1], z: x[3 * i + 2] }));
}

// Handedness of every tetrahedral carbon in a (good) geometry, as [center, a, b, c, sign] atom-index records.
export const captureStereo = (atoms, bonds) => buildTerms(atoms, bonds).chiral
  .filter((term, i, all) => i === 0 || term[0] !== all[i - 1][0]).map(([j, a, b, c, sign]) => [j, a, b, c, sign]);
