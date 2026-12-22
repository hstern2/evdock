import { prepareHbondRoles, hbondCandidate } from './hbond.js';
import { Matrix4, Quaternion, Vector3 } from 'three';
import { refineLigand } from './ligand-optimize.js';
import { addAtomPosition, closeRingGeometry } from './ligand-edit.js';
import { joinLigandPose } from './ligand-join.js';
import { buildFragment, fuseRing, pegFragment, ringTemplates, standaloneFragment } from './ligand-fragments.js';
import { hasDistortedAromaticBonds, hasDistortedBondLengths, planarizeSp2Geometry, relaxAddedGeometry } from './ligand-geometry.js';
import { optimizePpi } from './ppi-optimize.js';
import { clashCount, hasInvertedStereo, settleRefinement } from './ligand-settle.js';
import { winnowLines } from './contact-winnow.js';
import { cageDistortion, relaxMolecule } from './ligand-forcefield.js';
import { coordinatesMetal, vdwRadius as radius } from './elements.js';

const groups = new Map();
const frameCache = new Map();
let pairCache = new Map();
const positive = new Set(['ARG', 'LYS', 'HIS']);
const negative = new Set(['ASP', 'GLU']);
// Longest any Optimize runs before it returns its best result so far.
const optimizeTimeLimit = 1200;
// Returns a throttled function that tells the UI how far along an Optimize is, by time used against the limit.
function progressReporter(revision) {
  const started = performance.now();
  let last = 0;
  const tick = () => {
    const now = performance.now();
    if (now - last < 40) return;
    last = now;
    self.postMessage({ type: 'optimizeProgress', revision, fraction: Math.min(0.95, (now - started) / optimizeTimeLimit) });
  };
  return { started, deadline: started + optimizeTimeLimit, tick };
}
const contactRank = { clash: 100, metal: 90, salt: 80, piStack: 70, cationPi: 65, hbond: 60, hydrophobic: 40, polar: 20 };
// PRODIGY residue classes and NACCESS reference areas (haddocking/prodigy, Apache-2.0).
const icClass = { ALA: 'A', CYS: 'A', GLU: 'C', ASP: 'C', GLY: 'A', PHE: 'A', ILE: 'A', HIS: 'C', LYS: 'C', MET: 'A', LEU: 'A', ASN: 'P', GLN: 'P', PRO: 'A', SER: 'P', ARG: 'C', THR: 'P', TRP: 'A', VAL: 'A', TYR: 'A' };
const nisClass = { ...icClass, CYS: 'P', HIS: 'P', TRP: 'P', TYR: 'P' };
const maxSasa = { ALA: 107.95, CYS: 134.28, ASP: 140.39, GLU: 172.25, PHE: 199.48, GLY: 80.10, HIS: 182.88, ILE: 175.12, LYS: 200.81, LEU: 178.63, MET: 194.15, ASN: 143.94, PRO: 136.13, GLN: 178.50, ARG: 238.76, SER: 116.50, THR: 139.27, VAL: 151.44, TRP: 249.36, TYR: 212.76 };
const cell = 7;
const key = (x, y, z) => x >= -512 && x < 512 && y >= -512 && y < 512 && z >= -512 && z < 512 ?
  (x + 512) * 1048576 + (y + 512) * 1024 + z + 512 : `${x}|${y}|${z}`;
const sphere = Array.from({ length: 32 }, (_, i) => {
  const z = 1 - 2 * (i + 0.5) / 32;
  const a = i * Math.PI * (3 - Math.sqrt(5));
  const r = Math.sqrt(1 - z * z);
  return [r * Math.cos(a), r * Math.sin(a), z];
});

function grid(points) {
  const map = new Map();
  for (let i = 0; i < points.length; i++) {
    const p = points[i];
    const k = key(Math.floor(p.x / cell), Math.floor(p.y / cell), Math.floor(p.z / cell));
    if (!map.has(k)) map.set(k, []);
    map.get(k).push(i);
  }
  return map;
}
function neighbors(map, point, reach = 1, result = []) {
  const x = Math.floor(point.x / cell), y = Math.floor(point.y / cell), z = Math.floor(point.z / cell);
  result.length = 0;
  for (let dx = -reach; dx <= reach; dx++) for (let dy = -reach; dy <= reach; dy++) for (let dz = -reach; dz <= reach; dz++) {
    const bucket = map.get(key(x + dx, y + dy, z + dz));
    if (bucket) result.push(...bucket);
  }
  return result;
}
function worldPoints(group, matrix) {
  const m = new Matrix4().fromArray(matrix);
  const point = new Vector3();
  return group.atoms.map((atom, i) => {
    point.set(atom.x, atom.y, atom.z).applyMatrix4(m);
    const role = group.hbondRoles?.[i];
    const result = { x: point.x, y: point.y, z: point.z, r: radius(atom.element), element: atom.element,
      residue: atom.residue, resName: atom.resName, atomName: atom.atomName, donor: role?.donor, acceptor: role?.acceptor };
    if (role?.donor) result.hydrogens = role.hydrogens.map(index => {
      const h = (group.chemistryAtoms || group.atoms)[index];
      point.set(h.x, h.y, h.z).applyMatrix4(m);
      return { x: point.x, y: point.y, z: point.z };
    });
    return result;
  });
}
function editEnvironment(message, centers) {
  const nearby = [], cutoff2 = 14 ** 2;
  for (const item of message.transforms) {
    if (item.id === message.id) continue;
    const group = groups.get(item.id);
    if (!group) continue;
    const pocket = frame(group, item.matrix), seen = new Set();
    for (const center of centers) for (const index of neighbors(pocket.grid, center, 2)) {
      if (seen.has(index)) continue;
      const atom = pocket.points[index];
      if (distance2(atom, center) < cutoff2) {
        seen.add(index);
        nearby.push(atom);
      }
    }
  }
  return nearby;
}
function ringGeometry(atoms) {
  const center = atoms.reduce((v, atom) => v.add(new Vector3(atom.x, atom.y, atom.z)), new Vector3()).divideScalar(atoms.length);
  const normal = new Vector3(atoms[1].x - atoms[0].x, atoms[1].y - atoms[0].y, atoms[1].z - atoms[0].z)
    .cross(new Vector3(atoms[2].x - atoms[1].x, atoms[2].y - atoms[1].y, atoms[2].z - atoms[1].z)).normalize();
  return { center, normal };
}
function makeRings(group) {
  const rings = [];
  if (group.type === 'protein') {
    const residues = new Map();
    group.atoms.forEach((atom, i) => {
      if (!residues.has(atom.residue)) residues.set(atom.residue, new Map());
      residues.get(atom.residue).set(atom.atomName, i);
    });
    for (const [residue, atoms] of residues) {
      const resName = group.atoms[atoms.values().next().value].resName;
      const names = resName === 'PHE' || resName === 'TYR' ?
        [['CG', 'CD1', 'CE1', 'CZ', 'CE2', 'CD2']] :
        resName === 'HIS' ? [['CG', 'ND1', 'CE1', 'NE2', 'CD2']] :
        resName === 'TRP' ? [['CD2', 'CE2', 'CZ2', 'CH2', 'CZ3', 'CE3']] : [];
      for (const ring of names) if (ring.every(name => atoms.has(name)))
        rings.push({ residue, resName, indices: ring.map(name => atoms.get(name)) });
    }
    return rings;
  }
  // Looser radii than elements.js: protein ring bonds are perceived from imprecise crystal coordinates.
  const covalent = { C: 0.77, N: 0.75, O: 0.73, S: 1.02 };
  const adjacency = group.atoms.map(() => []);
  for (let i = 0; i < group.atoms.length; i++) for (let j = i + 1; j < group.atoms.length; j++) {
    const a = group.atoms[i], b = group.atoms[j];
    if (!covalent[a.element] || !covalent[b.element]) continue;
    const d2 = distance2(a, b);
    if (d2 > 0.95 ** 2 && d2 < Math.min(1.55, covalent[a.element] + covalent[b.element] + 0.18) ** 2) {
      adjacency[i].push(j); adjacency[j].push(i);
    }
  }
  const seen = new Set();
  for (let start = 0; start < adjacency.length; start++) {
    const walk = (current, path) => {
      for (const next of adjacency[current]) {
        if (next === start && path.length >= 5) {
          const signature = [...path].sort((a, b) => a - b).join(',');
          if (seen.has(signature)) continue;
          const atoms = path.map(i => group.atoms[i]);
          if (new Set(atoms.map(atom => atom.residue)).size !== 1) continue;
          const { center, normal } = ringGeometry(atoms);
          if (atoms.some(atom => Math.abs(new Vector3(atom.x, atom.y, atom.z).sub(center).dot(normal)) > 0.18)) continue;
          if (path.some((index, i) => distance2(group.atoms[index], group.atoms[path[(i + 1) % path.length]]) > 1.49 ** 2)) continue;
          seen.add(signature);
          rings.push({ residue: atoms[0].residue, resName: atoms[0].resName, indices: [...path] });
        } else if (next > start && path.length < 6 && !path.includes(next)) walk(next, [...path, next]);
      }
    };
    walk(start, [start]);
  }
  return rings;
}
function ringWorld(ring, points) {
  return { ...ring, ...ringGeometry(ring.indices.map(i => points[i])) };
}
function aromaticFeatures(groupA, groupB, pointsA, pointsB, contacts) {
  const ringsA = groupA.rings.map(ring => ringWorld(ring, pointsA));
  const ringsB = groupB.rings.map(ring => ringWorld(ring, pointsB));
  const features = new Map();
  function add(a, b, residueA, residueB, resNameA, resNameB, kind) {
    const d2 = a.distanceToSquared(b), key = residueA + '|' + residueB;
    if (contacts.get(key)?.kind === 'clash') return;
    const old = features.get(key);
    if (old && (contactRank[old.kind] > contactRank[kind] ||
        old.kind === kind && old.d2 <= d2)) return;
    features.set(key, { a: a.toArray(), b: b.toArray(), aResidue: residueA, bResidue: residueB,
      aResName: resNameA, bResName: resNameB, d2, kind });
  }
  for (const a of ringsA) for (const b of ringsB) {
    const delta = b.center.clone().sub(a.center), d2 = delta.lengthSq();
    if (d2 < 3 ** 2 || d2 > 5.5 ** 2) continue;
    const parallel = Math.abs(a.normal.dot(b.normal)) >= Math.cos(Math.PI / 6);
    const offsetA = Math.sqrt(Math.max(0, d2 - delta.dot(a.normal) ** 2));
    const offsetB = Math.sqrt(Math.max(0, d2 - delta.dot(b.normal) ** 2));
    if (parallel && offsetA <= 2 && offsetB <= 2)
      add(a.center, b.center, a.residue, b.residue, a.resName, b.resName, 'piStack');
  }
  for (const ring of ringsA) for (const index of groupB.cations) {
    const atom = pointsB[index], cation = new Vector3(atom.x, atom.y, atom.z);
    const delta = cation.clone().sub(ring.center), d2 = delta.lengthSq();
    if (d2 >= 3 ** 2 && d2 <= 6 ** 2 && Math.sqrt(Math.max(0, d2 - delta.dot(ring.normal) ** 2)) <= 2)
      add(ring.center, cation, ring.residue, atom.residue, ring.resName, atom.resName, 'cationPi');
  }
  for (const ring of ringsB) for (const index of groupA.cations) {
    const atom = pointsA[index], cation = new Vector3(atom.x, atom.y, atom.z);
    const delta = cation.clone().sub(ring.center), d2 = delta.lengthSq();
    if (d2 >= 3 ** 2 && d2 <= 6 ** 2 && Math.sqrt(Math.max(0, d2 - delta.dot(ring.normal) ** 2)) <= 2)
      add(cation, ring.center, atom.residue, ring.residue, atom.resName, ring.resName, 'cationPi');
  }
  const extras = [];
  for (const [key, feature] of features) {
    const old = contacts.get(key);
    if (old) {
      if ((contactRank[feature.kind] || 0) > (contactRank[old.kind] || 0)) contacts.set(key, feature);
    } else extras.push(feature);
  }
  return extras;
}
function distance2(a, b) {
  const x = a.x - b.x, y = a.y - b.y, z = a.z - b.z;
  return x * x + y * y + z * z;
}
function ownSasa(group) {
  if (group.type !== 'protein') return new Map();
  const points = worldPoints(group, new Matrix4().identity().toArray());
  const ownGrid = grid(points), result = new Map();
  for (let i = 0; i < points.length; i++) {
    const atom = points[i], probe = atom.r + 1.4, neighborsHere = neighbors(ownGrid, atom);
    let exposed = 0;
    for (const direction of sphere) {
      const point = { x: atom.x + direction[0] * probe, y: atom.y + direction[1] * probe, z: atom.z + direction[2] * probe };
      if (!neighborsHere.some(j => j !== i && distance2(point, points[j]) < (points[j].r + 1.4) ** 2)) exposed++;
    }
    const previous = result.get(atom.residue) || { resName: atom.resName, area: 0 };
    previous.area += exposed * 4 * Math.PI * probe * probe / sphere.length;
    result.set(atom.residue, previous);
  }
  return result;
}
function buried(a, b, gridA, gridB, candidates) {
  let loss = 0;
  const byResidue = new Map();
  for (const i of candidates) {
    const atom = a[i], probe = atom.r + 1.4;
    const own = neighbors(gridA, atom), other = neighbors(gridB, atom);
    let blocked = 0;
    for (const direction of sphere) {
      const point = { x: atom.x + direction[0] * probe, y: atom.y + direction[1] * probe, z: atom.z + direction[2] * probe };
      if (own.some(j => j !== i && distance2(point, a[j]) < (a[j].r + 1.4) ** 2)) continue;
      if (other.some(j => distance2(point, b[j]) < (b[j].r + 1.4) ** 2)) blocked++;
    }
    const area = blocked * 4 * Math.PI * probe * probe / sphere.length;
    loss += area;
    byResidue.set(atom.residue, (byResidue.get(atom.residue) || 0) + area);
  }
  return { loss, byResidue };
}
function basicAtom(atom) {
  return positive.has(atom.resName) && atom.element === 'N' &&
    ['NZ', 'NE', 'NH1', 'NH2', 'ND1', 'NE2'].includes(atom.atomName);
}
function acidicAtom(atom) {
  return negative.has(atom.resName) && atom.element === 'O' &&
    ['OD1', 'OD2', 'OE1', 'OE2'].includes(atom.atomName);
}
function metalContact(a, b, d2) {
  return d2 >= 0.5 ** 2 && d2 <= 3 ** 2 &&
    (coordinatesMetal(a.element, b.element) || coordinatesMetal(b.element, a.element));
}
function disulfide(a, b, d2) {
  return a.element === 'S' && b.element === 'S' && a.atomName === 'SG' && b.atomName === 'SG' &&
    d2 >= 1.7 ** 2 && d2 <= 2.4 ** 2;
}
// Polar beats hydrophobic only when its atoms are closer, so a Ser OG...Cys SG contact is not hidden by a farther CB...CB one.
function preferred(kind, d2, old) {
  if (!old) return true;
  const rank = contactRank[kind] || 0, oldRank = contactRank[old.kind] || 0;
  if ((kind === 'polar' && old.kind === 'hydrophobic') || (kind === 'hydrophobic' && old.kind === 'polar'))
    return d2 < old.d2;
  return rank > oldRank || kind === old.kind && d2 < old.d2;
}
function contactKind(a, b, d2) {
  if (metalContact(a, b, d2)) return 'metal';
  if (disulfide(a, b, d2)) return null;
  if (d2 < (a.r + b.r - 0.6) ** 2) return 'clash';
  if (d2 <= 4 ** 2 && ((basicAtom(a) && acidicAtom(b)) || (basicAtom(b) && acidicAtom(a)))) return 'salt';
  if (hbondCandidate(a, b, d2)) return 'hbond';
  if (a.element === 'C' && b.element === 'C' && d2 <= 4 ** 2) return 'hydrophobic';
  if (d2 <= 4 ** 2 && ['N', 'O', 'S'].includes(a.element) && ['N', 'O', 'S'].includes(b.element)) return 'polar';
  return null;
}
function affinity(contacts, a, b, buriedA, buriedB) {
  if (a.type !== 'protein' || b.type !== 'protein' || !contacts.size) return null;
  const bins = { CC: 0, AC: 0, PP: 0, AP: 0 };
  for (const line of contacts.values()) {
    const first = icClass[line.aResName], second = icClass[line.bResName];
    if (!first || !second) continue;
    const key = [first, second].sort().join('');
    if (key in bins) bins[key]++;
  }
  const nis = { A: 0, C: 0, P: 0 };
  for (const [group, burial] of [[a, buriedA], [b, buriedB]]) {
    for (const [residue, info] of group.ownSasa) {
      const max = maxSasa[info.resName], type = nisClass[info.resName];
      if (max && type && Math.max(0, info.area - (burial.get(residue) || 0)) / max >= 0.05) nis[type]++;
    }
  }
  const total = nis.A + nis.C + nis.P;
  if (!total) return null;
  const apolar = 100 * nis.A / total, charged = 100 * nis.C / total;
  return -0.09459 * bins.CC - 0.10007 * bins.AC + 0.19577 * bins.PP - 0.22671 * bins.AP +
    0.18681 * apolar + 0.13810 * charged - 15.9433;
}
function pairScore(a, b, gridA, gridB, groupA, groupB, fast = false) {
  const proteinPair = groupA.type === 'protein' && groupB.type === 'protein';
  const needsArea = proteinPair && !fast;
  const contacts = new Map(), clashSites = new Map(), nearA = needsArea ? new Set() : null, nearB = needsArea ? new Set() : null;
  const nearby = [];
  for (let i = 0; i < a.length; i++) {
    const p = a[i];
    for (const j of neighbors(gridB, p, needsArea ? 2 : 1, nearby)) {
      const q = b[j], d2 = distance2(p, q);
      if (needsArea && d2 < 100) { nearA.add(i); nearB.add(j); }
      if (d2 > 5.5 ** 2) continue;
      const aKey = groupA.type === 'ligand' ? `${p.residue}:${i}` : p.residue;
      const bKey = groupB.type === 'ligand' ? `${q.residue}:${j}` : q.residue;
      const label = `${aKey}|${bKey}`;
      const kind = contactKind(p, q, d2), old = contacts.get(label);
      if (preferred(kind, d2, old))
        contacts.set(label, { a: [p.x, p.y, p.z], b: [q.x, q.y, q.z],
          aKey, bKey, aResidue: p.residue, bResidue: q.residue,
          aResName: p.resName, bResName: q.resName, d2, kind });
      if (d2 < (p.r + q.r - 0.6) ** 2 && !metalContact(p, q, d2) && !disulfide(p, q, d2)) {
        const overlap = p.r + q.r - Math.sqrt(d2);
        if (!clashSites.has(label) || overlap > clashSites.get(label).overlap)
          clashSites.set(label, { a: [p.x, p.y, p.z], b: [q.x, q.y, q.z],
            aResidue: p.residue, bResidue: q.residue, overlap, limit: p.r + q.r - 0.6 });
      }
    }
  }
  const aromatic = aromaticFeatures(groupA, groupB, a, b, contacts);
  const lines = winnowLines([...contacts.values()].filter(line => line.kind && line.kind !== 'clash').concat(aromatic));
  const sites = [...clashSites.values()].sort((a, b) => b.overlap - a.overlap).slice(0, 64);
  if (!proteinPair || fast) return { contacts: lines.length, clashes: clashSites.size, bsa: null, affinity: null,
    clashSites: sites, lines };
  const lossA = buried(a, b, gridA, gridB, nearA), lossB = buried(b, a, gridB, gridA, nearB);
  const bsa = (lossA.loss + lossB.loss) / 2;
  return { contacts: lines.length, clashes: clashSites.size, bsa,
    affinity: affinity(contacts, groupA, groupB, lossA.byResidue, lossB.byResidue),
    clashSites: sites, lines };
}
function bounds(points) {
  const box = { min: [Infinity, Infinity, Infinity], max: [-Infinity, -Infinity, -Infinity] };
  for (const p of points) for (let i = 0; i < 3; i++) {
    const value = i === 0 ? p.x : i === 1 ? p.y : p.z;
    box.min[i] = Math.min(box.min[i], value);
    box.max[i] = Math.max(box.max[i], value);
  }
  return box;
}
function apart(a, b) {
  return [0, 1, 2].some(i => a.min[i] > b.max[i] + 10 || b.min[i] > a.max[i] + 10);
}
function frame(group, matrix) {
  const cached = frameCache.get(group.id);
  if (cached && matrix.every((value, i) => value === cached.matrix[i])) return cached;
  const points = worldPoints(group, matrix);
  const result = { matrix, points, grid: grid(points), bounds: bounds(points) };
  frameCache.set(group.id, result);
  return result;
}
function score(message) {
  const transforms = new Map(message.transforms.map(item => [item.id, item.matrix]));
  const models = [...groups.values()].filter(group => transforms.has(group.id));
  const frames = new Map(models.map(group => [group.id, frame(group, transforms.get(group.id))]));
  const nextPairCache = new Map();
  const pairs = [];
  for (let i = 0; i < models.length; i++) for (let j = i + 1; j < models.length; j++) {
    const a = models[i], b = models[j];
    const fa = frames.get(a.id), fb = frames.get(b.id), key = `${a.id}|${b.id}`;
    const cached = pairCache.get(key);
    let result;
    if (cached && cached.a === fa && cached.b === fb) {
      result = cached.result;
    } else {
      result = apart(fa.bounds, fb.bounds) ? { contacts: 0, clashes: 0, bsa: 0, affinity: null, clashSites: [], lines: [] } :
        pairScore(fa.points, fb.points, fa.grid, fb.grid, a, b, message.fast);
      result.lines.forEach(line => { line.aGroup = a.id; line.bGroup = b.id; });
      result.clashSites.forEach(site => { site.aGroup = a.id; site.bGroup = b.id; });
    }
    nextPairCache.set(key, { a: fa, b: fb, result });
    pairs.push({ a: a.id, b: b.id, ...result });
  }
  pairCache = nextPairCache;
  self.postMessage({ type: 'score', revision: message.revision, fast: message.fast, transforms: message.transforms, pairs });
}

const moved = (a, b) => Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z);
// Whole-ligand Optimize: repair strongly distorted input, then relax alone or refine against nearby objects.
// Returns { positions } or null when nothing needs to move.
function optimizeWholeLigand(message, designated) {
  const { atoms, bonds } = message;
  const projected = planarizeSp2Geometry(atoms, bonds);
  // A looser pass only detects strongly non-planar input; its result is not used as geometry.
  const distorted = planarizeSp2Geometry(atoms, bonds, 1).some((atom, i) => moved(atom, atoms[i]) > 0.05);
  const needsInternalRelax = distorted || hasInvertedStereo(atoms, designated) || cageDistortion(atoms, bonds) > 0.2 ||
    hasDistortedAromaticBonds(projected, bonds) ||
    message.relaxInternal && atoms.length <= 24 && hasDistortedBondLengths(projected, bonds);
  // Relaxing from the original input (not the planarized copy) keeps a second click a no-op.
  let start = needsInternalRelax ? relaxMolecule(atoms, bonds, { stereo: designated }) : projected;
  const bounds = [[Infinity, -Infinity], [Infinity, -Infinity], [Infinity, -Infinity]];
  for (const atom of atoms) for (const [axis, value] of [atom.x, atom.y, atom.z].entries()) {
    bounds[axis][0] = Math.min(bounds[axis][0], value - 26);
    bounds[axis][1] = Math.max(bounds[axis][1], value + 26);
  }
  const environment = message.transforms.flatMap(item => {
    const group = groups.get(item.id);
    return group && item.id !== message.id ? worldPoints(group, item.matrix)
      .filter(atom => atom.x >= bounds[0][0] && atom.x <= bounds[0][1] &&
        atom.y >= bounds[1][0] && atom.y <= bounds[1][1] &&
        atom.z >= bounds[2][0] && atom.z <= bounds[2][1])
      .map(atom => ({ ...atom, groupId: item.id, groupType: group.type })) : [];
  });
  // Beside other objects, never let the cosmetic projection add a clash or invert stereo: keep the input pose then,
  // so a later click neither applies that projection nor sees it as a move.
  if (!needsInternalRelax && environment.length && (clashCount(projected, environment) > clashCount(atoms, environment) ||
      hasInvertedStereo(projected, designated))) start = atoms;
  const { tick, deadline } = progressReporter(message.revision);
  const targetType = message.targetId === null ? 'mixed' : groups.get(message.targetId)?.type;
  // Each refinement gets only what is left of the one shared budget (a refinement always runs its first pass).
  const refine = pose => refineLigand(pose, bonds, environment, message.targetId, targetType,
    Math.max(1, deadline - performance.now()), tick, designated);
  const hasTime = () => performance.now() < deadline;
  let result = environment.length ? settleRefinement(start, bonds, environment, designated, refine, hasTime) :
    { positions: (needsInternalRelax ? start : relaxMolecule(atoms, bonds, { stereo: designated }))
      .map(atom => [atom.x, atom.y, atom.z]) };
  if (!result && start.some((atom, i) => moved(atom, atoms[i]) > 0.01))
    result = { positions: start.map(atom => [atom.x, atom.y, atom.z]) };
  const unchanged = result?.positions?.every(([x, y, z], i) => moved({ x, y, z }, atoms[i]) < 0.01);
  return unchanged ? null : result;
}
self.onmessage = event => {
  const message = event.data;
  if (message.type === 'add') {
    message.group.hbondRoles = prepareHbondRoles(message.group);
    message.group.ownSasa = message.fastOnly ? new Map() : ownSasa(message.group);
    message.group.rings = makeRings(message.group);
    message.group.cations = message.group.type === 'protein' ? message.group.atoms.flatMap((atom, i) =>
      (atom.resName === 'LYS' && atom.atomName === 'NZ' ||
       atom.resName === 'ARG' && ['NE', 'NH1', 'NH2'].includes(atom.atomName)) ? [i] : []) : [];
    groups.set(message.group.id, message.group);
    frameCache.delete(message.group.id);
    pairCache.clear();
  }
  if (message.type === 'score') score(message);
  if (message.type === 'updateAtoms') {
    const group = groups.get(message.id);
    if (group && group.atoms.length === message.positions.length) {
      group.atoms.forEach((atom, i) => {
        [atom.x, atom.y, atom.z] = message.positions[i];
      });
      if (message.chemistryPositions && group.chemistryAtoms?.length === message.chemistryPositions.length) {
        group.chemistryAtoms.forEach((atom, i) => { [atom.x, atom.y, atom.z] = message.chemistryPositions[i]; });
        group.hbondRoles = prepareHbondRoles(group);
      }
      group.rings = makeRings(group);
      frameCache.delete(message.id);
      pairCache.clear();
    }
  }
  if (message.type === 'optimizeLigand') {
    const designated = message.stereo || [];
    let result;
    if (message.fixed?.length) {
      // A dragged atom selection stays put; the rest snaps back to ideal geometry around it.
      const relaxed = relaxMolecule(message.atoms, message.bonds, { stereo: designated, fixed: message.fixed, tether: 0.05 });
      result = { positions: relaxed.map(atom => [atom.x, atom.y, atom.z]) };
    } else {
      result = optimizeWholeLigand(message, designated);
    }
    self.postMessage({ type: message.type, revision: message.revision, id: message.id, result });
  }
  if (message.type === 'addLigandAtom') {
    const environment = editEnvironment(message, [message.atoms[message.anchor]]);
    const position = addAtomPosition(message.atoms, message.bonds, message.anchor, message.element,
      environment, message.order, message.preferred);
    const positions = position && relaxAddedGeometry(
      [...message.atoms, { x: position[0], y: position[1], z: position[2], element: message.element }],
      [...message.bonds, [message.anchor, message.atoms.length, message.order]],
      message.atoms.length, environment, { editedAtom: message.anchor })
      .map(atom => [atom.x, atom.y, atom.z]);
    self.postMessage({ type: 'addLigandAtom', revision: message.revision, id: message.id, positions });
  }
  if (message.type === 'changeAtomGeometry') {
    const environment = editEnvironment(message, [message.atoms[message.index]]);
    const atoms = message.bonds.length ? relaxAddedGeometry(message.atoms, message.bonds,
      message.atoms.length, environment, { editedAtom: message.index }) : message.atoms;
    self.postMessage({ type: message.type, revision: message.revision, id: message.id,
      positions: atoms.map(atom => [atom.x, atom.y, atom.z]) });
  }
  if (message.type === 'addFragment') {
    const environment = editEnvironment(message, [message.atoms[message.anchor]]);
    const result = message.fragment === 'peg' && message.pegPath ?
      pegFragment(message.atoms, message.bonds, message.anchor, message.preferred,
        message.repeats, message.pegSide, message.pegPath) :
      message.fuseBond ? fuseRing(message.atoms, message.bonds, ...message.fuseBond,
      message.fragment, environment) : buildFragment(message.atoms, message.bonds, message.anchor,
      message.fragment, environment, message.preferred, message.replaceRoot, message.repeats,
      message.pegSide);
    if (result) {
      const template = ringTemplates[message.fragment];
      const ring = template && { size: template.elements.length, aromatic: !!template.doubles.length,
        start: message.atoms.length, fused: !!message.fuseBond,
        a: message.fuseBond?.[0], b: message.fuseBond?.[1] };
      const iterations = message.fragment === 'peg' ? Math.max(12, Math.min(96,
        Math.floor(2400 / Math.max(1, result.atoms.length - message.atoms.length)))) : 180;
      result.atoms = relaxAddedGeometry(result.atoms, result.bonds, message.atoms.length,
        environment, ring, iterations);
    }
    self.postMessage({ type: 'addFragment', revision: message.revision, id: message.id, result });
  }
  if (message.type === 'joinLigands') {
    const environment = editEnvironment({ ...message, transforms: message.transforms.filter(item =>
      item.id !== message.bId) }, [message.aAtoms[message.aIndex]]);
    const atoms = joinLigandPose(message.aAtoms, message.aBonds, message.aIndex,
      message.bAtoms, message.bBonds, message.bIndex, environment);
    self.postMessage({ type: message.type, revision: message.revision, id: message.id,
      bId: message.bId, atoms });
  }
  if (message.type === 'bridgePeg') {
    const environment = editEnvironment({ ...message, transforms: message.transforms.filter(item =>
      item.id !== message.bId) }, [message.atoms[message.anchor], message.atoms[message.target]]);
    const result = pegFragment(message.atoms, message.bonds, message.anchor,
      message.preferred, message.repeats, message.pegSide, message.pegPath, message.target);
    if (result) result.atoms = relaxAddedGeometry(result.atoms, result.bonds,
      message.atoms.length, environment, null, Math.max(16, Math.min(96,
        Math.floor(2400 / Math.max(1, result.atoms.length - message.atoms.length)))));
    self.postMessage({ type: 'bridgePeg', revision: message.revision, id: message.id,
      bId: message.bId, result });
  }
  if (message.type === 'placeFragment') {
    const environment = editEnvironment(message, [{ x: message.center[0], y: message.center[1], z: message.center[2] }]);
    const result = message.kind === 'peg' && message.pegPath ?
      pegFragment([{ x: message.center[0], y: message.center[1], z: message.center[2], element: 'O' }],
        [], 0, message.preferred, message.repeats, message.pegSide, message.pegPath) :
      standaloneFragment(message.kind, message.center, message.right, message.up,
      environment, message.preferred, message.repeats, message.pegSide);
    if (result?.bonds.length) {
      const template = ringTemplates[message.kind];
      const ring = template && { size: template.elements.length, aromatic: !!template.doubles.length, start: 0 };
      result.atoms = relaxAddedGeometry(result.atoms, result.bonds, 0, environment, ring,
        message.kind === 'peg' ? Math.max(12, Math.min(96,
          Math.floor(2400 / result.atoms.length))) : 180);
    }
    self.postMessage({ type: message.type, revision: message.revision, result });
  }
  if (message.type === 'closeRing' || message.type === 'editBondOrder') {
    const environment = editEnvironment(message, [message.atoms[message.start], message.atoms[message.end]]);
    const startNeighbors = new Set(message.bonds.flatMap(([a, b]) =>
      a === message.start ? [b] : b === message.start ? [a] : []));
    const triangle = message.type === 'closeRing' && message.bonds.some(([a, b]) =>
      a === message.end && startNeighbors.has(b) || b === message.end && startNeighbors.has(a));
    let positions = closeRingGeometry(message.atoms, message.bonds, message.start,
      message.end, message.order, environment, message.type === 'editBondOrder');
    if (positions) {
      const atoms = message.atoms.map((atom, i) => ({ ...atom,
        x: positions[i][0], y: positions[i][1], z: positions[i][2] }));
      const bonds = message.type === 'closeRing' ?
        [...message.bonds, [message.start, message.end, message.order]] :
        message.bonds.map(([a, b, order]) => a === message.start && b === message.end ||
          a === message.end && b === message.start ? [a, b, message.order] : [a, b, order]);
      let relaxed = atoms;
      for (let pass = 0; pass < (triangle ? 3 : 1); pass++)
        relaxed = relaxAddedGeometry(relaxed, bonds, atoms.length, environment,
          { editedAtoms: [message.start, message.end] });
      positions = relaxed.map(atom => [atom.x, atom.y, atom.z]);
    }
    self.postMessage({ type: message.type, revision: message.revision, id: message.id, positions });
  }
  if (message.type === 'optimizePpi') {
    const byId = new Map(message.transforms.map(item => [item.id, item]));
    const a = byId.get(message.a), b = byId.get(message.b);
    const followerIds = new Set(message.followers || []);
    const fixed = a && groups.get(a.id) ? worldPoints(groups.get(a.id), a.matrix) : [];
    const moving = b && groups.get(b.id) ? worldPoints(groups.get(b.id), b.matrix) : [];
    const followers = message.transforms.flatMap(item => followerIds.has(item.id) && groups.get(item.id) ?
      worldPoints(groups.get(item.id), item.matrix) : []);
    const obstacles = message.transforms.flatMap(item => item.id !== message.a && item.id !== message.b &&
      !followerIds.has(item.id) && groups.get(item.id) ? worldPoints(groups.get(item.id), item.matrix) : []);
    let result = null, currentMoving = moving, currentFollowers = followers;
    const accumulated = new Matrix4();
    let before = null;
    // Keep refining until a pass finds nothing better (a local minimum) or the time limit; progress goes to the UI.
    const { deadline, tick } = progressReporter(message.revision);
    let converged = false;
    for (let pass = 0; pass < 8 && (!pass || performance.now() < deadline); pass++) {
      const step = optimizePpi(fixed, currentMoving, currentFollowers, obstacles, deadline, tick);
      if (!step) { converged = performance.now() < deadline; break; }
      if (!before) before = step.before;
      result = step;
      const [x, y, z] = step.rotation;
      const turn = new Quaternion().setFromAxisAngle(new Vector3(0, 0, 1), z)
        .multiply(new Quaternion().setFromAxisAngle(new Vector3(0, 1, 0), y))
        .multiply(new Quaternion().setFromAxisAngle(new Vector3(1, 0, 0), x));
      const center = new Vector3(...step.center);
      const delta = new Matrix4().makeTranslation(...step.translation)
        .multiply(new Matrix4().makeTranslation(...step.center))
        .multiply(new Matrix4().makeRotationFromQuaternion(turn))
        .multiply(new Matrix4().makeTranslation(-center.x, -center.y, -center.z));
      accumulated.premultiply(delta);
      const moved = atom => {
        const point = new Vector3(atom.x, atom.y, atom.z).applyMatrix4(delta);
        return { ...atom, x: point.x, y: point.y, z: point.z };
      };
      currentMoving = currentMoving.map(moved);
      currentFollowers = currentFollowers.map(moved);
    }
    const transforms = [];
    if (result) {
      const turn = new Quaternion().setFromRotationMatrix(accumulated);
      for (const id of [message.b, ...followerIds]) {
        const item = byId.get(id);
        if (!item) continue;
        const position = new Vector3(...item.matrix.slice(12, 15)).applyMatrix4(accumulated);
        const rotation = turn.clone().multiply(new Quaternion(...item.rotation));
        transforms.push({ id, state: { position: position.toArray(), rotation: rotation.toArray() } });
      }
    }
    self.postMessage({ type: 'optimizePpi', revision: message.revision, transforms, before, after: result?.after, converged });
  }
};
