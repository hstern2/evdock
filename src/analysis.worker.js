import { Matrix4, Quaternion, Vector3 } from 'three';

const groups = new Map();
const frameCache = new Map();
let pairCache = new Map();
const radii = { H: 1.2, C: 1.7, N: 1.55, O: 1.52, S: 1.8, P: 1.8, F: 1.47, CL: 1.75, BR: 1.85, I: 1.98 };
const radius = element => radii[element] || 1.7;
const positive = new Set(['ARG', 'LYS', 'HIS']);
const negative = new Set(['ASP', 'GLU']);
const metals = new Set(['ZN', 'MG', 'CA', 'FE', 'MN', 'CU', 'CO', 'NI']);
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
  return group.atoms.map(atom => {
    point.set(atom.x, atom.y, atom.z).applyMatrix4(m);
    return { x: point.x, y: point.y, z: point.z, r: radius(atom.element), element: atom.element,
      residue: atom.residue, resName: atom.resName, atomName: atom.atomName };
  });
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
    ((metals.has(a.element) && ['N', 'O', 'S'].includes(b.element)) ||
     (metals.has(b.element) && ['N', 'O', 'S'].includes(a.element)));
}
function contactKind(a, b, d2) {
  if (metalContact(a, b, d2)) return 'metal';
  if (d2 < (a.r + b.r - 0.6) ** 2) return 'clash';
  if (d2 <= 4 ** 2 && ((basicAtom(a) && acidicAtom(b)) || (basicAtom(b) && acidicAtom(a)))) return 'salt';
  if (d2 >= 2.4 ** 2 && d2 <= 3.5 ** 2 &&
      ((a.element === 'N' && b.element === 'O') || (a.element === 'O' && b.element === 'N'))) return 'hbond';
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
  let clashes = 0;
  for (let i = 0; i < a.length; i++) {
    const p = a[i];
    for (const j of neighbors(gridB, p, needsArea ? 2 : 1, nearby)) {
      const q = b[j], d2 = distance2(p, q);
      if (needsArea && d2 < 100) { nearA.add(i); nearB.add(j); }
      if (d2 <= 5.5 ** 2) {
        const label = p.residue + '|' + q.residue;
        const kind = contactKind(p, q, d2), old = contacts.get(label);
        if (!old || (contactRank[kind] || 0) > (contactRank[old.kind] || 0) ||
            kind === old.kind && d2 < old.d2)
          contacts.set(label, { a: [p.x, p.y, p.z], b: [q.x, q.y, q.z],
            aResidue: p.residue, bResidue: q.residue, aResName: p.resName, bResName: q.resName,
            d2, kind });
      }
      if (d2 < (p.r + q.r - 0.6) ** 2 && !metalContact(p, q, d2)) {
        clashes++;
        const label = p.residue + '|' + q.residue;
        const overlap = p.r + q.r - Math.sqrt(d2);
        if (!clashSites.has(label) || overlap > clashSites.get(label).overlap)
          clashSites.set(label, { a: [p.x, p.y, p.z], b: [q.x, q.y, q.z],
            aResidue: p.residue, bResidue: q.residue, overlap, limit: p.r + q.r - 0.6 });
      }
    }
  }
  const aromatic = aromaticFeatures(groupA, groupB, a, b, contacts);
  const sites = [...clashSites.values()].sort((a, b) => b.overlap - a.overlap).slice(0, 64);
  if (!proteinPair || fast) return { contacts: contacts.size, clashes, bsa: null, affinity: null,
    clashSites: sites, lines: [...contacts.values()].filter(line => line.kind && line.kind !== 'clash').concat(aromatic) };
  const lossA = buried(a, b, gridA, gridB, nearA), lossB = buried(b, a, gridB, gridA, nearB);
  const bsa = (lossA.loss + lossB.loss) / 2;
  return { contacts: contacts.size, clashes, bsa,
    affinity: affinity(contacts, groupA, groupB, lossA.byResidue, lossB.byResidue),
    clashSites: sites, lines: [...contacts.values()].filter(line => line.kind && line.kind !== 'clash').concat(aromatic) };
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

function cleanup(message) {
  const bodies = message.transforms.map(item => {
    const group = groups.get(item.id);
    if (!group) return null;
    const points = worldPoints(group, item.matrix);
    const center = points.reduce((sum, p) => sum.add(new Vector3(p.x, p.y, p.z)), new Vector3())
      .divideScalar(points.length || 1);
    return { item, group, points, center, grid: grid(points) };
  }).filter(Boolean);
  if (bodies.length < 2) {
    self.postMessage({ type: 'cleanup', revision: message.revision, transforms: [] });
    return;
  }

  const root = bodies.map((_, i) => i);
  const members = bodies.map((_, i) => [i]);
  for (let li = 0; li < bodies.length; li++) {
    if (bodies[li].group.type === 'protein') continue;
    let owner = -1, mostContacts = 0;
    for (let pi = 0; pi < bodies.length; pi++) {
      if (bodies[pi].group.type !== 'protein') continue;
      const residues = new Set(), nearbyAtoms = [];
      let clashes = 0;
      for (const p of bodies[li].points) for (const index of neighbors(bodies[pi].grid, p, 1, nearbyAtoms)) {
        const q = bodies[pi].points[index], d2 = distance2(p, q);
        if (d2 > 5.5 ** 2) continue;
        if (d2 < (p.r + q.r - 0.6) ** 2 && !metalContact(p, q, d2)) clashes++;
        else residues.add(q.residue);
      }
      if (!clashes && residues.size > mostContacts) { owner = pi; mostContacts = residues.size; }
    }
    if (owner >= 0 && mostContacts >= 3) {
      root[li] = owner;
      members[owner].push(li);
      members[li] = [];
    }
  }

  const shifts = bodies.map(() => new Vector3());
  const nearby = [], probe = { x: 0, y: 0, z: 0 };
  function assess(positions, gradients = false, onlyPair = null) {
    const forces = gradients ? bodies.map(() => new Vector3()) : null;
    let clashes = 0, energy = 0;
    for (let i = 0; i < bodies.length; i++) for (let j = i + 1; j < bodies.length; j++) {
      if (onlyPair && (i !== onlyPair[0] || j !== onlyPair[1])) continue;
      const a = bodies[i], b = bodies[j];
      const ox = positions[i].x - positions[j].x;
      const oy = positions[i].y - positions[j].y;
      const oz = positions[i].z - positions[j].z;
      for (const p of a.points) {
        probe.x = p.x + ox; probe.y = p.y + oy; probe.z = p.z + oz;
        for (const index of neighbors(b.grid, probe, 1, nearby)) {
          const q = b.points[index];
          const dx = q.x - p.x - ox, dy = q.y - p.y - oy, dz = q.z - p.z - oz;
          const d2 = dx * dx + dy * dy + dz * dz;
          const limit = p.r + q.r - 0.6;
          const target = limit + 0.01;
          if (d2 >= target * target || metalContact(p, q, d2)) continue;
          if (d2 < limit * limit) clashes++;
          const distance = Math.sqrt(d2);
          const overlap = target - distance;
          energy += overlap * overlap;
          if (!forces) continue;
          let ux = dx, uy = dy, uz = dz;
          if (distance > 1e-6) {
            ux /= distance; uy /= distance; uz /= distance;
          } else {
            ux = b.center.x + positions[j].x - a.center.x - positions[i].x;
            uy = b.center.y + positions[j].y - a.center.y - positions[i].y;
            uz = b.center.z + positions[j].z - a.center.z - positions[i].z;
            let length = Math.hypot(ux, uy, uz);
            if (length < 1e-6) { ux = 1; uy = 0; uz = 0; length = 1; }
            ux /= length; uy /= length; uz /= length;
          }
          forces[i].x -= ux * overlap; forces[i].y -= uy * overlap; forces[i].z -= uz * overlap;
          forces[j].x += ux * overlap; forces[j].y += uy * overlap; forces[j].z += uz * overlap;
        }
      }
    }
    return { clashes, energy, forces };
  }

  let current = assess(shifts, true);
  const initialClashes = current.clashes;
  let best = shifts.map(shift => shift.clone()), bestClashes = initialClashes, bestEnergy = current.energy;
  const iterations = initialClashes > 500 ? 0 : initialClashes > 100 ? 32 : 64;
  for (let iteration = 0; iteration < iterations && current.clashes; iteration++) {
    const strength = Math.max(...current.forces.map(force => force.length()));
    if (strength < 1e-8) break;
    let step = Math.min(0.5, 0.45 / strength);
    let next, candidate;
    for (let attempt = 0; attempt < 9; attempt++, step *= 0.5) {
      candidate = shifts.map((shift, i) => shift.clone().addScaledVector(current.forces[i], step));
      const drift = candidate.reduce((sum, shift) => sum.add(shift), new Vector3()).divideScalar(candidate.length);
      candidate.forEach(shift => shift.sub(drift));
      next = assess(candidate, true);
      if (next.energy < current.energy - 1e-9) break;
      next = null;
    }
    if (!next) break;
    candidate.forEach((shift, i) => shifts[i].copy(shift));
    current = next;
    if (current.clashes < bestClashes || current.clashes === bestClashes && current.energy < bestEnergy) {
      best = shifts.map(shift => shift.clone());
      bestClashes = current.clashes;
      bestEnergy = current.energy;
    }
  }
  function clearPair(seed, i, j, direction) {
    if (direction.lengthSq() < 1e-8) return null;
    direction.normalize();
    const pair = [i, j];
    const moveA = root[i] === root[j] ? [i] : members[root[i]];
    const moveB = root[i] === root[j] ? [j] : members[root[j]];
    function shifted(amount) {
      const candidate = seed.map(shift => shift.clone());
      for (const index of moveA) candidate[index].addScaledVector(direction, -amount / 2);
      for (const index of moveB) candidate[index].addScaledVector(direction, amount / 2);
      const drift = candidate.reduce((sum, shift) => sum.add(shift), new Vector3()).divideScalar(candidate.length);
      candidate.forEach(shift => shift.sub(drift));
      return candidate;
    }
    let lower = 0, upper = 0;
    const near = [];
    for (let amount = 1; amount <= 24; amount += amount >= 10 && amount < 20 ? 0.5 : 1) {
      const trial = shifted(amount), result = assess(trial, false, pair);
      if (amount <= 20 && result.clashes > 0 && result.clashes <= 60)
        near.push({ candidate: trial, clashes: result.clashes, amount });
      if (!result.clashes) { upper = amount; break; }
      lower = amount;
    }
    if (!upper) for (let amount = 26; amount <= 64; amount += 2) {
      if (!assess(shifted(amount), false, pair).clashes) { upper = amount; break; }
      lower = amount;
    }
    if (!upper && !near.length) return null;
    let refined = null;
    if (near.length && Math.max(Math.abs(direction.x), Math.abs(direction.y), Math.abs(direction.z)) > 0.99) {
      near.sort((a, b) => a.clashes - b.clashes || a.amount - b.amount);
      near.length = Math.min(near.length, 4);
      const axis = Math.abs(direction.x) < 0.8 ? new Vector3(1, 0, 0) : new Vector3(0, 1, 0);
      const sideA = axis.addScaledVector(direction, -axis.dot(direction)).normalize();
      const sideB = new Vector3().crossVectors(direction, sideA).normalize();
      const almost = [];
      for (const seed of near) for (const u of [-2, -1, 0, 1, 2]) for (const v of [-2, -1, 0, 1, 2]) {
        if (!u && !v) continue;
        const trial = seed.candidate.map(shift => shift.clone());
        const lateral = sideA.clone().multiplyScalar(u).addScaledVector(sideB, v);
        for (const index of moveA) trial[index].addScaledVector(lateral, -0.5);
        for (const index of moveB) trial[index].addScaledVector(lateral, 0.5);
        const test = assess(trial, false, pair);
        if (test.clashes) {
          if (test.clashes <= 3) almost.push({ candidate: trial, clashes: test.clashes });
          continue;
        }
        const result = assess(trial);
        const option = { candidate: trial, clashes: result.clashes, energy: result.energy,
          displacement: trial.reduce((sum, shift) => sum + shift.lengthSq(), 0) };
        if (!refined || option.clashes < refined.clashes ||
            option.clashes === refined.clashes && option.displacement < refined.displacement) refined = option;
      }
      almost.sort((a, b) => a.clashes - b.clashes);
      for (const seed of almost.slice(0, 8)) for (const u of [-0.5, 0, 0.5])
        for (const v of [-0.5, 0, 0.5]) for (const w of [-0.25, 0, 0.25]) {
          const lateral = sideA.clone().multiplyScalar(u).addScaledVector(sideB, v).addScaledVector(direction, w);
          const trial = seed.candidate.map(shift => shift.clone());
          for (const index of moveA) trial[index].addScaledVector(lateral, -0.5);
          for (const index of moveB) trial[index].addScaledVector(lateral, 0.5);
          if (assess(trial, false, pair).clashes) continue;
          const result = assess(trial);
          const option = { candidate: trial, clashes: result.clashes, energy: result.energy,
            displacement: trial.reduce((sum, shift) => sum + shift.lengthSq(), 0) };
          if (!refined || option.clashes < refined.clashes ||
              option.clashes === refined.clashes && option.displacement < refined.displacement) refined = option;
        }
    }
    if (!upper) return refined;
    for (let step = 0; step < 9; step++) {
      const middle = (lower + upper) / 2;
      if (assess(shifted(middle), false, pair).clashes) lower = middle;
      else upper = middle;
    }
    const candidate = shifted(upper + 0.02);
    const result = assess(candidate);
    const displacement = candidate.reduce((sum, shift) => sum + shift.lengthSq(), 0);
    const straight = { candidate, clashes: result.clashes, energy: result.energy, displacement };
    return refined && (refined.clashes < straight.clashes ||
      refined.clashes === straight.clashes && refined.displacement < straight.displacement) ? refined : straight;
  }
  // A heavily interlocked pose can trap a local gradient. Search short rigid translations
  // along the force, center-to-center, and world axes, then refine the first clearance.
  for (let round = 0; round < 3 && bestClashes; round++) {
    const forces = assess(best, true).forces;
    let winner = null;
    pairSearch: for (let i = 0; i < bodies.length; i++) for (let j = i + 1; j < bodies.length; j++) {
      const pair = [i, j];
      if (!assess(best, false, pair).clashes) continue;
      const center = bodies[j].center.clone().add(best[j]).sub(bodies[i].center).sub(best[i]);
      const force = forces[j].clone().sub(forces[i]);
      const directions = [force, center,
        new Vector3(1, 0, 0), new Vector3(-1, 0, 0),
        new Vector3(0, 1, 0), new Vector3(0, -1, 0),
        new Vector3(0, 0, 1), new Vector3(0, 0, -1)];
      for (const direction of directions) {
        const option = clearPair(best, i, j, direction);
        if (!option || option.clashes >= bestClashes) continue;
        if (!winner || option.clashes < winner.clashes ||
            option.clashes === winner.clashes && option.displacement < winner.displacement)
          winner = option;
      }
      if (winner?.clashes === 0) break pairSearch;
    }
    if (!winner) break;
    best = winner.candidate;
    bestClashes = winner.clashes;
    bestEnergy = winner.energy;
  }
  if (bestClashes >= initialClashes) {
    self.postMessage({ type: 'cleanup', revision: message.revision, transforms: [] });
    return;
  }
  if (bestClashes === 0) {
    let lower = 0, upper = 1;
    for (let i = 0; i < 16; i++) {
      const middle = (lower + upper) / 2;
      if (assess(best.map(shift => shift.clone().multiplyScalar(middle))).clashes === 0) upper = middle;
      else lower = middle;
    }
    best = best.map(shift => shift.multiplyScalar(upper));
  }
  const transforms = bodies.flatMap((body, i) => best[i].lengthSq() > 1e-10 ? [{
    id: body.item.id,
    state: {
      position: new Vector3(...body.item.position).add(best[i]).toArray(),
      rotation: body.item.rotation
    }
  }] : []);
  self.postMessage({ type: 'cleanup', revision: message.revision, transforms });
}
self.onmessage = event => {
  const message = event.data;
  if (message.type === 'add') {
    message.group.ownSasa = message.fastOnly ? new Map() : ownSasa(message.group);
    message.group.rings = makeRings(message.group);
    message.group.cations = message.group.type === 'protein' ? message.group.atoms.flatMap((atom, i) =>
      (atom.resName === 'LYS' && atom.atomName === 'NZ' ||
       atom.resName === 'ARG' && ['NE', 'NH1', 'NH2'].includes(atom.atomName)) ? [i] : []) : [];
    groups.set(message.group.id, message.group);
  }
  if (message.type === 'score') score(message);
  if (message.type === 'cleanup') cleanup(message);
};
