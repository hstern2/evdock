const covalent = { C: 0.77, N: 0.71, O: 0.66, S: 1.04, P: 1.07, F: 0.57, CL: 1.02, BR: 1.20, I: 1.39 };
const radii = { C: 1.7, N: 1.55, O: 1.52, S: 1.8, P: 1.8, F: 1.47, CL: 1.75, BR: 1.85, I: 1.98 };
const valence = { C: 4, N: 3, O: 2, S: 2, P: 3, F: 1, CL: 1, BR: 1, I: 1 };
const metal = new Set(['ZN', 'MG', 'CA', 'FE', 'MN', 'CU', 'CO', 'NI']);
const xyz = atom => [atom.x, atom.y, atom.z];
const length = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
const bondLength = (a, b) => covalent[a] + covalent[b];

export function canGrow(atoms, bonds, anchor) {
  const element = atoms[anchor]?.element;
  const charge = atoms[anchor]?.formalCharge || 0;
  const capacity = element === 'N' && charge > 0 ? 4 : element === 'O' && charge > 0 ? 3 :
    element === 'N' && charge < 0 ? 2 : element === 'O' && charge < 0 ? 1 : valence[element];
  const used = bonds.reduce((sum, [a, b, order = 1]) =>
    sum + (a === anchor || b === anchor ? (order === 4 ? 1.5 : order) : 0), 0);
  return !!capacity && used < capacity;
}

export function addAtomPosition(atoms, bonds, anchor, element, environment = []) {
  if (!atoms[anchor] || !covalent[element] || !canGrow(atoms, bonds, anchor)) return null;
  const origin = xyz(atoms[anchor]);
  const neighbors = bonds.flatMap(([a, b, order = 1]) => a === anchor ? [{ index: b, order }] :
    b === anchor ? [{ index: a, order }] : []);
  const bond = bondLength(atoms[anchor].element, element);
  const planar = neighbors.some(item => item.order === 2 || item.order === 4) ||
    neighbors.length >= 2 && neighbors.reduce((sum, item) => sum + item.order, 0) >= 3;
  const angle = neighbors.some(item => item.order === 3) ? Math.PI :
    planar ? 2 * Math.PI / 3 : 109.5 * Math.PI / 180;
  const angleTerms = neighbors.map(item => {
    const point = xyz(atoms[item.index]);
    const adjacent = length(origin, point);
    return { point, distance: Math.sqrt(bond ** 2 + adjacent ** 2 - 2 * bond * adjacent * Math.cos(angle)) };
  });
  const excluded = new Set([anchor, ...neighbors.map(item => item.index)]);
  const internal = atoms.flatMap((atom, index) => excluded.has(index) ? [] : [atom]);
  const nearby = environment.filter(atom => length(origin, xyz(atom)) < 8);
  function evaluate(point) {
    let energy = 0;
    const gradient = [0, 0, 0];
    function distanceTerm(other, target, strength, repulsive = false) {
      const dx = point[0] - other[0], dy = point[1] - other[1], dz = point[2] - other[2];
      const distance = Math.max(1e-5, Math.hypot(dx, dy, dz));
      const delta = distance - target;
      if (repulsive && delta >= 0) return;
      energy += strength * delta * delta;
      const slope = 2 * strength * delta / distance;
      gradient[0] += slope * dx; gradient[1] += slope * dy; gradient[2] += slope * dz;
    }
    distanceTerm(origin, bond, 75);
    for (const term of angleTerms) distanceTerm(term.point, term.distance, 18);
    for (const atom of internal) distanceTerm(xyz(atom), (radii[element] + (radii[atom.element] || 1.7)) - 0.55, 18, true);
    for (const atom of nearby) {
      const coordinated = metal.has(atom.element) && ['N', 'O', 'S'].includes(element);
      distanceTerm(xyz(atom), coordinated ? 1.75 : radii[element] + (radii[atom.element] || 1.7) - 0.6, 28, true);
    }
    return { energy, gradient };
  }
  let best = null;
  for (let seed = 0; seed < 64; seed++) {
    const z = 1 - 2 * (seed + 0.5) / 64;
    const turn = seed * Math.PI * (3 - Math.sqrt(5));
    const r = Math.sqrt(1 - z * z);
    let point = [origin[0] + bond * r * Math.cos(turn), origin[1] + bond * r * Math.sin(turn), origin[2] + bond * z];
    let state = evaluate(point);
    for (let iteration = 0; iteration < 60; iteration++) {
      const force = Math.hypot(...state.gradient);
      if (force < 1e-4) break;
      let step = Math.min(0.04, 0.2 / force), next = null;
      for (let attempt = 0; attempt < 8; attempt++, step *= 0.5) {
        const candidate = point.map((value, axis) => value - step * state.gradient[axis]);
        const score = evaluate(candidate);
        if (score.energy < state.energy - 1e-8) { next = { point: candidate, score }; break; }
      }
      if (!next) break;
      point = next.point; state = next.score;
    }
    if (!best || state.energy < best.energy - 1e-6) best = { point, energy: state.energy };
  }
  return best?.point || null;
}

export function ligandSdf(atoms, bonds, name = 'Ligand') {
  if (!atoms.length || atoms.length > 999 || bonds.length > 999) throw new Error('Ligand size exceeds SDF limits.');
  const lines = [name, 'EvDock', '',
    `${String(atoms.length).padStart(3)}${String(bonds.length).padStart(3)}  0  0  0  0            999 V2000`];
  for (const atom of atoms) lines.push(
    `${atom.x.toFixed(4).padStart(10)}${atom.y.toFixed(4).padStart(10)}${atom.z.toFixed(4).padStart(10)} ${(atom.element[0] + atom.element.slice(1).toLowerCase()).padEnd(3)} 0  0  0  0  0  0  0  0  0  0  0  0`
  );
  for (const [a, b, order = 1] of bonds)
    lines.push(`${String(a + 1).padStart(3)}${String(b + 1).padStart(3)}${String(order).padStart(3)}  0  0  0  0`);
  const charged = atoms.flatMap((atom, index) => atom.formalCharge ? [[index + 1, atom.formalCharge]] : []);
  for (let i = 0; i < charged.length; i += 8) {
    const block = charged.slice(i, i + 8);
    lines.push(`M  CHG${String(block.length).padStart(3)}${block.map(([index, charge]) =>
      `${String(index).padStart(4)}${String(charge).padStart(4)}`).join('')}`);
  }
  return lines.concat('M  END', '$$$$', '').join('\n');
}
