// Roles describe plausible hydrogen-bond partners under conventional protonation.
// Missing or ambiguous chemistry is deliberately left untyped.
const standard = new Set('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(' '));
// Protonation-state aliases map onto their parent residue. Common modified residues keep a standard backbone
// but have no typed side chain; anything else (UNK, unknown caps) stays untyped.
const aliases = { HID: 'HIS', HIE: 'HIS', HIP: 'HIS', HSD: 'HIS', HSE: 'HIS', HSP: 'HIS', CYX: 'CYS', CYM: 'CYS',
  ASH: 'ASP', GLH: 'GLU', LYN: 'LYS' };
const modified = new Set('MSE SEP TPO PTR CSO OCS KCX MLY HYP PCA'.split(' '));
const donors = { ARG: ['NE', 'NH1', 'NH2'], ASN: ['ND2'], GLN: ['NE2'], LYS: ['NZ'], TRP: ['NE1'] };
const acceptors = { ASN: ['OD1'], ASP: ['OD1', 'OD2'], GLN: ['OE1'], GLU: ['OE1', 'OE2'] };
const hydroxyl = { SER: 'OG', THR: 'OG1', TYR: 'OH' };
const hydrogen = atom => atom.element === 'H' || atom.element === 'D';
const polar = atom => atom.element === 'N' || atom.element === 'O';
const squared = (a, b) => (a.x - b.x) ** 2 + (a.y - b.y) ** 2 + (a.z - b.z) ** 2;

export function prepareHbondRoles(group) {
  const atoms = group.chemistryAtoms || group.atoms;
  const adjacency = atoms.map(() => []);
  for (const [a, b, order] of group.chemistryBonds || []) {
    if (!atoms[a] || !atoms[b]) continue;
    adjacency[a].push([b, order]);
    adjacency[b].push([a, order]);
  }
  // For proteins and untyped ligands, associate explicit H only with a unique
  // nearby heavy atom in the same residue. Never infer bond order from distance.
  if (!group.chemistryBonds) {
    const residues = new Map();
    atoms.forEach((atom, i) => {
      if (!residues.has(atom.residue)) residues.set(atom.residue, []);
      residues.get(atom.residue).push(i);
    });
    atoms.forEach((atom, i) => {
      if (!hydrogen(atom)) return;
      const close = residues.get(atom.residue).filter(j => !hydrogen(atoms[j]) &&
        squared(atom, atoms[j]) >= 0.65 ** 2 && squared(atom, atoms[j]) <= 1.25 ** 2);
      if (close.length === 1) adjacency[close[0]].push([i, 1]);
    });
  }
  const heavyCount = atoms.filter(atom => !hydrogen(atom)).length;
  return atoms.flatMap((atom, i) => {
    if (hydrogen(atom)) return [];
    if (!polar(atom)) return [null];
    const links = adjacency[i], hs = links.filter(([j]) => hydrogen(atoms[j])).map(([j]) => j);
    const heavy = links.filter(([j]) => !hydrogen(atoms[j]));
    let donor = false, acceptor = false;
    const { atomName, element, formalCharge } = atom;
    const resName = aliases[atom.resName] || atom.resName;
    const backboneOnly = group.type === 'protein' && modified.has(resName);
    if (group.type === 'protein' && (standard.has(resName) || backboneOnly)) {
      if (element === 'N') {
        if (backboneOnly && atomName !== 'N') return [null];
        donor = atomName === 'N' && resName !== 'PRO' || !!donors[resName]?.includes(atomName);
        // Histidine tautomer and proline terminal protonation require explicit H.
        // An unprotonated histidine nitrogen accepts.
        if (resName === 'HIS' && ['ND1', 'NE2'].includes(atomName)) {
          donor = hs.length > 0;
          acceptor = !donor;
        } else if (atomName === 'N' && resName === 'PRO') donor = hs.length > 0;
      } else {
        acceptor = ['O', 'OXT'].includes(atomName) || !backboneOnly && !!acceptors[resName]?.includes(atomName);
        // Explicit H leaves neutral side-chain hydroxyls able to accept.
        if (!backboneOnly && hydroxyl[resName] === atomName) donor = acceptor = true;
        // Preserve donor-only treatment of other explicitly protonated acceptor oxygens.
        else if (acceptor && hs.length) { donor = true; acceptor = false; }
      }
      if (formalCharge > 0) acceptor = false;
      if (formalCharge < 0) donor = false;
    } else if (group.type === 'ligand') {
      // A single-oxygen ligand is water-like: with bond data when it is neutral with at most two H and no heavy
      // neighbours, and without bond data (PDB-sourced, or an SDF whose store no longer matches) whatever its name,
      // as before. Named waters always qualify.
      if (element === 'O' && heavyCount === 1 && !formalCharge &&
          (group.chemistryBonds && formalCharge === 0 && hs.length <= 2 && links.length === hs.length ||
           !group.chemistryBonds || ['HOH', 'WAT', 'DOD'].includes(atom.resName || atom.residue))) {
        donor = acceptor = true;
      } else if (group.chemistryBonds && Number.isInteger(formalCharge) &&
          links.length && links.every(([, order]) => [1, 2, 3, 4].includes(order))) {
        const valence = links.reduce((sum, [, order]) => sum + (order === 4 ? 1.5 : order), 0);
        if (element === 'O') {
          if (formalCharge === 0 && valence <= 2 && heavy.length) {
            acceptor = true;
            donor = hs.length > 0 || valence === 1;
            // A protonated carboxylic acid OH is a poor acceptor.
            if (donor && heavy.some(([j]) => adjacency[j].some(([k, order]) =>
              k !== i && order === 2 && atoms[k].element === 'O'))) acceptor = false;
          } else if (formalCharge === -1 && valence === 1) acceptor = true;
        } else {
          // Explicit N-H is useful even for amides and aromatic nitrogens.
          donor = hs.length > 0 && formalCharge >= 0 && valence <= 4;
          // Only infer amine/amide H from a simple single-bond environment.
          const singleCarbon = heavy.length > 0 && heavy.every(([j, order]) =>
            order === 1 && atoms[j].element === 'C');
          const conjugated = heavy.some(([j]) => adjacency[j].some(([k, order]) => k !== i && order !== 1));
          // Explicit double/triple bonds to carbon support imine, pyridine
          // (Kekulé representation) and nitrile acceptors. Aromatic bond
          // order alone does not distinguish pyridine from pyrrole.
          if (formalCharge === 0 && !hs.length && valence === 3 &&
              heavy.every(([j, order]) => atoms[j].element === 'C' && [1, 2, 3].includes(order)) &&
              heavy.some(([, order]) => order === 2 || order === 3)) acceptor = true;
          const amide = singleCarbon && heavy.some(([j]) => adjacency[j].some(([k, order]) =>
            k !== i && order === 2 && atoms[k].element === 'O'));
          if (amide && formalCharge === 0 && valence < 3) donor = true;
          if (singleCarbon && !conjugated && formalCharge === 0 && valence <= 3) {
            donor ||= valence < 3;
            acceptor = true;
          }
          if (singleCarbon && !conjugated && formalCharge === 1 && valence < 4) donor = true;
        }
      } else {
        donor = hs.length > 0 && !(formalCharge < 0);
      }
    }
    return [donor || acceptor ? { donor, acceptor, hydrogens: hs } : null];
  });
}

// Explicit D-H-A angle >= 120 degrees and H...A <= 2.6 Å. Without a
// located hydrogen the compatible heavy-atom distance is only a candidate.
function directed(d, a) {
  if (!d.donor || !a.acceptor) return false;
  if (!d.hydrogens.length) return true;
  return d.hydrogens.some(h => {
    const dx = d.x - h.x, dy = d.y - h.y, dz = d.z - h.z;
    const ax = a.x - h.x, ay = a.y - h.y, az = a.z - h.z;
    const dh2 = dx * dx + dy * dy + dz * dz, ha2 = ax * ax + ay * ay + az * az;
    return dh2 >= 0.65 ** 2 && dh2 <= 1.25 ** 2 && ha2 > 0 && ha2 <= 2.6 ** 2 &&
      dx * ax + dy * ay + dz * az <= -0.5 * Math.sqrt(dh2 * ha2);
  });
}

export function hbondCandidate(a, b, d2) {
  return d2 >= 2.4 ** 2 && d2 <= 3.5 ** 2 &&
    ((a.donor && b.acceptor && directed(a, b)) || (b.donor && a.acceptor && directed(b, a)));
}
