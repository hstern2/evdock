import { valenceFor } from './elements.js';
import { ligandSdf } from './ligand-edit.js';

const pubchem = 'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/';
const properties = 'MolecularFormula,MolecularWeight,XLogP,TPSA,Title';
// CIAAW abridged standard atomic weights: https://ciaaw.org/abridged-atomic-weights.htm
const mass = { H: 1.008, D: 2.014, C: 12.011, N: 14.007, O: 15.999,
  F: 18.998, P: 30.974, S: 32.06, CL: 35.45, BR: 79.904, I: 126.904, SE: 78.971 };

function implicitHydrogens(graph) {
  const used = graph.atoms.map(() => 0);
  for (const [a, b, order = 1] of graph.bonds) {
    if (!used.hasOwnProperty(a) || !used.hasOwnProperty(b) || ![1, 2, 3].includes(order)) return null;
    used[a] += order; used[b] += order;
  }
  let hydrogens = 0;
  for (let i = 0; i < graph.atoms.length; i++) {
    const { element, formalCharge = 0 } = graph.atoms[i];
    if (element === 'H' || element === 'D') {
      if (used[i] > 1) return null;
      continue;
    }
    let target = valenceFor(element, formalCharge);
    if (target === undefined) return null;
    if (element === 'P' && used[i] === 5 || element === 'S' && [4, 6].includes(used[i])) target = used[i];
    if (used[i] > target) return null;
    hydrogens += target - used[i];
  }
  return hydrogens;
}

function hillFormula(counts) {
  const symbols = [...counts.keys()].filter(element => counts.get(element));
  symbols.sort((a, b) => counts.has('C') ?
    (a === 'C' ? -1 : b === 'C' ? 1 : a === 'H' ? -1 : b === 'H' ? 1 : a.localeCompare(b)) :
    a.localeCompare(b));
  return symbols.map(element => `${element[0]}${element.slice(1).toLowerCase()}${counts.get(element) === 1 ? '' : counts.get(element)}`).join('');
}

export function moleculeKey({ atoms, bonds }) {
  const edges = bonds.map(([a, b, order = 1]) =>
    `${Math.min(a, b)}-${Math.max(a, b)}:${order}`).sort();
  return `${atoms.map(atom => `${atom.element}:${atom.formalCharge || 0}`).join(',')}|${edges.join(',')}`;
}

export function localMoleculeInfo({ atoms, bonds }, { inferHydrogens = false } = {}) {
  const counts = new Map();
  let charge = 0;
  for (const atom of atoms) {
    const element = atom.element.toUpperCase();
    counts.set(element, (counts.get(element) || 0) + 1);
    charge += atom.formalCharge || 0;
  }
  const composition = [...counts].sort(([a], [b]) => a.localeCompare(b))
    .map(([element, count]) => `${element}×${count}`).join(' ');
  const heavyAtoms = atoms.length - (counts.get('H') || 0) - (counts.get('D') || 0);
  const heteroAtoms = heavyAtoms - (counts.get('C') || 0);
  const hydrogens = inferHydrogens ? implicitHydrogens({ atoms, bonds }) : null;
  if (hydrogens !== null) counts.set('H', (counts.get('H') || 0) + hydrogens);
  const molecularWeight = hydrogens !== null && [...counts].every(([element]) => mass[element] !== undefined) ?
    [...counts].reduce((sum, [element, count]) => sum + mass[element] * count, 0) : null;
  return { atoms: atoms.length, bonds: bonds.length, heavyAtoms, heteroAtoms, charge, composition,
    formula: hydrogens === null ? null : hillFormula(counts), molecularWeight };
}

async function json(url, options = {}) {
  const response = await fetch(url, { signal: AbortSignal.timeout(12000), ...options });
  if (response.status === 404) return null;
  if (!response.ok) throw new Error(`Lookup unavailable (${response.status})`);
  return response.json();
}

export async function findWikipediaPage(title) {
  if (!title || title.length > 100) return null;
  const params = new URLSearchParams({ action: 'query', titles: title,
    redirects: '1', format: 'json', formatversion: '2', origin: '*' });
  const data = await json(`https://en.wikipedia.org/w/api.php?${params}`);
  const page = data?.query?.pages?.[0];
  return page && page.ns === 0 && !page.missing && !page.invalid ?
    `https://en.wikipedia.org/wiki/${encodeURIComponent(page.title.replaceAll(' ', '_'))}` : null;
}

export async function lookupMolecule(graph, ccdId = null) {
  let cid = null, source = null, ccdName = null;
  if (ccdId && /^[A-Z0-9]{1,3}$/.test(ccdId)) {
    const component = await json(`https://data.rcsb.org/rest/v1/core/chemcomp/${ccdId}`);
    const info = component?.rcsb_chem_comp_info;
    const heavyAtoms = graph.atoms.filter(atom => !['H', 'D'].includes(atom.element)).length;
    const heavyBonds = graph.bonds.filter(([a, b]) =>
      !['H', 'D'].includes(graph.atoms[a]?.element) &&
      !['H', 'D'].includes(graph.atoms[b]?.element)).length;
    const referenceHeavyBonds = info?.bond_count - ((info?.atom_count || info?.atom_count_heavy) - info?.atom_count_heavy);
    if (info?.atom_count_heavy === heavyAtoms && referenceHeavyBonds === heavyBonds) {
      const key = component.rcsb_chem_comp_descriptor?.InChIKey;
      ccdName = component.chem_comp?.name;
      if (key) {
        const records = await json(`${pubchem}inchikey/${encodeURIComponent(key)}/property/${properties}/JSON`);
        const property = records?.PropertyTable?.Properties?.[0];
        if (property) return { ...property, source: 'PDB chemical component', ccdId,
          ccdName, wikipedia: await findWikipediaPage(property.Title).catch(() => null) };
      }
    }
  }
  const sdf = ligandSdf(graph.atoms, graph.bonds, 'Molecule');
  const body = new URLSearchParams({ sdf });
  for (const [identity, label] of [['same_stereo_isotope', 'Structure match'],
    ['same_connectivity', 'Connectivity match']]) {
    const matches = await json(`${pubchem}fastidentity/sdf/cids/JSON?identity_type=${identity}`, {
      method: 'POST', body
    });
    cid = matches?.IdentifierList?.CID?.[0];
    if (cid) { source = label; break; }
  }
  if (!cid) return { source: 'No PubChem match', ccdId, ccdName };
  const records = await json(`${pubchem}cid/${cid}/property/${properties}/JSON`);
  const property = records?.PropertyTable?.Properties?.[0];
  if (!property) throw new Error('PubChem properties unavailable');
  return { ...property, source, ccdId, ccdName,
    wikipedia: await findWikipediaPage(property.Title).catch(() => null) };
}

// True for a title worth using as a molecule's name; database and vendor codes (CHEMBL123, SCHEMBL4567, BDBM5001...) are not.
export function isReadableName(title) {
  if (!title || title.length > 40) return false;
  if (/^(CHEMBL|SCHEMBL|BDBM|AKOS|MFCD|ZINC|NSC|DTXSID|DTXCID|CID|UNII|BRN|EINECS|CAS|SB|CS-|HY-|STK|BAS|MLS|SR-|CCG|NCGC|SMR|Oprea|AC1|DB)[-_ ]?\d/i.test(title)) return false;
  if (/\d{5,}/.test(title)) return false;
  return /[a-z]{3}/i.test(title);
}
