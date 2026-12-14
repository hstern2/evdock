const polymerHetero = new Set(['MSE', 'SEC', 'SEP', 'TPO', 'PTR', 'HYP', 'CSO', 'CME']);

const twoLetterElements = new Set(['CL', 'BR', 'ZN', 'FE', 'MG', 'MN', 'CU', 'CO', 'NI', 'CA', 'SE']);

// Columns 77-78 give the element; without them, a name starting in column 13 may be a two-letter element.
function element(line) {
  const given = line.slice(76, 78).trim();
  if (given) return given.toUpperCase();
  const name = line.slice(12, 16);
  const pair = name.slice(0, 2).toUpperCase();
  return name[0] !== ' ' && twoLetterElements.has(pair) ? pair : name.replace(/[^A-Za-z]/g, '').slice(0, 1).toUpperCase();
}

const coordinate = (line, start) => {
  const field = line.slice(start, start + 8).trim();
  return field ? Number(field) : NaN;
};

export function parsePdb(text, sourceName) {
  const buckets = new Map(), altChoice = new Map();
  let model = 0;
  for (const line of text.split(/\r?\n/)) {
    if (line.startsWith('MODEL ')) { if (++model > 1) break; }
    if (!line.startsWith('ATOM  ') && !line.startsWith('HETATM')) continue;
    if (line.length < 54) continue;
    const x = coordinate(line, 30), y = coordinate(line, 38), z = coordinate(line, 46);
    if (![x, y, z].every(Number.isFinite)) continue;
    const chain = line[21].trim() || '_';
    const residue = line.slice(17, 20).trim();
    // Keep one alternate location per residue: the first one that appears.
    const altloc = line[16], altKey = line.slice(17, 27);
    if (altloc !== ' ') {
      if (!altChoice.has(altKey)) altChoice.set(altKey, altloc);
      if (altChoice.get(altKey) !== altloc) continue;
    }
    if (residue === 'HOH' || residue === 'WAT' || residue === 'DOD') continue;
    const ligand = line.startsWith('HETATM') && !polymerHetero.has(residue);
    const site = line.slice(22, 27).trim();
    const key = ligand ? `L:${chain}:${site}:${residue}` : `P:${chain}`;
    if (!buckets.has(key)) buckets.set(key, {
      type: ligand ? 'ligand' : 'protein',
      name: ligand ? `${residue} ${chain}${site}` : `Chain ${chain}`,
      sourceName, atoms: []
    });
    buckets.get(key).atoms.push({ line, x, y, z, element: element(line), atomName: line.slice(12, 16).trim(),
      residue: `${residue} ${chain}${site}` });
  }
  return [...buckets.values()].filter(group => group.atoms.length);
}
