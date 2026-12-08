const polymerHetero = new Set(['MSE', 'SEC', 'SEP', 'TPO', 'PTR', 'HYP', 'CSO', 'CME']);

function element(line) {
  return (line.slice(76, 78).trim() || line.slice(12, 16).trim().replace(/[0-9]/g, '').slice(0, 1)).toUpperCase();
}

export function parsePdb(text, sourceName) {
  const buckets = new Map();
  let model = 0;
  for (const line of text.split(/\r?\n/)) {
    if (line.startsWith('MODEL ')) { if (++model > 1) break; }
    if (!line.startsWith('ATOM  ') && !line.startsWith('HETATM')) continue;
    if (line[16] !== ' ' && line[16] !== 'A') continue;
    const x = Number(line.slice(30, 38)), y = Number(line.slice(38, 46)), z = Number(line.slice(46, 54));
    if (![x, y, z].every(Number.isFinite)) continue;
    const chain = line[21].trim() || '_';
    const residue = line.slice(17, 20).trim();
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
