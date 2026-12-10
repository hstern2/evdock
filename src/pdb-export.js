const chainIds = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789';
const serialField = serial => String(serial).padStart(5);

function coordinate(value) {
  if (!Number.isFinite(value)) throw new Error('PDB export found an invalid coordinate.');
  const field = value.toFixed(3);
  if (field.length > 8) throw new Error('A coordinate exceeds the PDB field width.');
  return field.padStart(8);
}

export function scenePdb(groups) {
  if (!groups.length) throw new Error('No visible objects to export.');
  const lines = [], connections = [], usedChains = new Set();
  let serial = 0;
  for (const group of groups) {
    if (!group.atoms.length) continue;
    const preferred = group.atoms[0].line?.[21];
    const chain = chainIds.includes(preferred) && !usedChains.has(preferred) ? preferred :
      [...chainIds].find(id => !usedChains.has(id));
    if (!chain) throw new Error('PDB export supports at most 62 objects.');
    usedChains.add(chain);
    const atomSerials = [];
    for (const atom of group.atoms) {
      if (++serial > 99999) throw new Error('PDB export supports at most 99,999 atoms.');
      atomSerials.push(serial);
      const source = (atom.line || '').padEnd(80);
      const record = source.startsWith('ATOM  ') || source.startsWith('HETATM') ?
        source.slice(0, 6) : group.type === 'protein' ? 'ATOM  ' : 'HETATM';
      const element = source.slice(76, 78).trim() || atom.element || '';
      const charge = Number(atom.formalCharge) || 0;
      const chargeField = charge && Math.abs(charge) <= 9 ?
        `${Math.abs(charge)}${charge > 0 ? '+' : '-'}` : source.slice(78, 80);
      lines.push(record + serialField(serial) + source.slice(11, 21) + chain + source.slice(22, 30) +
        coordinate(atom.x) + coordinate(atom.y) + coordinate(atom.z) +
        source.slice(54, 76) + element.toUpperCase().padStart(2).slice(-2) + chargeField);
    }
    if (group.type === 'protein') lines.push('TER');
    if (group.type === 'ligand') {
      const seen = new Set();
      for (const [a, b, order = 1] of group.bonds || []) {
        if (!atomSerials[a] || !atomSerials[b] || a === b) continue;
        const key = Math.min(a, b) + ':' + Math.max(a, b);
        if (seen.has(key)) continue;
        seen.add(key);
        const multiplicity = order >= 1 && order <= 3 ? order : 1;
        connections.push('CONECT' + serialField(atomSerials[a]) +
          serialField(atomSerials[b]).repeat(multiplicity));
      }
    }
  }
  if (!serial) throw new Error('No atoms to export.');
  return [...lines, ...connections, 'END', ''].join('\n');
}
