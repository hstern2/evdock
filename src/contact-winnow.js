// Chooses which contact lines to draw. Every contact still counts, and the PRODIGY estimate still uses all of them;
// only the drawing is thinned:
//  1. a line stays only if it is the strongest contact of at least one of its two endpoints (a residue, or a ligand atom);
//  2. a hydrophobic line is dropped when either endpoint already has a more specific interaction.
// Strength is the interaction type, then the shorter distance. Sets `line.shown` on each line.
const priority = { metal: 90, salt: 80, piStack: 70, cationPi: 65, hbond: 60, polar: 50, hydrophobic: 40 };
const stronger = (line, other) => !other || priority[line.kind] > priority[other.kind] ||
  priority[line.kind] === priority[other.kind] && line.d2 < other.d2;

export function winnowLines(lines) {
  const endpointsOf = line => [`a:${line.aKey ?? line.aResidue}`, `b:${line.bKey ?? line.bResidue}`];
  const best = new Map(), specific = new Set();
  for (const line of lines) for (const endpoint of endpointsOf(line)) {
    if (stronger(line, best.get(endpoint))) best.set(endpoint, line);
    if (line.kind !== 'hydrophobic') specific.add(endpoint);
  }
  for (const line of lines) {
    const endpoints = endpointsOf(line);
    line.shown = endpoints.some(endpoint => best.get(endpoint) === line) &&
      (line.kind !== 'hydrophobic' || !endpoints.some(endpoint => specific.has(endpoint)));
  }
  return lines;
}
