// Local, deterministic worker benchmark. Run: node benchmarks/contact-analysis.mjs
import { readFileSync } from 'node:fs';
import { performance } from 'node:perf_hooks';
import { Matrix4 } from 'three';

let result;
globalThis.self = { postMessage: message => { result = message; } };
await import('../src/analysis.worker.js');
const send = data => self.onmessage({ data });
const matrix = (x = 0, y = 0, z = 0) => new Matrix4().makeTranslation(x, y, z).toArray();

// Synthetic opposing protein surfaces with repeated residue chemistry and
// explicit H on a subset. The regular interface deliberately has many contacts.
function protein(id, z, sign) {
  const atoms = [];
  for (let i = 0; i < 400; i++) {
    const x = (i % 20) * 4.5, y = Math.floor(i / 20) * 4.5;
    const resName = i % 2 ? 'SER' : 'ASN', residue = `${id}:${i}`;
    for (const [dx, dy, dz, element, atomName] of [
      [0, 0, 0, 'N', 'N'], [-1.2, 0, 0, 'C', 'CA'], [-1.5, 1.3, 0, 'C', 'C'],
      [-1.5, 2.5, 0, 'O', 'O'], [-2, -1, 0, 'C', 'CB'],
      [-2, -1, 1.4, resName === 'SER' ? 'O' : 'C', resName === 'SER' ? 'OG' : 'CG'],
      ...(resName === 'ASN' ? [[-2, -1, 2.7, 'O', 'OD1'], [-3.2, -1, 1.8, 'N', 'ND2']] : []),
      ...(i % 4 === 0 ? [[0, 0, 1, 'H', 'H']] : [])
    ]) atoms.push({ x: x + dx, y: y + dy, z: z + sign * dz, element, atomName, resName, residue });
  }
  return { id, type: 'protein', chemistryAtoms: atoms, atoms: atoms.filter(a => a.element !== 'H') };
}
const sdf = readFileSync(new URL('../tests/fixtures/noisy-tadalafil.sdf', import.meta.url), 'utf8').split('\n');
const count = +sdf[3].slice(0, 3), bondCount = +sdf[3].slice(3, 6);
const chemistryAtoms = Array.from({ length: count }, (_, i) => {
  const line = sdf[4 + i];
  return { x: +line.slice(0, 10), y: +line.slice(10, 20), z: +line.slice(20, 30),
    element: line.slice(31, 34).trim().toUpperCase(), formalCharge: 0, residue: 'TAD' };
});
const chemistryBonds = Array.from({ length: bondCount }, (_, i) => {
  const line = sdf[4 + count + i];
  return [+line.slice(0, 3) - 1, +line.slice(3, 6) - 1, +line.slice(6, 9)];
});
const ligand = { id: 3, type: 'ligand', chemistryAtoms, chemistryBonds,
  atoms: chemistryAtoms.filter(a => a.element !== 'H' && a.element !== 'D') };
function run(label, groups, transformsFor) {
  const start = performance.now();
  for (const group of groups) send({ type: 'add', fastOnly: true, group });
  const setup = performance.now() - start;
  const times = [];
  let contacts = 0, candidates = 0, first;
  for (let i = 0; i < 35; i++) {
    const transforms = transformsFor(i);
    const start = performance.now();
    send({ type: 'score', fast: true, revision: i, transforms });
    const elapsed = performance.now() - start;
    if (i === 0) first = elapsed;
    if (i >= 5) times.push(elapsed);
    contacts = result.pairs.reduce((sum, pair) => sum + pair.contacts, 0);
    candidates = result.pairs.reduce((sum, pair) => sum + pair.lines.filter(line => line.kind === 'hbond').length, 0);
  }
  times.sort((a, b) => a - b);
  const ms = value => value.toFixed(2);
  console.log(`${label}: ${groups.map(g => g.atoms.length).join(' + ')} heavy atoms, setup ${ms(setup)} ms, first score ${ms(first)} ms, median ${ms(times[15])} ms, p95 ${ms(times[28])} ms, max ${ms(times.at(-1))} ms, ${contacts} contacts, ${candidates} H-bond candidates`);
}
const a = protein(1, 0, 1), b = protein(2, 4.8, -1);
console.log(`Node ${process.version} / ${process.platform} ${process.arch}; 5 warmups, 30 changed transforms, synchronous worker handler only`);
run('Protein/protein', [a, b], i => [{ id: 1, matrix: matrix() }, { id: 2, matrix: matrix(i * 0.025, 0, 0) }]);
run('Protein/ligand', [a, ligand], i => [{ id: 1, matrix: matrix() }, { id: 3, matrix: matrix(35 + i * 0.025, 31, 5) }]);
