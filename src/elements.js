// Shared element data. Keys are upper-case element symbols; D is deuterium.
export const vdwRadii = { H: 1.2, D: 1.2, C: 1.7, N: 1.55, O: 1.52, S: 1.8, P: 1.8, F: 1.47, CL: 1.75, BR: 1.85, I: 1.98 };
export const covalentRadii = { H: 0.31, D: 0.31, C: 0.77, N: 0.71, O: 0.66, S: 1.04, P: 1.07, F: 0.57, CL: 1.02, BR: 1.20, I: 1.39 };
// Neutral valence of the elements a ligand can be built from.
export const valence = { C: 4, N: 3, O: 2, S: 2, P: 3, F: 1, CL: 1, BR: 1, I: 1 };
// Valence for an atom with formal charge, or undefined when the element or charge is unsupported.
export function valenceFor(element, charge = 0) {
  const neutral = valence[element];
  if (neutral === undefined || !charge) return neutral;
  if (charge === 1) return { N: 4, O: 3 }[element];
  if (charge === -1) return { N: 2, O: 1, F: 0, CL: 0, BR: 0, I: 0 }[element];
  return undefined;
}
// Most bond-order sum an atom can carry; sulfur and phosphorus are hypervalent (sulfone, phosphate).
export function maxBonds(element, charge = 0) {
  return !charge && (element === 'S' || element === 'P') ? { S: 6, P: 5 }[element] : valenceFor(element, charge);
}
const metals = new Set(['ZN', 'MG', 'CA', 'FE', 'MN', 'CU', 'CO', 'NI']);
const donors = new Set(['N', 'O', 'S']);

export const vdwRadius = element => vdwRadii[element] || 1.7;
export const covalentRadius = element => covalentRadii[element] || 0.77;
export const isMetal = element => metals.has(element);
// True when `metal` is a metal ion and `donor` is an N, O, or S that can coordinate it.
export const coordinatesMetal = (metal, donor) => metals.has(metal) && donors.has(donor);

// Ideal bond length in Å. Aromatic C-C is 1.4; aromatic bonds to N, O, or S are about 0.1 shorter than single.
export function idealBondLength(a, b, order = 1, aromatic = false) {
  const single = covalentRadius(a) + covalentRadius(b);
  if (aromatic) return a === 'C' && b === 'C' ? 1.4 : single - 0.1;
  return single - (order === 3 ? 0.32 : order === 2 ? 0.18 : 0);
}
