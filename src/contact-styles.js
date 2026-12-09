// Normalized dash positions are shared by the 3D marks and the legend.
export const contactStyles = {
  hydrophobic: { label: 'Hydrophobic', color: '#c97916', parts: [[0, 0.16], [0.28, 0.44], [0.56, 0.72], [0.84, 1]] },
  hbond: { label: 'H-bond', color: '#087fb9', parts: [[0, 0.24], [0.38, 0.62], [0.76, 1]] },
  salt: { label: 'Salt bridge', color: '#ad3c91', parts: [[0, 0.30], [0.43, 0.57], [0.70, 1]] },
  piStack: { label: 'π stack', color: '#6850ba', parts: [[0.06, 0.12], [0.26, 0.32], [0.46, 0.52], [0.66, 0.72], [0.86, 0.92]] },
  cationPi: { label: 'Cation–π', color: '#bf4e63', parts: [[0.05, 0.11], [0.23, 0.29], [0.41, 0.59], [0.71, 0.77], [0.89, 0.95]] },
  polar: { label: 'Polar', color: '#138875', parts: [[0.07, 0.13], [0.25, 0.31], [0.43, 0.49], [0.61, 0.67], [0.79, 0.85]] },
  metal: { label: 'Metal', color: '#465b74', parts: [[0, 0.36], [0.48, 0.54], [0.66, 1]] }
};

export const contactColors = Object.fromEntries(
  Object.entries(contactStyles).map(([kind, style]) => [kind, style.color]));
