// Normalized mark positions are shared by the 3D marks and the legend.
export const contactStyles = {
  hydrophobic: { label: 'Hydrophobic', color: '#68717b', parts: [[0, 0.21], [0.27, 0.48], [0.54, 0.75], [0.81, 1]] },
  hbond: { label: 'H-bond candidate', color: '#cf3b3b', parts: [[0, 0.28], [0.36, 0.64], [0.72, 1]] },
  salt: { label: 'Salt bridge', color: '#8141b1', parts: [[0, 0.25], [0.32, 0.39], [0.46, 0.71], [0.78, 0.85], [0.92, 1]] },
  piStack: { label: 'π stack', color: '#4e55b5', parts: [[0.03, 0.11], [0.18, 0.26], [0.33, 0.41], [0.48, 0.56], [0.63, 0.71], [0.78, 0.86], [0.93, 1]] },
  cationPi: { label: 'Cation–π', color: '#b43d95', parts: [[0, 0.08], [0.14, 0.38], [0.44, 0.52], [0.58, 0.82], [0.88, 0.96]] },
  polar: { label: 'Polar', color: '#087f83', parts: [[0.03, 0.12], [0.19, 0.28], [0.35, 0.44], [0.51, 0.60], [0.67, 0.76], [0.83, 0.92]] },
  metal: { label: 'Metal', color: '#8c6618', parts: [[0, 0.34], [0.41, 0.49], [0.56, 1]] }
};

export const contactColors = Object.fromEntries(
  Object.entries(contactStyles).map(([kind, style]) => [kind, style.color]));
