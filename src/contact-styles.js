// Each type repeats one mark: a dot, a short dash or a long dash. Sizes are screen pixels (CSS), shared by the
// 3D lines and the legend, so both look the same at any zoom. `on` excludes the round caps.
const dot = { on: 0, period: 6, width: 3.2 };
const shortDash = { on: 3, period: 8, width: 2 };
const longDash = { on: 10, period: 15, width: 2 };
export const contactStyles = {
  hydrophobic: { label: 'Hydrophobic', color: '#68717b', mark: dot },
  hbond: { label: 'H-bond', color: '#cf3b3b', mark: shortDash },
  salt: { label: 'Salt bridge', color: '#8141b1', mark: longDash },
  piStack: { label: 'π stack', color: '#4e55b5', mark: shortDash },
  cationPi: { label: 'Cation–π', color: '#b43d95', mark: dot },
  polar: { label: 'Polar', color: '#087f83', mark: shortDash },
  metal: { label: 'Metal', color: '#8c6618', mark: longDash }
};

export const contactColors = Object.fromEntries(
  Object.entries(contactStyles).map(([kind, style]) => [kind, style.color]));
