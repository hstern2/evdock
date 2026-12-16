// Small L-BFGS minimizer with backtracking line search, shared by the ligand geometry code.
// `evaluate(x, gradient)` returns the energy and fills `gradient` when one is given. Variables with a zero
// gradient never move, so callers keep atoms fixed by leaving their gradient at zero.
export function minimizeLbfgs(x, evaluate, { iterations = 100, maxStep = 0.3, tolerance = 1e-3, memory = 6 } = {}) {
  const n = x.length;
  let gradient = new Float64Array(n), energy = evaluate(x, gradient);
  const history = [];
  const dot = (a, b) => { let sum = 0; for (let i = 0; i < n; i++) sum += a[i] * b[i]; return sum; };
  const largest = a => { let m = 0; for (let i = 0; i < n; i++) { const v = Math.abs(a[i]); if (v > m) m = v; } return m; };
  for (let iteration = 0; iteration < iterations; iteration++) {
    if (largest(gradient) < tolerance) break;
    const direction = Float64Array.from(gradient), coefficients = [];
    for (let i = history.length - 1; i >= 0; i--) {
      coefficients[i] = history[i].inverse * dot(history[i].s, direction);
      for (let k = 0; k < n; k++) direction[k] -= coefficients[i] * history[i].y[k];
    }
    if (history.length) {
      const { s, y } = history.at(-1), scale = dot(s, y) / dot(y, y);
      for (let k = 0; k < n; k++) direction[k] *= scale;
    }
    for (let i = 0; i < history.length; i++) {
      const coefficient = history[i].inverse * dot(history[i].y, direction);
      for (let k = 0; k < n; k++) direction[k] += history[i].s[k] * (coefficients[i] - coefficient);
    }
    for (let k = 0; k < n; k++) direction[k] = -direction[k];
    let slope = dot(direction, gradient);
    if (slope >= 0) {
      history.length = 0;
      for (let k = 0; k < n; k++) direction[k] = -gradient[k];
      slope = -dot(gradient, gradient);
    }
    let step = Math.min(1, maxStep / (largest(direction) || 1)), next = null, candidate = null;
    for (let attempt = 0; attempt < 14; attempt++, step *= 0.5) {
      candidate = Float64Array.from(x, (value, k) => value + step * direction[k]);
      const trialGradient = new Float64Array(n), trialEnergy = evaluate(candidate, trialGradient);
      if (trialEnergy <= energy + 1e-4 * step * slope) { next = { energy: trialEnergy, gradient: trialGradient }; break; }
    }
    if (!next) break;
    const s = Float64Array.from(candidate, (value, k) => value - x[k]);
    const y = Float64Array.from(next.gradient, (value, k) => value - gradient[k]);
    const sy = dot(s, y);
    if (sy > 1e-12) { history.push({ s, y, inverse: 1 / sy }); if (history.length > memory) history.shift(); }
    const gain = energy - next.energy;
    x.set(candidate);
    energy = next.energy; gradient = next.gradient;
    if (gain < 1e-9) break;
  }
  return energy;
}
