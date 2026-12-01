import { Quaternion, Vector3 } from 'three';

export function restoreLigandPose(reference, current, indices) {
  if (reference.length !== current.length || !reference.length) return null;
  const chosen = indices?.length ? indices : reference.map((_, i) => i);
  const center = points => {
    const sum = [0, 0, 0];
    for (const i of chosen) for (let axis = 0; axis < 3; axis++) sum[axis] += points[i][axis];
    return sum.map(value => value / chosen.length);
  };
  const from = center(reference), to = center(current);
  const s = Array.from({ length: 3 }, () => [0, 0, 0]);
  for (const i of chosen) for (let a = 0; a < 3; a++) for (let b = 0; b < 3; b++)
    s[a][b] += (reference[i][a] - from[a]) * (current[i][b] - to[b]);
  const [[xx, xy, xz], [yx, yy, yz], [zx, zy, zz]] = s;
  const matrix = [
    [xx + yy + zz, yz - zy, zx - xz, xy - yx],
    [yz - zy, xx - yy - zz, xy + yx, zx + xz],
    [zx - xz, xy + yx, -xx + yy - zz, yz + zy],
    [xy - yx, zx + xz, yz + zy, -xx - yy + zz]
  ];
  const vectors = Array.from({ length: 4 }, (_, i) => Array.from({ length: 4 }, (_, j) => Number(i === j)));
  for (let iteration = 0; iteration < 24; iteration++) {
    let p = 0, q = 1, largest = 0;
    for (let i = 0; i < 4; i++) for (let j = i + 1; j < 4; j++)
      if (Math.abs(matrix[i][j]) > largest) { largest = Math.abs(matrix[i][j]); p = i; q = j; }
    if (largest < 1e-10) break;
    const ratio = (matrix[q][q] - matrix[p][p]) / (2 * matrix[p][q]);
    const tangent = (ratio < 0 ? -1 : 1) / (Math.abs(ratio) + Math.sqrt(1 + ratio * ratio));
    const cosine = 1 / Math.sqrt(1 + tangent * tangent), sine = tangent * cosine;
    matrix[p][p] -= tangent * matrix[p][q];
    matrix[q][q] += tangent * matrix[p][q];
    matrix[p][q] = matrix[q][p] = 0;
    for (let i = 0; i < 4; i++) {
      if (i !== p && i !== q) {
        const a = matrix[i][p], b = matrix[i][q];
        matrix[i][p] = matrix[p][i] = cosine * a - sine * b;
        matrix[i][q] = matrix[q][i] = sine * a + cosine * b;
      }
      const a = vectors[i][p], b = vectors[i][q];
      vectors[i][p] = cosine * a - sine * b;
      vectors[i][q] = sine * a + cosine * b;
    }
  }
  const best = [1, 2, 3].reduce((winner, i) => matrix[i][i] > matrix[winner][winner] ? i : winner, 0);
  const rotation = new Quaternion(vectors[1][best], vectors[2][best], vectors[3][best], vectors[0][best]).normalize();
  return reference.map(point => new Vector3(point[0] - from[0], point[1] - from[1], point[2] - from[2])
    .applyQuaternion(rotation).add(new Vector3(...to)).toArray());
}
