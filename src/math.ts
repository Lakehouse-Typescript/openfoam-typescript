export type Vec3 = readonly [number, number, number]
export type VectorField = [Float64Array, Float64Array, Float64Array]
export type ScalarInput = number | ArrayLike<number> | ((center: Vec3, cell: number) => number)
export type VectorInput = Vec3 | VectorField | ((center: Vec3, cell: number) => Vec3)
export const axes = [0, 1, 2] as const
export const zero: Vec3 = [0, 0, 0]
export const add = (a: Vec3, b: Vec3): Vec3 => [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
export const sub = (a: Vec3, b: Vec3): Vec3 => [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
export const mul = (a: Vec3, k: number): Vec3 => [a[0] * k, a[1] * k, a[2] * k]
export const dot = (a: Vec3, b: Vec3) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
export const norm = (a: Vec3) => Math.hypot(...a)
export const cross = (a: Vec3, b: Vec3): Vec3 => [
  a[1] * b[2] - a[2] * b[1],
  a[2] * b[0] - a[0] * b[2],
  a[0] * b[1] - a[1] * b[0],
]
export const vectorField = (n: number): VectorField => [
  new Float64Array(n),
  new Float64Array(n),
  new Float64Array(n),
]
export const vectorAt = (v: VectorField, i: number): Vec3 => [v[0][i], v[1][i], v[2][i]]
export const dotAt = (v: VectorField, i: number, a: Vec3) => v[0][i] * a[0] + v[1][i] * a[1] + v[2][i] * a[2]
export function check(ok: unknown, message: string): asserts ok {
  if (!ok) throw new RangeError(message)
}
export function finite(x: number, name: string) {
  check(Number.isFinite(x), name + ' must be finite')
  return x
}
export function positive(x: number, name: string) {
  check(finite(x, name) > 0, name + ' must be positive')
  return x
}
export function count(x: number, name: string, min = 1) {
  check(Number.isSafeInteger(x) && x >= min, name + ' must be an integer >= ' + min)
  return x
}
export function vec(v: Vec3, name: string) {
  check(v?.length === 3 && axes.every((d) => Number.isFinite(v[d])), name + ' must be a finite 3-vector')
  return v
}
export function scalar(input: ScalarInput, centers: readonly Vec3[], name = 'field') {
  const a = new Float64Array(centers.length)
  if (typeof input === 'number') return a.fill(finite(input, name))
  if (typeof input !== 'function') check(input?.length === a.length, name + ' length must equal cell count')
  for (let i = 0; i < a.length; i++)
    a[i] = finite(typeof input === 'function' ? input(centers[i], i) : input[i], name)
  return a
}
export function vector(input: VectorInput, centers: readonly Vec3[], name = 'velocity'): VectorField {
  if (typeof input !== 'function') {
    check(input?.length === 3, name + ' needs three components')
    return axes.map((d) => scalar(input[d], centers, name)) as VectorField
  }
  const out = vectorField(centers.length)
  for (let i = 0; i < centers.length; i++) {
    const v = vec(input(centers[i], i), name)
    for (const d of axes) out[d][i] = v[d]
  }
  return out
}
export function maxAbs(a: ArrayLike<number>) {
  let m = 0
  for (let i = 0; i < a.length; i++) m = Math.max(m, Math.abs(a[i]))
  return m
}
