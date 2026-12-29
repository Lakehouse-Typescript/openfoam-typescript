import type { Mesh } from './mesh.js'
import { check, count, finite, positive } from './math.js'

export interface LinearOptions {
  method?: 'pcg' | 'bicgstab'
  preconditioner?: 'jacobi' | 'dic'
  tolerance?: number
  absoluteTolerance?: number
  maxIterations?: number
}
export interface LinearReport {
  iterations: number
  initialResidual: number
  residual: number
  converged: boolean
}
function inner(x: Float64Array, y: Float64Array) {
  let sum = 0
  for (let i = 0; i < x.length; i++) sum += x[i] * y[i]
  return sum
}

// Visit each coupled cell pair from its smaller label to its larger label.
// Reversing this order gives the transpose triangular solve, including cyclic pairs.
interface Edges {
  low: Int32Array
  high: Int32Array
  face: Int32Array
}
const edgeOrder = new WeakMap<Mesh, Edges>()
function triangularEdges(mesh: Mesh) {
  const cached = edgeOrder.get(mesh)
  if (cached) return cached
  const low = new Int32Array(mesh.nFaces),
    high = new Int32Array(mesh.nFaces),
    face = new Int32Array(mesh.nFaces)
  let n = 0
  for (let i = 0; i < mesh.nCells; i++) {
    for (let f of mesh.cellFaces[i]) {
      if (mesh.other[f] === -2) f = mesh.pair[f]
      const a = mesh.owner[f],
        b = mesh.other[f]
      if (b < 0 || i !== Math.min(a, b) || a === b) continue
      low[n] = i
      high[n] = Math.max(a, b)
      face[n++] = f
    }
  }
  const edges = { low: low.subarray(0, n), high: high.subarray(0, n), face: face.subarray(0, n) }
  edgeOrder.set(mesh, edges)
  return edges
}
function incompleteCholesky(A: FvMatrix) {
  const { low, high, face } = triangularEdges(A.mesh)
  const d = A.diag.slice(),
    factor = new Float64Array(face.length)
  for (let j = 0; j < face.length; j++) {
    const a = low[j],
      b = high[j],
      f = face[j]
    check(A.upper[f] === A.lower[f], 'DIC requires a symmetric matrix')
    factor[j] = A.upper[f] / d[a]
    d[b] -= factor[j] * A.upper[f]
  }
  for (let i = 0; i < d.length; i++) d[i] = 1 / positive(d[i], 'DIC pivot')
  return (r: Float64Array, z: Float64Array) => {
    z.set(r)
    for (let j = 0; j < face.length; j++) z[high[j]] -= factor[j] * z[low[j]]
    for (let i = 0; i < z.length; i++) z[i] *= d[i]
    for (let j = face.length - 1; j >= 0; j--) z[low[j]] -= factor[j] * z[high[j]]
  }
}

/** Face-addressed sparse matrix. Each active face stores A[owner,other] and its transpose entry. */
export class FvMatrix {
  readonly diag: Float64Array
  readonly upper: Float64Array
  readonly lower: Float64Array
  readonly rhs: Float64Array
  readonly mesh: Mesh
  constructor(mesh: Mesh) {
    this.mesh = mesh
    this.diag = new Float64Array(mesh.nCells)
    this.rhs = new Float64Array(mesh.nCells)
    this.lower = new Float64Array(mesh.nFaces)
    this.upper = new Float64Array(mesh.nFaces)
  }
  /** Apply a Dirichlet constraint while preserving symmetry. */
  constrain(i: number, value: number) {
    const { mesh, upper, lower, rhs, diag } = this
    check(Number.isInteger(i) && i >= 0 && i < mesh.nCells, 'invalid reference cell')
    finite(value, 'reference value')
    for (let f of mesh.cellFaces[i]) {
      if (mesh.other[f] === -2) f = mesh.pair[f]
      const a = mesh.owner[f],
        b = mesh.other[f]
      if (b < 0) continue
      if (i === a) rhs[b] -= lower[f] * value
      else rhs[a] -= upper[f] * value
      lower[f] = upper[f] = 0
    }
    rhs[i] = value
    diag[i] = 1
    return this
  }
  multiply(x: Float64Array, out: Float64Array = new Float64Array(this.mesh.nCells), offDiagonalOnly = false) {
    const { diag, upper, lower, mesh } = this
    check(x.length === diag.length && out.length === diag.length && x !== out, 'invalid matrix buffers')
    if (offDiagonalOnly) out.fill(0)
    else for (let i = 0; i < diag.length; i++) out[i] = diag[i] * x[i]
    for (let f = 0; f < mesh.nFaces; f++) {
      const a = mesh.owner[f],
        b = mesh.other[f]
      if (b < 0) continue
      out[a] += upper[f] * x[b]
      out[b] += lower[f] * x[a]
    }
    return out
  }
  /** Update x in place. Residuals are absolute Euclidean norms of b - Ax. */
  solve(x: Float64Array, options: LinearOptions = {}): LinearReport {
    const {
      method = 'bicgstab',
      preconditioner = method === 'pcg' ? 'dic' : 'jacobi',
      tolerance = 1e-10,
      absoluteTolerance = 1e-13,
      maxIterations = Math.max(100, this.mesh.nCells),
    } = options
    check(method === 'pcg' || method === 'bicgstab', 'unknown linear solver')
    check(preconditioner === 'jacobi' || (preconditioner === 'dic' && method === 'pcg'), 'DIC requires PCG')
    count(maxIterations, 'maxIterations')
    check(
      finite(tolerance, 'tolerance') >= 0 &&
        tolerance < 1 &&
        finite(absoluteTolerance, 'absoluteTolerance') >= 0,
      'invalid linear tolerance',
    )
    const { diag, rhs } = this,
      n = diag.length
    const r = this.multiply(x),
      inv = new Float64Array(n)
    for (let i = 0; i < n; i++) {
      inv[i] = 1 / positive(diag[i], 'diagonal at cell ' + i)
      r[i] = rhs[i] - r[i]
    }
    const initialResidual = finite(Math.sqrt(inner(r, r)), 'initial residual')
    const target = Math.max(absoluteTolerance, initialResidual * tolerance)
    const finish = (iterations: number): LinearReport => {
      const actual = this.multiply(x)
      for (let i = 0; i < n; i++) actual[i] -= rhs[i]
      const residual = finite(Math.sqrt(inner(actual, actual)), 'linear residual')
      const roundoff = 32 * Number.EPSILON * Math.sqrt(inner(rhs, rhs))
      return { iterations, initialResidual, residual, converged: residual <= target + roundoff }
    }
    if (initialResidual <= target) return finish(0)
    const p = new Float64Array(n),
      v = new Float64Array(n),
      z = new Float64Array(n)
    if (method === 'pcg') {
      const apply = preconditioner === 'dic' ? incompleteCholesky(this) : undefined
      let previous = 1
      for (let it = 1; it <= maxIterations; it++) {
        if (apply) apply(r, z)
        else for (let i = 0; i < n; i++) z[i] = r[i] * inv[i]
        const rho = inner(r, z)
        for (let i = 0; i < n; i++) p[i] = z[i] + (rho / previous) * p[i]
        this.multiply(p, v)
        const alpha = rho / positive(inner(p, v), 'PCG curvature')
        for (let i = 0; i < n; i++) {
          x[i] += alpha * p[i]
          r[i] -= alpha * v[i]
        }
        if (inner(r, r) <= target * target) return finish(it)
        previous = rho
      }
    } else {
      const shadow = r.slice(),
        t = new Float64Array(n),
        s = new Float64Array(n)
      let previous = 1,
        alpha = 1,
        omega = 1
      for (let it = 1; it <= maxIterations; it++) {
        let rho = inner(shadow, r)
        // In one-way flow the residual can move beyond the shadow's support.
        if (!omega || Math.abs(rho) <= 1e-12 * Math.sqrt(inner(shadow, shadow) * inner(r, r))) {
          this.multiply(x, r)
          for (let i = 0; i < n; i++) r[i] = rhs[i] - r[i]
          rho = inner(r, r)
          if (rho <= target * target) return finish(it - 1)
          shadow.set(r)
          p.fill(0)
          v.fill(0)
          previous = alpha = omega = 1
        }
        const beta = (rho / previous) * (alpha / omega)
        for (let i = 0; i < n; i++) {
          p[i] = r[i] + beta * (p[i] - omega * v[i])
          z[i] = p[i] * inv[i]
        }
        this.multiply(z, v)
        const denom = inner(shadow, v)
        if (!denom) {
          omega = 0
          continue
        }
        alpha = rho / denom
        for (let i = 0; i < n; i++) {
          x[i] += alpha * z[i]
          r[i] -= alpha * v[i]
          s[i] = r[i] * inv[i]
        }
        if (inner(r, r) <= target * target) return finish(it)
        this.multiply(s, t)
        const tt = inner(t, t)
        if (!tt) return finish(it)
        omega = inner(t, r) / tt
        for (let i = 0; i < n; i++) {
          x[i] += omega * s[i]
          r[i] -= omega * t[i]
        }
        if (inner(r, r) <= target * target) return finish(it)
        previous = rho
      }
    }
    return finish(maxIterations)
  }
}
