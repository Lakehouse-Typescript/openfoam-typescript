import { axes, check, dotAt, finite, positive, vectorField, type VectorField } from './math.js'
import { emptyBoundary, type FlowBoundary, type ScalarBoundary } from './boundary.js'
import { FvMatrix } from './matrix.js'
import type { Mesh } from './mesh.js'

export type Coefficient = number | Float64Array
export type AdvectionScheme = 'upwind' | 'linear'
export function coefficient(c: Coefficient, i: number) {
  return typeof c === 'number' ? c : c[i]
}
export function validateCoefficient(mesh: Mesh, c: Coefficient, label: string, nonnegative = false) {
  if (typeof c === 'number') check(Number.isFinite(c) && (!nonnegative || c >= 0), 'invalid ' + label)
  else {
    check(c.length === mesh.nCells, label + ' length must equal cell count')
    for (let i = 0; i < c.length; i++)
      check(Number.isFinite(c[i]) && (!nonnegative || c[i] >= 0), 'invalid ' + label + ' at cell ' + i)
  }
}
export function boundaryValue(mesh: Mesh, x: Float64Array, bc: ScalarBoundary, f: number) {
  return bc.fixed[f]
    ? bc.value[f] + (bc.ownerFraction?.[f] ?? 0) * x[mesh.owner[f]]
    : x[mesh.owner[f]] + bc.gradient[f] * mesh.distance[f]
}
export function interpolate(mesh: Mesh, x: Float64Array, bc = emptyBoundary(mesh)) {
  check(x.length === mesh.nCells, 'interpolation needs one value per cell')
  const y = new Float64Array(mesh.nFaces)
  for (let f = 0; f < mesh.nFaces; f++) {
    const a = mesh.owner[f],
      b = mesh.other[f]
    if (b === -2) {
      y[f] = y[mesh.pair[f]]
      continue
    }
    y[f] = b < 0 ? boundaryValue(mesh, x, bc, f) : x[a] + mesh.weight[f] * (x[b] - x[a])
  }
  return y
}
/** Conservative Gauss gradient. Optional skew corrections move linear interpolants to face centroids. */
export function gradient(mesh: Mesh, x: Float64Array, bc = emptyBoundary(mesh), skewPasses = 0): VectorField {
  const y = interpolate(mesh, x, bc)
  let g = vectorField(mesh.nCells)
  check(Number.isInteger(skewPasses) && skewPasses >= 0, 'invalid skew correction count')
  for (let pass = 0; pass <= skewPasses; pass++) {
    const prev = g
    if (pass) g = vectorField(mesh.nCells)
    for (let f = 0; f < mesh.nFaces; f++) {
      const a = mesh.owner[f],
        b = mesh.other[f],
        s = mesh.areaVectors[f]
      if (b === -2) continue
      let value = y[f]
      if (pass && b >= 0) {
        const w = mesh.weight[f]
        for (const d of axes) {
          const skew = mesh.faceCenters[f][d] - mesh.centers[a][d] - w * mesh.delta[f][d]
          value += skew * ((1 - w) * prev[d][a] + w * prev[d][b])
        }
      }
      for (const d of axes) {
        // Subtracting the cell value cancels a constant field exactly.
        g[d][a] += (value - x[a]) * s[d]
        if (b >= 0) g[d][b] -= (value - x[b]) * s[d]
      }
    }
    for (const component of g) for (let i = 0; i < mesh.nCells; i++) component[i] /= mesh.volumes[i]
  }
  return g
}
export function surfaceSum(mesh: Mesh, flux: Float64Array) {
  check(flux.length === mesh.nFaces, 'flux length must equal face count')
  const sum = new Float64Array(mesh.nCells)
  for (let f = 0; f < mesh.nFaces; f++) {
    const b = mesh.other[f]
    if (b === -2) continue
    sum[mesh.owner[f]] += flux[f]
    if (b >= 0) sum[b] -= flux[f]
  }
  return sum
}
export function divergence(mesh: Mesh, flux: Float64Array) {
  const div = surfaceSum(mesh, flux)
  for (let i = 0; i < mesh.nCells; i++) div[i] /= mesh.volumes[i]
  return div
}
export function faceFlux(mesh: Mesh, U: VectorField, bc?: FlowBoundary) {
  check(U.length === 3 && U.every((x) => x.length === mesh.nCells), 'velocity must cover the mesh')
  const phi = new Float64Array(mesh.nFaces)
  for (let f = 0; f < mesh.nFaces; f++) {
    const a = mesh.owner[f],
      b = mesh.other[f],
      s = mesh.areaVectors[f]
    if (b === -2) phi[f] = -phi[mesh.pair[f]]
    else if (b < 0) phi[f] = bc?.prescribed[f] ? bc.normalFlux[f] : dotAt(U, a, s)
    else {
      const u = dotAt(U, a, s)
      phi[f] = u + mesh.weight[f] * (dotAt(U, b, s) - u)
    }
  }
  return phi
}

export interface Diffusion {
  conductance: Float64Array
  explicitFlux: Float64Array
}
/** g (x_N - x_P) + explicitFlux approximates diffusivity times outward normal derivative times area. */
export function diffusion(
  mesh: Mesh,
  gamma: Coefficient,
  bc: ScalarBoundary,
  grad?: VectorField,
  average: 'harmonic' | 'linear' = 'harmonic',
): Diffusion {
  validateCoefficient(mesh, gamma, 'diffusivity', true)
  const conductance = new Float64Array(mesh.nFaces),
    explicitFlux = new Float64Array(mesh.nFaces)
  for (let f = 0; f < mesh.nFaces; f++) {
    const a = mesh.owner[f],
      b = mesh.other[f],
      w = mesh.weight[f]
    if (b === -2) continue
    let k = coefficient(gamma, a)
    if (b >= 0) {
      const r = coefficient(gamma, b)
      k = average === 'linear' ? k + w * (r - k) : k === 0 || r === 0 ? 0 : 1 / (w / k + (1 - w) / r)
    } else if (!bc.fixed[f]) {
      explicitFlux[f] = k * mesh.areas[f] * bc.gradient[f]
      continue
    }
    conductance[f] = (k * mesh.areas[f]) / mesh.distance[f]
    if (grad) {
      const c = mesh.correction[f],
        ga = dotAt(grad, a, c)
      explicitFlux[f] =
        k * (b < 0 ? ga * (1 - (bc.ownerFraction?.[f] ?? 0)) : ga + w * (dotAt(grad, b, c) - ga))
    }
  }
  return { conductance, explicitFlux }
}
export function diffusiveFlux(mesh: Mesh, x: Float64Array, bc: ScalarBoundary, d: Diffusion) {
  const result = new Float64Array(mesh.nFaces)
  for (let f = 0; f < mesh.nFaces; f++) {
    const b = mesh.other[f]
    result[f] =
      b === -2
        ? -result[mesh.pair[f]]
        : d.conductance[f] * ((b < 0 ? boundaryValue(mesh, x, bc, f) : x[b]) - x[mesh.owner[f]]) +
          d.explicitFlux[f]
  }
  return result
}
export function laplacian(mesh: Mesh, x: Float64Array, gamma: Coefficient = 1, bc = emptyBoundary(mesh)) {
  const grad = mesh.maxNonOrthogonality > 1e-5 ? gradient(mesh, x, bc, 1) : undefined
  return divergence(mesh, diffusiveFlux(mesh, x, bc, diffusion(mesh, gamma, bc, grad)))
}
export function addDiffusion(A: FvMatrix, bc: ScalarBoundary, d: Diffusion) {
  const { mesh, diag, upper, lower, rhs } = A
  for (let f = 0; f < mesh.nFaces; f++) {
    const a = mesh.owner[f],
      b = mesh.other[f]
    if (b === -2 || b === a) continue
    const g = d.conductance[f],
      e = d.explicitFlux[f]
    diag[a] += g * (1 - (bc.ownerFraction?.[f] ?? 0))
    rhs[a] += e
    if (b >= 0) {
      diag[b] += g
      upper[f] -= g
      lower[f] -= g
      rhs[b] -= e
    } else rhs[a] += g * bc.value[f]
  }
}
export function addConvection(
  A: FvMatrix,
  flux: Float64Array,
  bc: ScalarBoundary,
  scheme: AdvectionScheme = 'upwind',
) {
  const { mesh, diag, upper, lower, rhs } = A
  check(scheme === 'linear' || scheme === 'upwind', 'invalid advection scheme')
  check(flux.length === mesh.nFaces, 'invalid flux length')
  for (let f = 0; f < mesh.nFaces; f++) {
    const a = mesh.owner[f],
      b = mesh.other[f]
    if (b === -2 || b === a) continue
    const q = finite(flux[f], 'face flux')
    if (q === 0) continue
    if (b >= 0) {
      const r = scheme === 'linear' ? q * mesh.weight[f] : Math.min(q, 0)
      diag[a] += q - r
      upper[f] += r
      lower[f] -= q - r
      diag[b] -= r
    } else if (bc.fixed[f] && (q < 0 || scheme === 'linear')) {
      rhs[a] -= q * bc.value[f]
      diag[a] += q * (bc.ownerFraction?.[f] ?? 0)
    } else {
      diag[a] += q
      rhs[a] -= q * bc.gradient[f] * mesh.distance[f]
    }
  }
}

export interface TransportOptions {
  /** Omit dt for a steady equation. */
  dt?: number
  flux?: Float64Array
  diffusivity?: Coefficient
  boundary?: ScalarBoundary
  source?: Coefficient
  sink?: Coefficient
  scheme?: AdvectionScheme
  correctionGradient?: VectorField
}
/** Assemble d(x)/dt + div(U x) - div(gamma grad x) + sink x = source, integrated over each volume. */
export function transportMatrix(mesh: Mesh, old: Float64Array, options: TransportOptions = {}) {
  const {
    dt,
    source = 0,
    sink = 0,
    boundary = emptyBoundary(mesh),
    flux,
    diffusivity = 0,
    scheme,
    correctionGradient,
  } = options
  check(old.length === mesh.nCells, 'transport needs one value per cell')
  const invDt = dt === undefined ? 0 : 1 / positive(dt, 'dt')
  validateCoefficient(mesh, source, 'source')
  validateCoefficient(mesh, sink, 'sink', true)
  const A = new FvMatrix(mesh)
  for (let i = 0; i < mesh.nCells; i++) {
    A.diag[i] = mesh.volumes[i] * (invDt + coefficient(sink, i))
    A.rhs[i] = mesh.volumes[i] * (old[i] * invDt + coefficient(source, i))
  }
  if (diffusivity !== 0) addDiffusion(A, boundary, diffusion(mesh, diffusivity, boundary, correctionGradient))
  if (flux) addConvection(A, flux, boundary, scheme)
  return A
}
