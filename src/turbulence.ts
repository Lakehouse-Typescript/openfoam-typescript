import {
  axes,
  check,
  finite,
  positive,
  scalar,
  vectorField,
  type ScalarInput,
  type VectorField,
} from './math.js'
import { scalarBoundary, type Boundaries, type VectorBoundary } from './boundary.js'
import { gradient, transportMatrix } from './finite-volume.js'
import type { LinearOptions, LinearReport } from './matrix.js'
import type { Mesh } from './mesh.js'

export type TurbulenceModel =
  | { model: 'laminar' }
  | { model: 'smagorinsky'; Cs?: number; filterWidth?: number }
  | { model: 'wale'; Cw?: number; filterWidth?: number }
  | {
      model: 'kEpsilon'
      k?: ScalarInput
      epsilon?: ScalarInput
      Cmu?: number
      C1?: number
      C2?: number
      sigmaK?: number
      sigmaEpsilon?: number
    }
export type VelocityGradient = [VectorField, VectorField, VectorField]
export function velocityGradient(mesh: Mesh, U: VectorField, bc: VectorBoundary): VelocityGradient {
  return axes.map((d) =>
    gradient(mesh, U[d], bc[d], mesh.maxNonOrthogonality > 1e-5 ? 1 : 0),
  ) as VelocityGradient
}
export function strainSquared(g: VelocityGradient, i: number) {
  let ss = 0
  for (const a of axes) for (const b of axes) ss += 0.5 * (g[a][b][i] + g[b][a][i]) ** 2
  return ss
}
function waleInvariant(g: VelocityGradient, i: number) {
  const square = (a: number, b: number) =>
    g[a][0][i] * g[0][b][i] + g[a][1][i] * g[1][b][i] + g[a][2][i] * g[2][b][i]
  const trace = (square(0, 0) + square(1, 1) + square(2, 2)) / 3
  let result = 0
  for (const a of axes)
    for (const b of axes) {
      const sd = 0.5 * (square(a, b) + square(b, a)) - (a === b ? trace : 0)
      result += sd * sd
    }
  return result
}
export interface TurbulenceState {
  nut: Float64Array
  k?: Float64Array
  epsilon?: Float64Array
}
export function initialTurbulence(mesh: Mesh, model: TurbulenceModel, g: VelocityGradient): TurbulenceState {
  const nut = new Float64Array(mesh.nCells)
  if (model.model === 'laminar') return { nut }
  if (model.model === 'kEpsilon') {
    const k = scalar(model.k ?? 1e-3, mesh.centers, 'k'),
      epsilon = scalar(model.epsilon ?? 1e-4, mesh.centers, 'epsilon')
    const cmu = positive(model.Cmu ?? 0.09, 'Cmu')
    for (let i = 0; i < k.length; i++)
      nut[i] = finite((cmu * positive(k[i], 'k') ** 2) / positive(epsilon[i], 'epsilon'), 'nut')
    return { nut, k, epsilon }
  }
  check(model.model === 'smagorinsky' || model.model === 'wale', 'unknown turbulence model')
  const C =
    model.model === 'smagorinsky' ? positive(model.Cs ?? 0.17, 'Cs') : positive(model.Cw ?? 0.325, 'Cw')
  if (model.filterWidth !== undefined) positive(model.filterWidth, 'filterWidth')
  for (let i = 0; i < nut.length; i++) {
    const s2 = strainSquared(g, i)
    const delta = model.filterWidth ?? Math.cbrt(mesh.volumes[i])
    if (model.model === 'smagorinsky') nut[i] = (C * delta) ** 2 * Math.sqrt(s2)
    else {
      const sd2 = waleInvariant(g, i)
      const denom = (s2 / 2) ** 2.5 + sd2 ** 1.25
      nut[i] = denom === 0 ? 0 : ((C * delta) ** 2 * sd2 ** 1.5) / denom
    }
    finite(nut[i], 'nut')
  }
  return { nut }
}

/** Extra div(nut grad(U)^T) term for a spatially varying eddy viscosity. */
export function transposeStress(mesh: Mesh, g: VelocityGradient, nut: Float64Array) {
  const source = vectorField(mesh.nCells)
  for (let f = 0; f < mesh.nFaces; f++) {
    const a = mesh.owner[f],
      b = mesh.other[f],
      w = mesh.weight[f]
    if (b === -2 || (b < 0 && mesh.patches[mesh.patchIndex[f]].type === 'empty')) continue
    for (const d of axes) {
      let t = 0
      for (const j of axes) {
        const left = nut[a] * g[j][d][a]
        t += mesh.areaVectors[f][j] * (b < 0 ? left : left + w * (nut[b] * g[j][d][b] - left))
      }
      source[d][a] += t / mesh.volumes[a]
      if (b >= 0) source[d][b] -= t / mesh.volumes[b]
    }
  }
  return source
}
export function updateTurbulence(
  mesh: Mesh,
  model: TurbulenceModel,
  old: TurbulenceState,
  g: VelocityGradient,
  nu: number,
  dt: number,
  time: number,
  flux: Float64Array,
  boundaries: Boundaries,
  linear: LinearOptions,
  reports: Record<string, LinearReport>,
): TurbulenceState {
  if (model.model !== 'kEpsilon') return initialTurbulence(mesh, model, g)
  const k = old.k!,
    epsilon = old.epsilon!,
    nut = old.nut
  const c1 = positive(model.C1 ?? 1.44, 'C1'),
    c2 = positive(model.C2 ?? 1.92, 'C2')
  const production = nut.map((v, i) => v * strainSquared(g, i))
  function solve(name: 'k' | 'epsilon', sigma: number, field: Float64Array, isK: boolean) {
    const diffusivity = nut.map((v) => nu + v / sigma)
    const source = production.map((v, i) => (isK ? v : (c1 * v * epsilon[i]) / k[i]))
    const sink = epsilon.map((v, i) => ((isK ? 1 : c2) * v) / k[i])
    const conditions = Object.fromEntries(
      mesh.patches.map((p) => {
        const bc = boundaries[p.name]
        const wall =
          (p.type === 'wall' || p.type === 'patch') && bc?.pressure === undefined && bc?.velocity !== 'slip'
        return [p.name, bc?.[name] ?? (isK && wall ? 0 : 'zeroGradient')]
      }),
    )
    const boundary = scalarBoundary(mesh, conditions, time, flux)
    for (let f = mesh.nInternal; f < mesh.nFaces; f++)
      if (boundary.fixed[f]) check(boundary.value[f] >= 0, 'invalid ' + name + ' boundary')
    const A = transportMatrix(mesh, field, {
      dt,
      diffusivity,
      source,
      sink,
      flux,
      boundary,
      ...(mesh.maxNonOrthogonality > 1e-5 ? { correctionGradient: gradient(mesh, field, boundary, 1) } : {}),
    })
    const result = field.slice()
    const report = (reports[name] = A.solve(result, { ...linear, method: 'bicgstab' }))
    check(report.converged, name + ' solve failed to converge')
    for (let i = 0; i < result.length; i++) result[i] = Math.max(1e-14, finite(result[i], name))
    return result
  }
  const newK = solve('k', positive(model.sigmaK ?? 1, 'sigmaK'), k, true)
  const newEpsilon = solve('epsilon', positive(model.sigmaEpsilon ?? 1.3, 'sigmaEpsilon'), epsilon, false)
  return initialTurbulence(mesh, { ...model, k: newK, epsilon: newEpsilon }, g)
}
