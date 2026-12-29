import { scalarBoundary, type Boundaries } from './boundary.js'
import {
  coefficient,
  diffusion,
  diffusiveFlux,
  gradient,
  transportMatrix,
  type AdvectionScheme,
  type Coefficient,
} from './finite-volume.js'
import { check, finite, positive, scalar, type ScalarInput } from './math.js'
import type { LinearOptions } from './matrix.js'
import type { Mesh } from './mesh.js'

export interface HeatOptions {
  /** Molecular thermal diffusivity in m²/s. */
  diffusivity: ScalarInput
  /** Volumetric heating divided by volumetric heat capacity, in K/s. */
  source?: ScalarInput
  turbulentPrandtl?: number
  scheme?: AdvectionScheme
}
export interface HeatBalance {
  storageRate: number
  sourceRate: number
  outwardRate: number
  imbalance: number
  patches: Record<string, number>
}
export function advanceHeat(
  mesh: Mesh,
  T: Float64Array,
  flux: Float64Array,
  nut: Float64Array,
  dt: number,
  time: number,
  heat: HeatOptions,
  conditions: Boundaries,
  linear: LinearOptions,
) {
  const pr = positive(heat.turbulentPrandtl ?? 0.85, 'turbulentPrandtl')
  const gamma = scalar(heat.diffusivity, mesh.centers, 'thermal diffusivity')
  for (let i = 0; i < gamma.length; i++) {
    check(gamma[i] >= 0, 'thermal diffusivity must be nonnegative')
    gamma[i] += nut[i] / pr
  }
  const source: Coefficient = scalar(heat.source ?? 0, mesh.centers, 'heat source')
  const boundary = scalarBoundary(
    mesh,
    Object.fromEntries(mesh.patches.map((p) => [p.name, conditions[p.name]?.temperature ?? 'zeroGradient'])),
    time,
    flux,
  )
  const scheme = heat.scheme ?? 'upwind'
  const correctionGradient = mesh.maxNonOrthogonality > 1e-5 ? gradient(mesh, T, boundary, 1) : undefined
  const A = transportMatrix(mesh, T, {
    dt,
    flux,
    diffusivity: gamma,
    source,
    boundary,
    scheme,
    ...(correctionGradient ? { correctionGradient } : {}),
  })
  const next = T.slice()
  const report = A.solve(next, { ...linear, method: 'bicgstab' })
  check(report.converged, 'heat solve failed to converge, residual ' + report.residual)
  const conduction = diffusiveFlux(mesh, next, boundary, diffusion(mesh, gamma, boundary, correctionGradient))
  let storageRate = 0,
    sourceRate = 0,
    outwardRate = 0
  for (let i = 0; i < T.length; i++) {
    storageRate += ((finite(next[i], 'temperature') - T[i]) * mesh.volumes[i]) / dt
    sourceRate += coefficient(source, i) * mesh.volumes[i]
  }
  const patches: Record<string, number> = Object.create(null)
  for (const p of mesh.patches) {
    let rate = 0
    for (let f = p.startFace; f < p.startFace + p.nFaces; f++) {
      const a = mesh.owner[f],
        b = mesh.other[f]
      if (mesh.pair[f] >= 0) {
        const master = b === -2 ? mesh.pair[f] : f
        const left = mesh.owner[master],
          right = mesh.other[master]
        const tf =
          scheme === 'linear'
            ? next[left] + mesh.weight[master] * (next[right] - next[left])
            : next[flux[master] < 0 ? right : left]
        rate += flux[f] * tf - conduction[f]
      } else {
        const tf = boundary.fixed[f]
          ? flux[f] < 0 || scheme === 'linear'
            ? boundary.value[f]
            : next[a]
          : next[a] + boundary.gradient[f] * mesh.distance[f]
        rate += flux[f] * tf - conduction[f]
      }
    }
    patches[p.name] = rate
    outwardRate += rate
  }
  const balance: HeatBalance = {
    storageRate,
    sourceRate,
    outwardRate,
    imbalance: storageRate + outwardRate - sourceRate,
    patches,
  }
  return { T: next, report, balance }
}
