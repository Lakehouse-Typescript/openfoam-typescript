import { axes, check, count, finite, vectorField, type VectorField } from './math.js'
import { FvMatrix, type LinearOptions, type LinearReport } from './matrix.js'
import { addDiffusion, diffusion, diffusiveFlux, faceFlux, gradient, surfaceSum } from './finite-volume.js'
import type { FlowBoundary } from './boundary.js'
import type { Mesh } from './mesh.js'

export interface PressureOptions {
  correctors?: number
  nonOrthogonalCorrectors?: number
  pressureReference?: { cell: number; value: number }
  linear?: Omit<LinearOptions, 'method' | 'preconditioner'>
  pressurePreconditioner?: 'jacobi' | 'dic'
}
export function correctPressure(
  mesh: Mesh,
  bc: FlowBoundary,
  momentum: FvMatrix[],
  predicted: VectorField,
  oldPressure: Float64Array,
  oldU: VectorField,
  oldFlux: Float64Array,
  dt: number,
  options: PressureOptions,
  reports: Record<string, LinearReport>,
) {
  const correctors = count(options.correctors ?? 2, 'correctors')
  const skewed = mesh.maxNonOrthogonality > 1e-5
  const passes = count(options.nonOrthogonalCorrectors ?? (skewed ? 2 : 0), 'nonOrthogonalCorrectors', 0)
  const ref = options.pressureReference
  if (ref)
    check(
      Number.isInteger(ref.cell) &&
        ref.cell >= 0 &&
        ref.cell < mesh.nCells &&
        !bc.outlet[mesh.component[ref.cell]],
      'invalid pressure reference or region already has fixed pressure',
    )
  // Split all three momentum equations around one diagonal. Slip can make the
  // component diagonals different, so carry their remainder into H.
  const diagonal = momentum[0].diag.map((v, i) => Math.max(v, momentum[1].diag[i], momentum[2].diag[i]))
  const rAU = mesh.volumes.map((v, i) => v / diagonal[i])
  const p = oldPressure.slice()
  // Keep the arbitrary datum out of the linear system and its stopping criterion.
  const datum = mesh.references.map((cell, id) =>
    bc.outlet[id] ? 0 : oldPressure[ref && mesh.component[ref.cell] === id ? ref.cell : cell],
  )
  for (let i = 0; i < p.length; i++) p[i] -= datum[mesh.component[i]]
  if (ref) finite(ref.value, 'pressure reference')
  const H = vectorField(mesh.nCells)
  const U = predicted
  const phi = new Float64Array(mesh.nFaces)
  const previous = faceFlux(mesh, oldU, bc)
  for (let corr = 0; corr < correctors; corr++) {
    for (const d of axes) {
      const A = momentum[d]
      A.multiply(U[d], H[d], true)
      for (let i = 0; i < mesh.nCells; i++)
        H[d][i] = (A.rhs[i] - H[d][i] + (diagonal[i] - A.diag[i]) * U[d][i]) / diagonal[i]
    }
    const provisional = faceFlux(mesh, H, bc)
    // Carry forward the difference between conservative flux and interpolated cell velocity.
    // This keeps collocated pressure coupling effective even at small time steps.
    for (let f = 0; f < mesh.nFaces; f++) {
      const a = mesh.owner[f],
        b = mesh.other[f]
      if (b === -2) {
        provisional[f] = -provisional[mesh.pair[f]]
        continue
      }
      if (b < 0) continue
      const r = rAU[a] + mesh.weight[f] * (rAU[b] - rAU[a])
      const mismatch = oldFlux[f] - previous[f]
      const limiter = Math.max(0, 1 - Math.abs(mismatch) / (Math.abs(oldFlux[f]) + 1e-15))
      provisional[f] += (r / dt) * limiter * mismatch
    }
    const sum = surfaceSum(mesh, provisional)
    for (let pass = 0; pass <= passes; pass++) {
      const grad = skewed && passes ? gradient(mesh, p, bc.pressure, 1) : undefined
      const stencil = diffusion(mesh, rAU, bc.pressure, grad, 'linear')
      const A = new FvMatrix(mesh)
      for (let i = 0; i < mesh.nCells; i++) A.rhs[i] = -sum[i]
      addDiffusion(A, bc.pressure, stencil)
      for (const [id, cell] of mesh.references.entries()) {
        if (bc.outlet[id]) continue
        if (ref && mesh.component[ref.cell] === id) A.constrain(ref.cell, 0)
        else A.constrain(cell, 0)
      }
      const result = (reports['p.' + corr + '.' + pass] = A.solve(p, {
        absoluteTolerance: (1e-12 * mesh.volume) / mesh.nCells,
        ...options.linear,
        method: 'pcg',
        preconditioner: options.pressurePreconditioner ?? 'dic',
      }))
      check(
        result.converged,
        'pressure solve failed after ' + result.iterations + ' iterations, residual ' + result.residual,
      )
      if (pass === passes) {
        const pressureFlux = diffusiveFlux(mesh, p, bc.pressure, stencil)
        for (let f = 0; f < phi.length; f++) phi[f] = provisional[f] - pressureFlux[f]
      }
    }
    const gradP = gradient(mesh, p, bc.pressure, skewed ? 1 : 0)
    for (const d of axes) for (let i = 0; i < mesh.nCells; i++) U[d][i] = H[d][i] - rAU[i] * gradP[d][i]
  }
  if (ref)
    for (let i = 0; i < p.length; i++) if (mesh.component[i] === mesh.component[ref.cell]) p[i] += ref.value
  return { p, U, phi }
}
