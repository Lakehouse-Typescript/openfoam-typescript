import { test } from 'node:test'
import assert from 'node:assert/strict'
import {
  FvMatrix,
  boxMesh,
  scalarBoundary,
  transportMatrix,
  gradient,
  faceFlux,
  vector,
  divergence,
  diffusion,
  diffusiveFlux,
} from 'openfoam-typescript'
const close = (a, b, tol = 1e-10) => assert.ok(Math.abs(a - b) < tol, a + ' differs from ' + b)

test('PCG and BiCGStab solve symmetric and nonsymmetric small systems with known answers', () => {
  for (const method of ['pcg', 'bicgstab']) {
    const A = new FvMatrix(boxMesh({ nx: 2, ny: 1 }))
    A.diag.set([4, 3])
    A.upper[0] = -1
    A.lower[0] = method === 'pcg' ? -1 : -2
    A.rhs.set(A.multiply(Float64Array.of(2, 3)))
    const x = new Float64Array(2)
    const result = A.solve(x, { method })
    assert.equal(result.converged, true)
    assert.ok(result.iterations <= 2)
    close(x[0], 2)
    close(x[1], 3)
    assert.equal(A.solve(x, { method }).iterations, 0)
    A.constrain(0, 2)
    x.fill(0)
    A.solve(x, { method })
    close(x[1], 3)
  }
})
test('steady conduction across a material interface preserves the series resistance', () => {
  const m = boxMesh({ nx: 8, ny: 2 })
  const bc = scalarBoundary(m, { left: 1, right: 0 })
  const k = Float64Array.from(m.centers, ([x]) => (x < 0.5 ? 1 : 4))
  const T = new Float64Array(m.nCells)
  const A = transportMatrix(m, T, { diffusivity: k, boundary: bc })
  assert.ok(A.solve(T, { method: 'pcg', tolerance: 1e-13 }).converged)
  for (let i = 0; i < T.length; i++) {
    const x = m.centers[i][0]
    close(T[i], x < 0.5 ? 1 - 1.6 * x : 0.4 * (1 - x))
  }
  const flux = diffusiveFlux(m, T, bc, diffusion(m, k, bc))
  for (const v of divergence(m, flux)) close(v, 0)
  close(flux[m.patch('left').startFace], 0.8)
  close(flux[m.patch('right').startFace], -0.8)
})
test('fixed normal gradient gives a linear profile with the outward sign convention', () => {
  const m = boxMesh({ nx: 9, ny: 2 })
  const bc = scalarBoundary(m, { left: 3, right: { gradient: 2 } })
  const T = new Float64Array(m.nCells)
  const A = transportMatrix(m, T, { diffusivity: 0.1, boundary: bc })
  assert.ok(A.solve(T, { method: 'pcg', preconditioner: 'jacobi' }).converged)
  for (const v of gradient(m, T, bc)[0]) close(v, 2)
})
test('one-way inlet transport and an implicit sink satisfy the cell recurrence', () => {
  const m = boxMesh({ nx: 5, ny: 1 })
  const flux = faceFlux(m, vector([1, 0, 0], m.centers))
  const bc = scalarBoundary(m, { left: { inletValue: 10 }, right: { inletValue: 20 } }, 0, flux)
  const x = new Float64Array(5)
  const A = transportMatrix(m, x, { flux, boundary: bc, sink: 2 })
  assert.ok(A.solve(x, { tolerance: 1e-13 }).converged)
  for (let i = 0; i < 5; i++) close(x[i], 10 / 1.4 ** (i + 1))
})
test('residual and solver guards expose incomplete or invalid solves', () => {
  const mesh = boxMesh({ nx: 6, ny: 5 }),
    x = new Float64Array(mesh.nCells)
  const A = transportMatrix(mesh, x, { diffusivity: 1, dt: 0.1, boundary: scalarBoundary(mesh, { left: 1 }) })
  const r = A.solve(x, { maxIterations: 1, method: 'pcg' })
  assert.equal(r.converged, false)
  assert.ok(r.residual > 0)
  assert.throws(() => A.solve(x, { preconditioner: 'dic', method: 'bicgstab' }), /DIC/)
  assert.throws(() => A.constrain(100, 1), /reference/)
  assert.throws(() => transportMatrix(mesh, x, { diffusivity: -1 }), /diffusivity/)
  assert.throws(() => transportMatrix(mesh, x, { dt: 0 }), /positive/)
  assert.throws(() => A.multiply(x, x), /buffers/)
})
