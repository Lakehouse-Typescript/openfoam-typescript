import { test } from 'node:test'
import assert from 'node:assert/strict'
import {
  boxMesh,
  Mesh,
  Simulation,
  scalarBoundary,
  scalar,
  gradient,
  laplacian,
  vector,
  faceFlux,
  divergence,
  surfaceSum,
  interpolate,
  readFoamMesh,
  writeFoamMesh,
} from 'openfoam-typescript'

const close = (a, b, tol = 1e-11) => assert.ok(Math.abs(a - b) < tol, a + ' differs from ' + b)
function tetra() {
  return {
    points: [
      [0, 0, 0],
      [1, 0, 0],
      [0, 1, 0],
      [0, 0, 1],
    ],
    faces: [
      [0, 2, 1],
      [0, 1, 3],
      [0, 3, 2],
      [1, 2, 3],
    ],
    owner: [0, 0, 0, 0],
    neighbour: [],
    patches: [{ name: 'shell', startFace: 0, nFaces: 4, type: 'wall' }],
  }
}
test('tetrahedron has exact moments, affine gradients and balanced diffusion', () => {
  const mesh = new Mesh(tetra())
  close(mesh.volumes[0], 1 / 6)
  for (const v of mesh.centers[0]) close(v, 0.25)
  const line = ([x, y, z]) => 4 + 3 * x - 2 * y + z
  const b = scalarBoundary(mesh, { shell: line }),
    v = scalar(line, mesh.centers)
  const g = gradient(mesh, v, b)
  ;[3, -2, 1].forEach((x, d) => close(g[d][0], x))
  close(laplacian(mesh, v, 1, b)[0], 0)
  const sim = new Simulation({
    mesh,
    nu: 0.1,
    dt: 0.01,
    heat: { diffusivity: 0.1 },
    boundaries: { shell: { temperature: 340 } },
  })
  assert.ok(sim.step().meanTemperature > 300)
})
test('warped, nonuniform hexahedra preserve volume and orientation', () => {
  const m = boxMesh({ nx: 4, ny: 3, nz: 2, map: ([x, y, z]) => [2 * x * x + 0.11 * y * z, y + 0.2 * z, z] })
  close(m.volume, 2)
  assert.ok(m.maxNonOrthogonality > 5)
  const round = readFoamMesh(writeFoamMesh(m))
  assert.deepEqual(round.volumes, m.volumes)
  assert.deepEqual(round.centers, m.centers)
})
test('graded spacing and sheared cells reproduce affine fields', () => {
  const mesh = boxMesh({ nx: 6, ny: 7, nz: 2, map: ([x, y, z]) => [x * x + 0.35 * y, y, z] })
  const fn = ([x, y, z]) => 1 + 2 * x - 3 * y + 4 * z
  const b = scalarBoundary(mesh, Object.fromEntries(mesh.patches.map((p) => [p.name, fn])))
  const x = scalar(fn, mesh.centers)
  const y = interpolate(mesh, x, b)
  for (let f = 0; f < mesh.nFaces; f++) close(y[f], fn(mesh.faceCenters[f]))
  const g = gradient(mesh, x, b, 1)
  for (let i = 0; i < mesh.nCells; i++) for (let d = 0; d < 3; d++) close(g[d][i], [2, -3, 4][d])
  for (const e of laplacian(mesh, x, 1, b)) close(e, 0, 2e-10)
})
test('oriented divergence integrates to net patch flux in 3D', () => {
  const m = boxMesh({ nx: 4, ny: 3, nz: 2, size: [2, 1, 3] })
  const U = vector(([x, y, z]) => [x, -y, z], m.centers)
  const phi = faceFlux(m, U)
  for (let f = m.nInternal; f < m.nFaces; f++) {
    const [x, y, z] = m.faceCenters[f],
      [a, b, c] = m.areaVectors[f]
    phi[f] = x * a - y * b + z * c
  }
  for (const x of divergence(m, phi)) close(x, 1)
  close(
    surfaceSum(m, phi).reduce((a, b) => a + b),
    6,
  )
  close(
    phi.slice(m.nInternal).reduce((a, b) => a + b),
    6,
  )
})
test('periodic face pairs cancel and a single-cell direction stays conservative', () => {
  const m = boxMesh({ nx: 1, ny: 5, nz: 2, periodic: ['x', 'y', 'z'] })
  const U = vector([1, 2, 3], m.centers),
    phi = faceFlux(m, U)
  for (let f = m.nInternal; f < m.nFaces; f++) close(phi[f], -phi[m.pair[f]])
  for (const v of divergence(m, phi)) close(v, 0)
  const sim = new Simulation({ mesh: m, initial: { velocity: U }, nu: 0.02, dt: 0.1 })
  close(sim.run(5).last.kineticEnergy, 7)
})
test('independent pressure gauges in disconnected chambers', () => {
  const mesh = boxMesh({ nx: 7, ny: 4, keep: (_, i) => i !== 3 })
  assert.equal(mesh.references.length, 2)
  assert.equal(mesh.patch('obstacle').nFaces, 8)
  const sim = new Simulation({
    mesh,
    nu: 0.1,
    dt: 0.01,
    pressureReference: { cell: 2, value: 2.3 },
    boundaries: { top: { velocity: [1, 0, 0] } },
  })
  assert.ok(sim.run(3).last.maxDivergence < 1e-9)
  close(sim.state.p[2], 2.3)
  close(sim.state.p[mesh.references[1]], 0)
})
test('mesh rejects broken topology, invalid geometry, labels and patches', () => {
  for (const change of [
    (m) => m.faces[0].reverse(),
    (m) => m.faces[1].push(7),
    (m) => m.faces[1].push(0),
    (m) => m.faces.forEach((f) => f.reverse()),
    (m) => m.points.push([2, 1, 0]),
    (m) => (m.points[0][0] = NaN),
    (m) => (m.owner[2] = 1e7),
    (m) => (m.patches[0].startFace = 1),
    (m) => (m.patches[0].nFaces = 3),
    (m) => (m.patches[0].type = 'rotating'),
  ]) {
    const input = tetra()
    change(input)
    assert.throws(() => new Mesh(input), RangeError)
  }
  assert.throws(() => boxMesh({ nx: 3, ny: 2, periodic: ['z'] }), /periodic/)
  assert.throws(
    () => boxMesh({ nx: 2, ny: 3, periodic: ['x'], keep: (_, i, j) => i !== 0 || j !== 0 }),
    /cyclic/,
  )
  assert.throws(() => boxMesh({ nx: 0, ny: 2 }), /integer/)
  assert.throws(() => boxMesh({ nx: 2, ny: 3, keep: () => false }), /fluid cell/)
})

test('repeated probes match exhaustive search on clipped, graded and uniform grids', () => {
  const meshes = [
    boxMesh({ nx: 16, ny: 16, size: [16, 16, 1] }),
    boxMesh({
      nx: 10,
      ny: 7,
      nz: 4,
      map: ([x, y, z]) => [x * x + y * 0.13, y + 0.1 * z, z],
      keep: ([x, y]) => x < 0.25 || y > 0.2,
    }),
  ]
  for (const m of meshes) {
    const verify = (p) => {
      const squared = m.centers.map(([x, y, z]) => (p[0] - x) ** 2 + (p[1] - y) ** 2 + (p[2] - z) ** 2)
      assert.equal(m.nearest(p), squared.indexOf(Math.min(...squared)))
    }
    for (const p of m.centers) verify(p)
    for (let i = 0; i < 500; i++)
      verify([((i * 199) % 501) / 400, ((i * 109) % 709) / 600, ((i * 67) % 683) / 500 - 0.15])
    for (const point of [
      [8, 8, 0.5],
      [-2, 3, 0],
      [8, 0.5, 30],
      [1, 1, 1],
      [0.5, 0.5, 0.5],
    ])
      verify(point)
    assert.throws(() => m.nearest([0, 0, NaN]), /probe/)
  }
})
