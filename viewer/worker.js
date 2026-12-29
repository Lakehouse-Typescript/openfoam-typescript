import { Simulation, exampleCase, flowBoundary, velocityGradient, writeVTU } from 'openfoam-typescript'
let sim
function frame(stats, geometry) {
  const { state, mesh } = sim
  const { U, p, nut, T } = state
  const bc = flowBoundary(mesh, sim.options.boundaries ?? {}, U, state.time)
  const g = velocityGradient(mesh, U, bc.velocity)
  const speed = p.map((_, i) => Math.hypot(U[0][i], U[1][i], U[2][i]))
  const curl = p.map((_, i) => g[1][0][i] - g[0][1][i])
  self.postMessage({ type: 'frame', geometry, stats, fields: { speed, p, nut, T, curl, u: U[0], v: U[1] } })
}
self.onmessage = ({ data }) => {
  try {
    if (data.type === 'open') {
      const { name, n, nu, dt, model, seed } = data
      const options = exampleCase(name, n)
      if (options.turbulence?.model !== model) options.turbulence = { model }
      if (nu != null) options.nu = nu
      if (dt != null) options.dt = dt
      if (seed) options.initial = seed.initial
      sim = new Simulation(options)
      const mesh = sim.mesh
      const nx = n * (name === 'wake' ? 3 : name === 'duct' || name === 'channel' ? 2 : 1),
        ny = n,
        nz = name === 'duct' ? Math.ceil(n / 2) : 1
      const ids = new Int32Array(nx * ny * nz).fill(-1)
      const h = mesh.centers[0][1] * 2
      for (const [i, [x, y, z]] of mesh.centers.entries()) {
        const k = nz === 1 ? 0 : Math.floor(2 * z * nz)
        ids[(k * ny + Math.floor(y / h)) * nx + Math.floor(x / h)] = i
      }
      frame(seed?.last ?? sim.diagnostics(), {
        nx,
        ny,
        nz,
        ids,
        h,
        total: mesh.nCells,
        thermal: !!options.heat,
      })
    } else if (data.type === 'step') frame(sim.step())
    else if (data.type === 'export')
      self.postMessage({ type: 'file', step: sim.state.step, text: writeVTU(sim.mesh, sim.state) })
  } catch (error) {
    self.postMessage({ type: 'error', message: error.message })
  }
}
