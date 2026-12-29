import assert from 'node:assert/strict'
import { Simulation, boxMesh, exampleCase } from 'openfoam-typescript'

function rms(mesh, x, exact) {
  let error = 0
  for (let i = 0; i < mesh.nCells; i++) error += mesh.volumes[i] * (x[i] - exact(mesh.centers[i])) ** 2
  return Math.sqrt(error / mesh.volume)
}
function refinement(name, levels, measure) {
  const values = levels.map(measure)
  console.log(name)
  console.table(levels.map((n, i) => ({ n, ...values[i] })))
  for (let i = 1; i < values.length; i++)
    for (const key of Object.keys(values[i])) {
      assert.ok(values[i][key] < values[i - 1][key], name + ' ' + key + ' should decrease with refinement')
    }
  return values.at(-1)
}
const channel = refinement('Plane Poiseuille flow, periodic in x', [8, 16, 32], (n) => {
  const mesh = boxMesh({ nx: 3, ny: n, periodic: ['x'] })
  const exact = ([, y]) => 4 * y * (1 - y)
  const sim = new Simulation({
    mesh,
    nu: 0.1,
    dt: 0.05,
    acceleration: [0.8, 0, 0],
    initial: { velocity: (c) => [exact(c), 0, 0] },
  })
  const r = sim.run(160).last
  assert.ok(r.maxDivergence < 1e-9)
  const e = rms(mesh, sim.state.U[0], exact)
  assert.ok(Math.abs(n * n * e - 1) < 0.01)
  return { velocityRms: e }
})
assert.ok(channel.velocityRms < 1e-3)

const vortices = refinement(
  'Taylor-Green velocity, kinematic pressure and a transported thermal mode at t = 0.1 s',
  [8, 16, 32],
  (n) => {
    const sim = new Simulation({ ...exampleCase('vortices', n), dt: 0.01 })
    const { mesh } = sim
    const report = sim.run(10).last
    assert.ok(report.maxDivergence < 1e-9)
    assert.ok(Math.abs(report.heat.imbalance) < 1e-7)
    const p = ([x, y]) => (Math.cos(2 * x) + Math.cos(2 * y)) / 4
    return {
      velocityRms: rms(mesh, sim.state.U[0], ([x, y]) => Math.sin(x) * Math.cos(y) * Math.exp(-0.01)),
      pressureRms: rms(mesh, sim.state.p, (c) => (p(c) - p(mesh.centers[0])) * Math.exp(-0.02)),
      temperatureRms: rms(
        mesh,
        sim.state.T,
        ([x, y]) => 300 + 20 * Math.sin(x) * Math.sin(y) * Math.exp(-0.005),
      ),
    }
  },
)
assert.ok(vortices.velocityRms < 0.0011 && vortices.pressureRms < 0.008 && vortices.temperatureRms < 0.00018)

const decay = refinement('Homogeneous k-epsilon decay at t = 1 s', [10, 20, 40], (n) => {
  const k = 0.1,
    epsilon = 0.02,
    C2 = 1.92
  const mesh = boxMesh({ nx: 3, ny: 3, periodic: ['x', 'y'] })
  const sim = new Simulation({ mesh, nu: 0.01, dt: 1 / n, turbulence: { model: 'kEpsilon', k, epsilon, C2 } })
  sim.run(n)
  const factor = 1 + ((C2 - 1) * epsilon) / k
  return {
    kError: Math.abs(sim.state.k[0] - k * factor ** (-1 / (C2 - 1))),
    epsilonError: Math.abs(sim.state.epsilon[0] - epsilon * factor ** (-C2 / (C2 - 1))),
  }
})
assert.ok(decay.kError < 1e-4 && decay.epsilonError < 5e-5)

// G. de Vahl Davis (1983), Table V. https://doi.org/10.1002/fld.1650030305
const Pr = 0.71,
  Ra = 1e4,
  nu = Math.sqrt(Pr / Ra),
  alpha = nu / Pr,
  reference = 2.243
const data = []
for (const n of [12, 24, 48]) {
  const mesh = boxMesh({ nx: n, ny: n, size: [1, 1, 1 / n] })
  const sim = new Simulation({
    mesh,
    nu,
    dt: 1.7 / n,
    scheme: 'linear',
    heat: { diffusivity: alpha, scheme: 'linear' },
    buoyancy: { beta: 0.001, gravity: [0, -1000, 0], referenceTemperature: 300 },
    initial: { temperature: ([x]) => 300.5 - x },
    boundaries: { left: { temperature: 300.5 }, right: { temperature: 299.5 } },
  })
  const { last, reason } = sim.run({
    endTime: 45,
    steady: { velocity: 1e-6, temperature: 1e-6, minSteps: 50 },
  })
  assert.equal(reason, 'steady')
  const { phi, T } = sim.state
  let rate = 0
  for (let f = 0; f < mesh.nInternal; f++) {
    if (Math.abs(mesh.faceCenters[f][0] - 0.5) > 1e-8) continue
    const a = mesh.owner[f],
      b = mesh.neighbour[f]
    rate += phi[f] * (0.5 * (T[a] + T[b]) - 300) - (alpha * mesh.areas[f] * (T[b] - T[a])) / mesh.distance[f]
  }
  const Nu = (rate * n) / alpha
  data.push({ n, steps: last.step, Nu, relativeError: Math.abs(Nu - reference) / reference })
  assert.ok(Math.abs(last.heat.imbalance) < 1e-8 && last.maxDivergence < 1e-8)
}
console.log('Natural convection, midplane Nusselt number at Ra = 10000, Pr = 0.71')
console.table(data)
assert.ok(data[2].relativeError < 0.006 && data[2].relativeError < data[1].relativeError / 3)
const extrapolated = (4 * data[2].Nu - data[1].Nu) / 3
console.log('Richardson extrapolation', extrapolated, 'published', reference)
assert.ok(Math.abs(extrapolated - reference) < 0.003)
