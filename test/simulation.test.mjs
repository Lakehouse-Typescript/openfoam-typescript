import { test } from 'node:test'
import assert from 'node:assert/strict'
import {
  Simulation,
  boxMesh,
  exampleCase,
  caseNames,
  checkpoint,
  restart,
  flowBoundary,
  velocityGradient,
  strainSquared,
  initialTurbulence,
  vector,
} from 'openfoam-typescript'

const close = (a, b, tol = 1e-10) => assert.ok(Math.abs(a - b) < tol, a + ' differs from ' + b)
test('3D periodic Couette flow with wall heat transfer preserves the exact solution', () => {
  const mesh = boxMesh({ nx: 6, ny: 8, nz: 4, periodic: ['x', 'z'] })
  const sim = new Simulation({
    mesh,
    nu: 0.1,
    dt: 0.02,
    initial: { velocity: ([, y]) => [y, 0, 0], temperature: ([, y]) => 280 + 40 * y },
    heat: { diffusivity: 0.05 },
    boundaries: { top: { velocity: [1, 0, 0], temperature: 320 }, bottom: { temperature: 280 } },
  })
  const { last } = sim.run(10)
  close(last.temperatureChange, 0)
  close(last.velocityChange, 0)
  close(last.meanTemperature, 300)
  close(last.heat.patches.top, -2)
  close(last.heat.patches.bottom, 2)
  close(last.heat.imbalance, 0)
  close(last.maxDivergence, 0)
})
test('heated fluid rises and cooled fluid descends in a sealed cavity', () => {
  const sim = new Simulation(exampleCase('convection', 12))
  const r = sim.run(25).last
  assert.ok(sim.probe([0.1, 0.5, 0]).velocity[1] > 0.02)
  assert.ok(sim.probe([0.9, 0.5, 0]).velocity[1] < -0.02)
  close(r.meanTemperature, 300, 1e-7)
  close(r.maxDivergence, 0, 1e-9)
  close(r.heat.imbalance, 0, 1e-8)
})
test('insulated heat source and time-varying boundary values advance in physical seconds', () => {
  const mesh = boxMesh({ nx: 4, ny: 3 })
  const sim = new Simulation({
    mesh,
    nu: 0.1,
    dt: 0.1,
    heat: { diffusivity: 0.01, source: 5 },
    boundaries: { top: { velocity: (_, t) => [t, 0, 0] } },
  })
  const seen = []
  const { last, reason } = sim.run({ endTime: 0.23, onStep: (r) => seen.push(r.time) })
  assert.deepEqual(seen, [0.1, 0.2, 0.23])
  assert.equal(reason, 'endTime')
  close(last.dt, 0.03)
  close(last.meanTemperature, 301.15, 1e-8)
  close(last.heat.sourceRate, 5)
  close(last.heat.imbalance, 0, 1e-8)
  assert.ok(last.maxSpeed > 0)
})
test('adaptive step respects Courant target and steady stopping checks fields', () => {
  const sim = new Simulation({
    mesh: boxMesh({ nx: 10, ny: 3, periodic: ['x', 'y'] }),
    dt: 1,
    nu: 0,
    maxCourant: 0.25,
    initial: { velocity: [2, 0, 0] },
  })
  const { performed, reason, last } = sim.run({ steps: 10, steady: { velocity: 1e-8, minSteps: 3 } })
  assert.equal(performed, 3)
  assert.equal(reason, 'steady')
  close(last.dt, 0.0125)
  close(last.courant, 0.25)
  assert.throws(() => sim.run({ endTime: 0 }), /future/)
  assert.throws(() => sim.run(0), /integer/)
})
test('flux through an open nonorthogonal channel balances patch by patch', () => {
  const mesh = boxMesh({ nx: 10, ny: 6, map: ([x, y, z]) => [x + 0.15 * y, y, z] })
  const sim = new Simulation({
    mesh,
    nu: 0.03,
    dt: 0.01,
    initial: { velocity: [0.3, 0, 0] },
    boundaries: { left: { velocity: [0.3, 0, 0] }, right: { pressure: 0 } },
  })
  const r = sim.run(8).last
  close(r.patchFlux.left, -0.3)
  close(r.patchFlux.right, 0.3, 1e-9)
  close(r.maxDivergence, 0, 1e-8)
  assert.ok(r.linear['p.1.2'].converged)
})
test('velocity inlet transports a bounded hot scalar and closes the heat budget', () => {
  const sim = new Simulation({
    mesh: boxMesh({ nx: 12, ny: 3 }),
    nu: 0.01,
    dt: 0.02,
    heat: { diffusivity: 0.004 },
    initial: { velocity: [1, 0, 0], temperature: 0 },
    boundaries: {
      left: { velocity: [1, 0, 0], temperature: 1 },
      right: { pressure: 0, temperature: { inletValue: 0 } },
      top: { velocity: 'slip' },
      bottom: { velocity: 'slip' },
    },
  })
  const { last } = sim.run(12)
  assert.ok(sim.state.T.every((t) => t >= -1e-10 && t <= 1 + 1e-10))
  assert.ok(sim.probe([0.1, 0.5, 0.5]).temperature > 0.65)
  assert.ok(sim.probe([0.9, 0.5, 0.5]).temperature < 0.05)
  close(last.heat.imbalance, 0, 1e-9)
})
test('WALE vanishes in simple shear and Smagorinsky has the expected magnitude', () => {
  const mesh = boxMesh({ nx: 4, ny: 4, nz: 4, periodic: ['x', 'z'] })
  const U = vector(([, y]) => [2 * y, 0, 0], mesh.centers)
  const grad = velocityGradient(mesh, U, flowBoundary(mesh, { top: { velocity: [2, 0, 0] } }, U, 0).velocity)
  const smag = initialTurbulence(mesh, { model: 'smagorinsky', Cs: 0.2 }, grad)
  const wale = initialTurbulence(mesh, { model: 'wale' }, grad)
  for (let i = 0; i < mesh.nCells; i++) {
    close(strainSquared(grad, i), 4)
    close(smag.nut[i], 0.005)
    close(wale.nut[i], 0)
  }
})
test('homogeneous k-epsilon decay matches the implicit destruction terms', () => {
  const mesh = boxMesh({ nx: 4, ny: 3, periodic: ['x', 'y'] })
  const k = 0.1,
    e = 0.02,
    dt = 0.05
  const sim = new Simulation({ mesh, dt, nu: 0.01, turbulence: { model: 'kEpsilon', k, epsilon: e } })
  const r = sim.step()
  close(sim.state.k[0], k / (1 + (dt * e) / k))
  close(sim.state.epsilon[0], e / (1 + (1.92 * dt * e) / k))
  close(r.maxNut, (0.09 * sim.state.k[0] ** 2) / sim.state.epsilon[0])
  assert.ok(r.linear.k.converged && r.linear.epsilon.converged)
})
test('eddy viscosity couples back into momentum and heat', () => {
  const opts = exampleCase('convection', 10)
  opts.initial = { velocity: ([, y]) => [y, 0, 0] }
  const base = new Simulation(opts)
  base.run(4)
  for (const model of ['smagorinsky', 'wale', 'kEpsilon']) {
    const other = new Simulation({ ...opts, turbulence: { model } })
    const r = other.run(4).last
    assert.ok(r.maxNut > 0)
    assert.notDeepEqual(other.state.T, base.state.T)
    assert.notDeepEqual(other.state.U, base.state.U)
    assert.ok(other.state.nut.every((v) => v >= 0))
    close(r.maxDivergence, 0, 1e-8)
  }
})
test('a failed pressure solve leaves all prior fields and time intact', () => {
  const options = exampleCase('cavity', 10)
  const sim = new Simulation({ ...options, linear: { maxIterations: 1, tolerance: 1e-14 } })
  const before = checkpoint(sim)
  assert.throws(() => sim.step(), /failed/)
  assert.equal(checkpoint(sim), before)
})
test('all examples resume with identical next fields and diagnostics', () => {
  for (const name of caseNames) {
    const options = exampleCase(name, 6)
    const s = new Simulation(options)
    s.run(4)
    const reloaded = restart(options, checkpoint(s))
    assert.deepEqual(s.step(), reloaded.step())
    assert.deepEqual(s.state, reloaded.state)
    assert.throws(() => restart(exampleCase(name, 7), checkpoint(s)), /mismatch/)
  }
})
test('invalid input reports the parameter, patch or physical incompatibility', () => {
  const opts = exampleCase('cavity', 6)
  for (const [extra, err] of [
    [{ nu: -1 }, /nu/],
    [{ dt: 0 }, /dt/],
    [{ initial: { temperature: [2] } }, /temperature/],
    [{ boundaries: { top: { velocity: [0, 1, 0] } } }, /unbalanced/],
    [{ boundaries: { lid: { velocity: [1, 0, 0] } } }, /lid/],
    [{ boundaries: { front: { temperature: 3 } } }, /constrained/],
    [{ boundaries: { left: { pressure: 0, velocity: 'noSlip' } } }, /fixed pressure/],
    [{ turbulence: { model: 'kEpsilon', k: -1 } }, /positive/],
    [{ buoyancy: { beta: 0.1, referenceTemperature: 300 } }, /heat/],
  ])
    assert.throws(() => new Simulation({ ...opts, ...extra }), err)
  const s = new Simulation({ ...opts, heat: { diffusivity: -2 } })
  assert.throws(() => s.step(), /diffusivity/)
  assert.equal(s.state.time, 0)
})
test('slip walls exert zero tangential drag on uniformly accelerated fluid', () => {
  const mesh = boxMesh({ nx: 4, ny: 6, periodic: ['x'] })
  const sim = new Simulation({
    mesh,
    nu: 0.1,
    dt: 0.1,
    acceleration: [1, 0, 0],
    boundaries: { top: { velocity: 'slip' }, bottom: { velocity: 'slip' } },
  })
  sim.run(10)
  for (const v of sim.state.U[0]) close(v, 1, 1e-9)
})
test('a large pressure datum leaves the projected velocity invariant', () => {
  const opts = {
    mesh: boxMesh({ nx: 8, ny: 8, size: [0.1, 0.1, 0.001] }),
    dt: 0.002,
    nu: 0.01,
    boundaries: { top: { velocity: [1, 0, 0] } },
  }
  const base = new Simulation(opts),
    other = new Simulation({ ...opts, pressureReference: { cell: 0, value: 1e5 } })
  base.run(4)
  const result = other.run(4)
  close(result.last.maxDivergence, 0, 1e-9)
  for (let i = 0; i < base.mesh.nCells; i++) {
    close(other.state.p[i] - 1e5, base.state.p[i], 1e-9)
    for (let d = 0; d < 3; d++) close(other.state.U[d][i], base.state.U[d][i], 1e-10)
  }
})
test('volumetric heating gives the same temperature change across six decades of length', () => {
  for (const length of [1, 0.01, 1e-4, 1e-6]) {
    const mesh = boxMesh({ nx: 4, ny: 5, size: [length, length, length] })
    const sim = new Simulation({ mesh, nu: 0, dt: 0.01, heat: { diffusivity: 0, source: 1 } })
    close(sim.step().meanTemperature, 300.01)
  }
})
test('steady monitoring includes evolving turbulence fields in a still fluid', () => {
  const sim = new Simulation({
    mesh: boxMesh({ nx: 2, ny: 2, periodic: ['x', 'y'] }),
    nu: 0,
    dt: 0.01,
    turbulence: { model: 'kEpsilon', k: 0.02, epsilon: 0.01 },
  })
  const run = sim.run({ steps: 5, steady: { velocity: 1e-6 } })
  assert.equal(run.reason, 'steps')
  assert.ok(run.last.kChange > 0 && run.last.epsilonChange > 0)
})
test('time accumulation lands on the requested end without a rounding-sized extra step', () => {
  const options = { mesh: boxMesh({ nx: 1, ny: 1 }), dt: 0.01, nu: 0.01 }
  const whole = new Simulation(options)
  const { performed, last } = whole.run({ endTime: 10 })
  assert.equal(performed, 1000)
  assert.equal(last.time, 10)
  close(last.dt, 0.01, 1e-14)
  const partial = new Simulation(options)
  partial.run(539)
  const resumed = restart(options, checkpoint(partial))
  assert.equal(resumed.run({ endTime: 10 }).performed, 461)
  assert.deepEqual(resumed.state, whole.state)
})
