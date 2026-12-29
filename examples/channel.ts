import { Simulation, boxMesh, writeVTU, type SimulationOptions, type StepReport } from 'openfoam-typescript'

const options: SimulationOptions = {
  mesh: boxMesh({ nx: 24, ny: 12, size: [2, 1, 0.1] }),
  dt: 0.02,
  nu: 0.02,
  maxCourant: 0.5,
  initial: { temperature: 290, velocity: ([, y]) => [4 * y * (1 - y), 0, 0] },
  boundaries: {
    left: { velocity: ([, y]) => [4 * y * (1 - y), 0, 0], temperature: 290 },
    right: { pressure: 0, temperature: { inletValue: 290 } },
    top: { temperature: 330 },
    bottom: { temperature: 330 },
  },
  heat: { diffusivity: 0.01 },
  turbulence: { model: 'smagorinsky', Cs: 0.15 },
}

const sim = new Simulation(options)
const trace: StepReport[] = []
sim.run({ steps: 20, onStep: (report) => trace.push(report) })
console.log('Heated channel', sim.state.step, trace.at(-1)?.maxDivergence)
export const snapshot = writeVTU(sim.mesh, sim.state)
