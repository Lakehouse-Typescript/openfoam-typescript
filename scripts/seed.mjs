import { Simulation, exampleCase } from 'openfoam-typescript'
import { mkdir, writeFile } from 'node:fs/promises'
const n = 28,
  sim = new Simulation(exampleCase('wake', n)),
  history = []
const { last } = sim.run({
  steps: 290,
  onStep: (r) => history.push([r.time, r.kineticEnergy, r.maxDivergence]),
})
const { step, time, U, p, T, phi } = sim.state
const initial = {
  step,
  time,
  timeCorrection: sim.state.timeCorrection,
  velocity: U.map((x) => Array.from(x)),
  pressure: Array.from(p),
  temperature: Array.from(T),
  flux: Array.from(phi),
}
await mkdir('build', { recursive: true })
await writeFile('build/wake.json', JSON.stringify({ n, initial, history, last }))
console.log('Heated wake', sim.mesh.nCells, 'cells at', time.toFixed(3), 's', last.maxDivergence, '1/s')
