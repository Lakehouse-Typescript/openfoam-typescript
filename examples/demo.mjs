// Run `npm run demo` from the repository root.

import { mkdir, writeFile } from 'node:fs/promises'
import { Simulation, exampleCase, writeVTU, checkpoint, restart } from 'openfoam-typescript'

const options = exampleCase('convection', 20)
const sim = new Simulation(options)
const history = []
const { last } = sim.run({ steps: 50, onStep: (report) => history.push(report) })
const saved = checkpoint(sim)
const resumed = restart(options, saved)
await mkdir('build/demo', { recursive: true })
await Promise.all([
  writeFile('build/demo/convection.vtu', writeVTU(sim.mesh, sim.state)),
  writeFile('build/demo/restart.json', saved),
  writeFile('build/demo/history.jsonl', history.map((r) => JSON.stringify(r)).join('\n') + '\n'),
])
console.log('Natural convection at ' + last.time.toFixed(3) + ' s')
console.table(
  [0.1, 0.5, 0.9].map((x) => {
    const p = sim.probe([x, 0.5, 0.025])
    return {
      cell: p.cell,
      x: p.center[0].toFixed(3),
      temperatureK: p.temperature.toFixed(3),
      verticalSpeed: p.velocity[1].toFixed(5),
    }
  }),
)
console.log('Maximum cell divergence', last.maxDivergence.toExponential(3), '1/s')
console.log('Heat imbalance', last.heat.imbalance.toExponential(3), 'K m³/s')
console.log('Resumed at step', resumed.step().step)
console.log('Wrote VTU, history and checkpoint to build/demo')
