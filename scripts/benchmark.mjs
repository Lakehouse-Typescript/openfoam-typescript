import { Simulation, exampleCase } from 'openfoam-typescript'
const results = []
for (const n of [16, 32, 48]) {
  const options = exampleCase('cavity', n)
  for (const pressurePreconditioner of ['jacobi', 'dic']) {
    const sim = new Simulation({ ...options, pressurePreconditioner })
    sim.run(5)
    const t = performance.now()
    let iterations = 0
    const steps = 15
    const { last } = sim.run({ steps, onStep: (r) => (iterations += r.linear['p.0.0'].iterations) })
    const ms = (performance.now() - t) / steps
    results.push({
      cells: sim.mesh.nCells,
      pressurePreconditioner,
      iterations: Math.round(iterations / steps),
      msPerStep: ms.toFixed(2),
      cellsPerSecond: Math.round((sim.mesh.nCells * 1000) / ms),
      maxDivergence: last.maxDivergence.toExponential(2),
    })
  }
}
console.table(results)
