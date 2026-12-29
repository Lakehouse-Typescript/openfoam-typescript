import { test } from 'node:test'
import assert from 'node:assert/strict'
import { execFileSync } from 'node:child_process'
import { mkdtempSync, rmSync, readFileSync } from 'node:fs'
import { tmpdir } from 'node:os'
import { resolve, join } from 'node:path'
import {
  Simulation,
  exampleCase,
  boxMesh,
  writeFoamMesh,
  readFoamMesh,
  readFoamField,
  writeFoamFields,
  writeFoamCase,
  readFoamCase,
  writeVTU,
} from 'openfoam-typescript'

test('ASCII OpenFOAM exchange covers nonuniform patch velocities and nonuniform initial fields', () => {
  const mesh = boxMesh({ nx: 10, ny: 6 })
  const sim = new Simulation({
    mesh,
    nu: 0.02,
    dt: 0.01,
    initial: { velocity: ([, y]) => [y * (1 - y), 0, 0], pressure: ([x]) => 1 - x },
    boundaries: { left: { velocity: ([, y]) => [y * (1 - y), 0, 0] }, right: { pressure: 0.02 } },
  })
  const files = writeFoamCase(sim, 20)
  files['constant/polyMesh/points'] =
    '// points\n' + files['constant/polyMesh/points'].replace('ascii', '/* text */ ascii')
  const copy = new Simulation(readFoamCase(files))
  assert.deepEqual(sim.state, copy.state)
  assert.deepEqual(sim.run(3), copy.run(3))
  assert.deepEqual(sim.state, copy.state)
})
test('thermal and turbulent snapshots include all transported fields and preserve dimensions', () => {
  const sim = new Simulation(exampleCase('channel', 6))
  sim.run(3)
  const fields = writeFoamFields(sim, '1')
  for (const name of ['p', 'T', 'nut', 'k', 'epsilon']) {
    const f = readFoamField(fields['1/' + name], sim.mesh, 'scalar')
    assert.deepEqual(f.values, Array.from(sim.state[name]))
    assert.equal(f.boundaries.left.type, 'cyclic')
    assert.equal(f.boundaries.front.type, 'empty')
    if (name === 'T') assert.equal(f.boundaries.top.value[0], 280)
  }
  assert.throws(() => writeFoamCase(sim), /icoFoam/)
})
test('malformed, unsupported or inconsistent OpenFOAM data raises a useful error', () => {
  const sim = new Simulation(exampleCase('cavity', 6)),
    files = writeFoamCase(sim)
  const modify = (filename, orig, next) => ({ ...files, [filename]: files[filename].replace(orig, next) })
  assert.throws(() => readFoamCase(modify('0/p', '0 2 -2', '1 -1 -2')), /dimensions/)
  assert.throws(() => readFoamCase(modify('0/U', 'fixedValue', 'codedFixedValue')), /unsupported velocity/)
  assert.throws(() => readFoamCase(modify('system/controlDict', 'deltaT', '#include')), /directives/)
  assert.throws(() => readFoamCase(modify('constant/polyMesh/faces', 'ascii', 'binary')), /ASCII/)
  assert.throws(() => readFoamCase(modify('0/p', 'uniform 0;', 'nonuniform List<scalar> 1(0);')), /size/)
  const meshFiles = writeFoamMesh(sim.mesh)
  meshFiles['constant/polyMesh/neighbour'] += ' garbage'
  assert.throws(() => readFoamMesh(meshFiles), /trailing/)
})
test('VTU polyhedron offsets and fields match cell counts', () => {
  const sim = new Simulation(exampleCase('wake', 8))
  sim.run(2)
  const text = writeVTU(sim.mesh, sim.state)
  const values = (name) =>
    text
      .match(new RegExp('Name="' + name + '"[^>]*>([^<]*)<'))[1]
      .trim()
      .split(/\s+/)
      .map(Number)
  const n = sim.mesh.nCells
  assert.equal(values('connectivity').length, n * 8)
  assert.equal(values('faceoffsets').at(-1), values('faces').length)
  assert.equal(values('U').length, n * 3)
  assert.deepEqual(values('p'), Array.from(sim.state.p))
  assert.ok(values('types').every((t) => t === 42))
})
test('CLI exports, inspects and runs a case, writes frames and resumes from disk', () => {
  const cwd = mkdtempSync(join(tmpdir(), 'foam-cli-'))
  const run = (...args) =>
    JSON.parse(
      execFileSync(process.execPath, [resolve('dist/cli.js'), ...args], {
        cwd,
        encoding: 'utf8',
        stdio: 'pipe',
      }),
    )
  try {
    const output = run('export', 'cavity', '--resolution', '8', '--out', 'case')
    assert.ok(output.files.includes('0/U'))
    assert.equal(run('inspect', 'case').cells, 64)
    const r = run(
      'run',
      'case',
      '--steps',
      '4',
      '--checkpoint',
      'step.json',
      '--vtu',
      'out/flow.vtu',
      '--every',
      '2',
      '--history',
      'history.jsonl',
    )
    assert.equal(r.last.step, 4)
    assert.match(readFileSync(join(cwd, 'out/flow-0000002.vtu'), 'utf8'), /UnstructuredGrid/)
    assert.equal(readFileSync(join(cwd, 'history.jsonl'), 'utf8').trim().split('\n').length, 4)
    const next = run('run', 'case', '--steps', '2', '--restart', 'step.json', '--probe', '0.5,0.5,0')
    assert.equal(next.last.step, 6)
    assert.equal(next.probe.velocity.length, 3)
    assert.throws(() => run('export', 'cavity', '--out', 'case'), /new directory/)
    assert.throws(() => run('run', 'case', '--steps', 'nan'), /integer/)
  } finally {
    rmSync(cwd, { recursive: true, force: true })
  }
})
test('laplacianFoam exchange keeps the conduction solution and rejects coupled flow', () => {
  const sim = new Simulation({
    mesh: boxMesh({ nx: 8, ny: 4 }),
    nu: 0,
    dt: 0.02,
    heat: { diffusivity: 0.015 },
    boundaries: { left: { temperature: 330 }, right: { temperature: 270 } },
  })
  const files = writeFoamCase(sim, 8)
  assert.match(files['system/controlDict'], /laplacianFoam/)
  const copy = new Simulation(readFoamCase(files))
  sim.run(8)
  copy.run(8)
  assert.deepEqual(copy.state, sim.state)
  assert.throws(() => writeFoamCase(new Simulation(exampleCase('wake', 6))), /stationary/)
})
