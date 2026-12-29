import { execFileSync } from 'node:child_process'
import { mkdtempSync, readFileSync, writeFileSync, mkdirSync, rmSync } from 'node:fs'
import { tmpdir } from 'node:os'
import { join, dirname } from 'node:path'
import assert from 'node:assert/strict'
import { Simulation, boxMesh, writeFoamCase, readFoamCase, readFoamField } from 'openfoam-typescript'

function compare(name, options, steps) {
  const sim = new Simulation(options)
  const files = writeFoamCase(sim, steps)
  const dir = mkdtempSync(join(tmpdir(), 'foam-ts-'))
  try {
    for (const [path, text] of Object.entries(files)) {
      mkdirSync(join(dir, dirname(path)), { recursive: true })
      writeFileSync(join(dir, path), text)
    }
    const run = (cmd) => execFileSync(cmd, ['-case', dir], { encoding: 'utf8', timeout: 90000 })
    assert.match(run('checkMesh'), /Mesh OK/)
    const result = run(options.heat ? 'laplacianFoam' : 'icoFoam')
    const last = Array.from(result.matchAll(/^Time = (\S+)/gm)).at(-1)?.[1]
    assert.ok(last)
    const { mesh } = sim
    if (options.heat) {
      const T = readFoamField(readFileSync(join(dir, last, 'T'), 'utf8'), mesh, 'scalar').values
      const reloaded = new Simulation(readFoamCase(files))
      reloaded.run(steps)
      sim.run(steps)
      assert.deepEqual(reloaded.state.T, sim.state.T)
      const maxError = Math.max(...T.map((v, i) => Math.abs(v - sim.state.T[i])))
      console.log({ name, cells: mesh.nCells, time: last, maxTemperatureError: maxError })
      assert.ok(maxError < 1e-7)
      return
    }
    const U = readFoamField(readFileSync(join(dir, last, 'U'), 'utf8'), mesh, 'vector').values
    const p = readFoamField(readFileSync(join(dir, last, 'p'), 'utf8'), mesh, 'scalar').values
    const reloaded = new Simulation(readFoamCase(files))
    reloaded.run(steps)
    const report = sim.run(steps).last
    assert.deepEqual(reloaded.state, sim.state)
    let E = 0,
      P = 0,
      V = 0,
      Q = 0
    for (let i = 0; i < mesh.nCells; i++) {
      for (let d = 0; d < 3; d++) {
        E += (U[i][d] - sim.state.U[d][i]) ** 2
        V += U[i][d] ** 2
      }
      P += (p[i] - sim.state.p[i]) ** 2
      Q += p[i] ** 2
    }
    console.log({
      name,
      cells: mesh.nCells,
      time: last,
      velocityRelativeL2: Math.sqrt(E / V),
      pressureRelativeL2: Math.sqrt(P / Q),
      maxDivergence: report.maxDivergence,
    })
    assert.ok(Math.sqrt(E / V) < 1e-5)
    assert.ok(Math.sqrt(P / Q) < 1e-5)
  } finally {
    rmSync(dir, { recursive: true, force: true })
  }
}
compare(
  'cavity',
  {
    mesh: boxMesh({ nx: 16, ny: 16, size: [0.1, 0.1, 0.005] }),
    dt: 0.001,
    nu: 0.01,
    boundaries: { top: { velocity: [1, 0, 0] } },
    scheme: 'linear',
  },
  20,
)
compare(
  'duct',
  {
    mesh: boxMesh({ nx: 12, ny: 6, nz: 4, size: [2, 1, 0.75] }),
    dt: 0.01,
    nu: 0.05,
    initial: { velocity: [1, 0, 0] },
    boundaries: { left: { velocity: [1, 0, 0] }, right: { pressure: 0 } },
  },
  10,
)
compare(
  'conduction',
  {
    mesh: boxMesh({ nx: 16, ny: 8, size: [2, 1, 0.1] }),
    dt: 0.02,
    nu: 0,
    initial: { temperature: 300 },
    heat: { diffusivity: 0.05 },
    boundaries: { left: { temperature: 340 }, right: { temperature: 290 } },
  },
  15,
)

// Exercise the reverse path with native patch metadata, ordering and grading.
function nativeGrid() {
  const dir = mkdtempSync(join(tmpdir(), 'foam-native-grid-'))
  try {
    const files = writeFoamCase(
      new Simulation({
        mesh: boxMesh({ nx: 8, ny: 6, size: [2, 1, 0.1] }),
        dt: 0.01,
        nu: 0.02,
        boundaries: { top: { velocity: [1, 0, 0] } },
      }),
      4,
    )
    files['system/blockMeshDict'] = `FoamFile
{
 version 2.0;
 format ascii;
 class dictionary;
 object blockMeshDict;
}
scale 1;
vertices
(
 (0 0 0) (2 0 0) (2.2 1 0) (0.2 1 0)
 (0 0 0.1) (2 0 0.1) (2.2 1 0.1) (0.2 1 0.1)
);
blocks (hex (0 1 2 3 4 5 6 7) (8 6 1) simpleGrading (1.5 0.8 1));
edges ();
boundary
(
 left {type wall; faces ((0 4 7 3));}
 right {type wall; faces ((1 2 6 5));}
 bottom {type wall; faces ((0 1 5 4));}
 top {type wall; faces ((3 7 6 2));}
 front {type empty; faces ((0 3 2 1));}
 back {type empty; faces ((4 5 6 7));}
);
mergePatchPairs ();
`
    for (const [path, text] of Object.entries(files)) {
      if (path.startsWith('constant/polyMesh/')) continue
      mkdirSync(join(dir, dirname(path)), { recursive: true })
      writeFileSync(join(dir, path), text)
    }
    execFileSync('blockMesh', ['-case', dir], { encoding: 'utf8', timeout: 90000 })
    for (const name of Object.keys(files))
      if (name.startsWith('constant/polyMesh/')) files[name] = readFileSync(join(dir, name), 'utf8')
    const options = readFoamCase(files)
    const sim = new Simulation({ ...options, nonOrthogonalCorrectors: 2 })
    const { mesh } = sim
    assert.equal(mesh.nCells, 48)
    assert.ok(Math.abs(mesh.volume - 0.2) < 1e-10 && mesh.maxNonOrthogonality > 10)
    const { last } = sim.run(4)
    assert.ok(last.maxSpeed > 0 && last.maxDivergence < 1e-8)
    console.log({
      name: 'blockMesh',
      cells: mesh.nCells,
      angle: mesh.maxNonOrthogonality,
      maxDivergence: last.maxDivergence,
    })
  } finally {
    rmSync(dir, { recursive: true, force: true })
  }
}
nativeGrid()
