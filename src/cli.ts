#!/usr/bin/env node
import { createRequire } from 'node:module'
import { parseArgs } from 'node:util'
import { readFileSync, writeFileSync, mkdirSync, statSync, existsSync } from 'node:fs'
import { dirname, join, resolve } from 'node:path'
import { Simulation } from './simulation.js'
import { caseNames, createCase, exampleCase, type CaseName } from './cases.js'
import { checkpoint, restart, writeVTU } from './output.js'
import { readFoamCase, writeFoamCase } from './foam-case.js'
import { meshNames, type FoamFiles } from './foam-format.js'
import { check, count, positive } from './math.js'

const usage = `foam-ts | finite-volume simulation

Usage:
  foam-ts examples
  foam-ts inspect CASE [--resolution N] [--time TIME]
  foam-ts run CASE [--steps N] [--end SECONDS] [--dt SECONDS] [--resolution N]
                   [--time TIME] [--restart FILE] [--checkpoint FILE] [--vtu FILE]
                   [--history FILE] [--every N] [--probe X,Y,Z]
  foam-ts export CASE --out DIRECTORY [--steps N] [--resolution N]

Options:
  -h, --help  Show this help
  --version   Print the installed version

Example:
  foam-ts inspect wake --resolution 24

CASE accepts an example name, a JSON configuration or an ASCII OpenFOAM directory.
The default run advances 20 steps. --every writes numbered VTU frames alongside --vtu.
Export creates a new icoFoam flow or laplacianFoam conduction directory.`

function loadCase(path: string, resolution?: string, time = '0') {
  if (caseNames.includes(path as CaseName))
    return exampleCase(
      path as CaseName,
      resolution === undefined ? (path === 'duct' ? 8 : 20) : count(Number(resolution), 'resolution', 4),
    )
  check(!resolution, '--resolution applies to built-in examples')
  if (!statSync(path).isDirectory()) return createCase(JSON.parse(readFileSync(path, 'utf8')))
  check(/^[+.\deE-]+$/.test(time) && Number.isFinite(Number(time)), 'invalid time directory')
  const files: FoamFiles = {}
  for (const name of [
    ...meshNames.map((x) => 'constant/polyMesh/' + x),
    'system/controlDict',
    'system/fvSchemes',
    'system/fvSolution',
    'constant/transportProperties',
    'constant/physicalProperties',
    'constant/momentumTransport',
    'constant/turbulenceProperties',
    time + '/U',
    time + '/p',
    time + '/T',
  ]) {
    const file = join(path, name)
    if (existsSync(file)) files[name] = readFileSync(file, 'utf8')
  }
  return readFoamCase(files, time)
}
function save(path: string, body: string) {
  mkdirSync(dirname(path), { recursive: true })
  writeFileSync(path, body)
}
function main() {
  if (process.argv.length === 3 && process.argv[2] === '--version') {
    const { version } = createRequire(import.meta.url)('../package.json') as { version: string }
    console.log(version)
    return
  }
  const { positionals, values: v } = parseArgs({
    allowPositionals: true,
    options: {
      help: { type: 'boolean', short: 'h' },
      steps: { type: 'string' },
      resolution: { type: 'string' },
      time: { type: 'string' },
      end: { type: 'string' },
      dt: { type: 'string' },
      probe: { type: 'string' },
      checkpoint: { type: 'string' },
      restart: { type: 'string' },
      history: { type: 'string' },
      vtu: { type: 'string' },
      every: { type: 'string' },
      out: { type: 'string' },
    },
  })
  const [cmd, path] = positionals
  if (!cmd || v.help) {
    console.log(usage)
    return
  }
  if (cmd === 'examples') {
    console.log(caseNames.join('\n'))
    return
  }
  check(
    ['run', 'inspect', 'export'].includes(cmd) && path && positionals.length === 2,
    'expected a command and one case. See foam-ts --help',
  )
  const options = loadCase(path, v.resolution, v.time)
  if (v.dt !== undefined) options.dt = positive(Number(v.dt), 'dt')
  const { mesh } = options
  const sim = v.restart ? restart(options, readFileSync(v.restart, 'utf8')) : new Simulation(options)
  const print = (data: unknown) => console.log(JSON.stringify(data, null, 2))
  if (cmd === 'inspect') {
    print({
      cells: mesh.nCells,
      faces: mesh.nFaces,
      points: mesh.points.length,
      volume: mesh.volume,
      regions: mesh.references.length,
      maxNonOrthogonality: mesh.maxNonOrthogonality,
      patches: mesh.patches,
      nu: options.nu,
      dt: options.dt,
      turbulence: options.turbulence?.model ?? 'laminar',
      heat: !!options.heat,
      initial: sim.diagnostics(),
    })
    return
  }
  const steps =
    v.steps === undefined && v.end !== undefined ? undefined : count(Number(v.steps ?? 20), 'steps')
  if (cmd === 'export') {
    check(v.out && !existsSync(v.out), 'choose a new directory with --out')
    const files = writeFoamCase(sim, steps)
    mkdirSync(v.out, { recursive: true })
    for (const [name, text] of Object.entries(files)) save(join(v.out, name), text)
    print({ directory: resolve(v.out), files: Object.keys(files) })
    return
  }
  check(v.out === undefined, 'use --vtu, --history or --checkpoint for run output')
  const every = v.every === undefined ? undefined : count(Number(v.every), 'every')
  check(every === undefined || v.vtu?.endsWith('.vtu'), '--every requires --vtu FILE.vtu')
  const probe = v.probe?.split(',').map(Number)
  if (probe) check(probe.length === 3 && probe.every(Number.isFinite), 'expected --probe X,Y,Z')
  const history: string[] = []
  const run = sim.run({
    ...(steps === undefined ? {} : { steps }),
    ...(v.end === undefined ? {} : { endTime: Number(v.end) }),
    onStep(report, state) {
      if (v.history) history.push(JSON.stringify(report))
      if (every && state.step % every === 0)
        save(v.vtu!.slice(0, -4) + '-' + String(state.step).padStart(7, '0') + '.vtu', writeVTU(mesh, state))
    },
  })
  if (v.vtu) save(v.vtu, writeVTU(mesh, sim.state))
  if (v.history) save(v.history, history.join('\n') + '\n')
  if (v.checkpoint) save(v.checkpoint, checkpoint(sim))
  print({
    case: path,
    cells: mesh.nCells,
    ...run,
    ...(probe ? { probe: sim.probe([probe[0], probe[1], probe[2]]) } : {}),
  })
}
try {
  main()
} catch (e) {
  console.error('foam-ts: ' + (e instanceof Error ? e.message : String(e)))
  if (e instanceof Error && 'code' in e && e.code === 'ERR_PARSE_ARGS_UNKNOWN_OPTION') {
    console.error('Run foam-ts --help for usage.')
  }
  process.exitCode = 1
}
