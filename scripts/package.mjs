import { execFileSync } from 'node:child_process'
import { mkdtempSync, writeFileSync, rmSync, copyFileSync } from 'node:fs'
import { tmpdir } from 'node:os'
import { join, resolve } from 'node:path'
import assert from 'node:assert/strict'
import { build } from 'esbuild'

const cwd = mkdtempSync(join(tmpdir(), 'foam-ts-consumer-'))
const run = (bin, ...args) => execFileSync(bin, args, { cwd, encoding: 'utf8', timeout: 120000 })
try {
  const [pack] = JSON.parse(
    execFileSync('npm', ['pack', '--silent', '--json', '--pack-destination', cwd], { encoding: 'utf8' }),
  )
  const files = new Set(pack.files.map((item) => item.path))
  for (const name of [
    'dist/index.js',
    'dist/index.d.ts',
    'dist/cli.js',
    'README.md',
    'GUIDE.md',
    'FEATURES.md',
    'NOTICE',
    'LICENSE',
    'examples/channel.ts',
    'examples/demo.mjs',
  ])
    assert.ok(files.has(name), name)
  for (const name of files)
    assert.match(name, /^(dist|examples)\/|^(package.json|LICENSE|NOTICE|README.md|GUIDE.md|FEATURES.md)$/)
  writeFileSync(join(cwd, 'package.json'), JSON.stringify({ private: true, type: 'module' }))
  run('npm', 'install', '--offline', '--no-fund', '--no-audit', '--ignore-scripts', join(cwd, pack.filename))
  copyFileSync('examples/channel.ts', join(cwd, 'consumer.ts'))
  run(
    resolve('node_modules/.bin/tsc'),
    '--strict',
    '--module',
    'nodenext',
    '--target',
    'es2022',
    'consumer.ts',
  )
  assert.match(run(process.execPath, 'consumer.js'), /Heated channel 20/)
  const bin = join(cwd, 'node_modules/.bin/foam-ts')
  assert.match(run(bin, 'examples'), /convection/)
  const stats = JSON.parse(
    run(
      bin,
      'run',
      'node_modules/openfoam-typescript/examples/heated-channel.json',
      '--steps',
      '3',
      '--vtu',
      'thermal.vtu',
    ),
  )
  assert.equal(stats.last.step, 3)
  assert.ok(stats.last.maxDivergence < 1e-8)
  assert.match(
    run(process.execPath, 'node_modules/openfoam-typescript/examples/demo.mjs'),
    /Resumed at step 51/,
  )
  const bundle = await build({
    absWorkingDir: cwd,
    entryPoints: ['openfoam-typescript'],
    bundle: true,
    write: false,
    platform: 'browser',
    format: 'esm',
  })
  console.log(
    'Verified',
    pack.filename,
    pack.size,
    'bytes, standalone consumer, declarations, CLI, demo and browser bundle',
    bundle.outputFiles[0].contents.length,
    'bytes.',
  )
} finally {
  rmSync(cwd, { recursive: true, force: true })
}
