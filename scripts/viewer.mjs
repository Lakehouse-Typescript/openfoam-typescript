import { build } from 'esbuild'
import { readFile, writeFile, mkdir, stat, readdir } from 'node:fs/promises'
import { resolve } from 'node:path'
const read = (path) => readFile(path, 'utf8')
const mtime = async (path) => (await stat(path).catch(() => null))?.mtimeMs ?? 0
const sources = ['scripts/seed.mjs', ...(await readdir('src')).map((name) => 'src/' + name)]
if ((await mtime('build/wake.json')) < Math.max(...(await Promise.all(sources.map(mtime)))))
  await import('./seed.mjs')
async function bundle(name) {
  const r = await build({
    entryPoints: ['viewer/' + name + '.js'],
    bundle: true,
    platform: 'browser',
    target: 'es2022',
    format: 'iife',
    minify: true,
    write: false,
    charset: 'ascii',
  })
  return r.outputFiles[0].text
}
const [app, worker, html, css, seed] = await Promise.all([
  bundle('app'),
  bundle('worker'),
  read('viewer/index.html'),
  read('viewer/style.css'),
  read('build/wake.json'),
])
const output = html
  .replace('/*STYLE*/', () => css)
  .replace('__DATA__', () => seed)
  .replace('/*APP*/', () =>
    app
      .replace('__WORKER__', () => Buffer.from(worker).toString('base64'))
      .replace(/<\/script/gi, '<\\/script'),
  )
await mkdir('build', { recursive: true })
await writeFile('build/viewer.html', output)
console.log('Open ' + resolve('build/viewer.html'))
