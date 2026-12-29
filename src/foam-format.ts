import { check, count, finite, vec, type Vec3 } from './math.js'
import { Mesh, type Patch } from './mesh.js'

export type FoamFiles = Record<string, string>
export const meshNames = ['points', 'faces', 'owner', 'neighbour', 'boundary'] as const
export const header = (name: string, kind: string, location: string) => `FoamFile
{
    version 2.0;
    format ascii;
    class ${kind};
    location "${location}";
    object ${name};
}

`
export const tuple = (v: readonly number[]) => '(' + v.join(' ') + ')'
export function list(values: ArrayLike<unknown>) {
  return values.length + '\n(\n' + Array.from(values).join('\n') + '\n)\n'
}

export class Tokens {
  private readonly words: string[]
  private pos = 0
  constructor(text: string) {
    check(typeof text === 'string', 'expected ASCII OpenFOAM text')
    this.words =
      text.replace(/\/\*[\s\S]*?\*\/|\/\/[^\r\n]*/g, ' ').match(/"[^"]*"|[{}();\[\]]|[^\s{}();\[\]"]+/g) ?? []
    if (this.peek() === 'FoamFile') {
      this.take()
      const h = this.dictionary()
      check(h.format?.[0] === 'ascii', 'only ASCII OpenFOAM files are supported')
    }
  }
  peek() {
    return this.words[this.pos]
  }
  take(expected?: string) {
    const token = this.words[this.pos++]
    check(token !== undefined, 'unexpected end of OpenFOAM file')
    check(
      expected === undefined || token === expected,
      'expected ' + expected + ' at token ' + this.pos + ', got ' + token,
    )
    return token
  }
  number() {
    return parseNumber(this.take())
  }
  size() {
    return count(this.number(), 'list size', 0)
  }
  vector(): Vec3 {
    this.take('(')
    const v: Vec3 = [this.number(), this.number(), this.number()]
    this.take(')')
    return v
  }
  list<T>(read: () => T): T[] {
    const n = this.size()
    this.take('(')
    const values: T[] = []
    for (let i = 0; i < n; i++) values.push(read())
    this.take(')')
    return values
  }
  finish() {
    if (this.peek() === ';') this.take()
    check(this.peek() === undefined, 'unexpected trailing token ' + this.peek())
  }
  entry() {
    const words: string[] = []
    let depth = 0
    for (;;) {
      const token = this.take()
      if (token === ';' && depth === 0) break
      if (token === '{' || token === '(' || token === '[') depth++
      if (token === '}' || token === ')' || token === ']') depth--
      check(depth >= 0, 'missing semicolon')
      words.push(token)
      if (words[0] === '{' && depth === 0) {
        if (this.peek() === ';') this.take()
        break
      }
    }
    return words
  }
  dictionary(braces = true) {
    if (braces) this.take('{')
    const result: Record<string, string[]> = Object.create(null)
    while (this.peek() !== undefined && (!braces || this.peek() !== '}')) {
      const key = this.take()
      check(!key.startsWith('#') && !key.startsWith('$'), 'expand OpenFOAM directives before reading ' + key)
      check(!Object.hasOwn(result, key), 'duplicate entry ' + key)
      result[key] = this.entry()
    }
    if (braces) this.take('}')
    return result
  }
}
export function parseNumber(word: string) {
  check(
    typeof word === 'string' && /^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$/.test(word),
    'expected a number, got ' + word,
  )
  return finite(Number(word), 'number')
}
export function writeFoamMesh(mesh: Mesh): FoamFiles {
  const location = 'constant/polyMesh',
    files: FoamFiles = {}
  function file(name: string, kind: string, body: string) {
    files[location + '/' + name] = header(name, kind, location) + body
  }
  file('points', 'vectorField', list(mesh.points.map(tuple)))
  file('faces', 'faceList', list(mesh.faces.map((v) => v.length + tuple(v))))
  file('owner', 'labelList', list(mesh.owner))
  file('neighbour', 'labelList', list(mesh.neighbour))
  file(
    'boundary',
    'polyBoundaryMesh',
    list(
      mesh.patches.map(
        (p) => `${p.name}
{
    type ${p.type};
${p.neighbourPatch ? '    neighbourPatch ' + p.neighbourPatch + ';\n' : ''}    nFaces ${p.nFaces};
    startFace ${p.startFace};
}`,
      ),
    ),
  )
  return files
}
export function readFoamMesh(files: FoamFiles) {
  function read<T>(name: string, parse: (t: Tokens) => T) {
    const t = new Tokens(files['constant/polyMesh/' + name] ?? files[name])
    const values = t.list(() => parse(t))
    t.finish()
    return values
  }
  const points = read('points', (t) => t.vector())
  const faces = read('faces', (t) => t.list(() => t.size()))
  const owner = read('owner', (t) => t.size())
  const neighbour = read('neighbour', (t) => t.size())
  const patches = read('boundary', (t): Patch => {
    const name = t.take(),
      p = t.dictionary()
    return {
      name,
      type: p.type?.[0] as Patch['type'],
      startFace: parseNumber(p.startFace?.[0]),
      nFaces: parseNumber(p.nFaces?.[0]),
      ...(p.neighbourPatch ? { neighbourPatch: p.neighbourPatch[0] } : {}),
    }
  })
  return new Mesh({ points, faces, owner, neighbour, patches })
}
export type FoamValue = number | Vec3
export interface FoamPatchField<T extends FoamValue> {
  type: string
  value?: T[]
  gradient?: T[]
  inletValue?: T[]
}
export interface FoamField<T extends FoamValue> {
  dimensions: number[]
  values: T[]
  boundaries: Record<string, FoamPatchField<T>>
}
export function readFoamField(text: string, mesh: Mesh, kind: 'scalar'): FoamField<number>
export function readFoamField(text: string, mesh: Mesh, kind: 'vector'): FoamField<Vec3>
export function readFoamField(text: string, mesh: Mesh, kind: 'scalar' | 'vector'): FoamField<FoamValue> {
  const t = new Tokens(text)
  function field(tokens: Tokens, n: number) {
    const value = () => (kind === 'scalar' ? tokens.number() : tokens.vector())
    const format = tokens.take()
    if (format === 'uniform') {
      const v = value()
      return Array.from({ length: n }, () => v)
    }
    check(format === 'nonuniform', 'expected a uniform or nonuniform field')
    if (tokens.peek() === 'List<' + kind + '>' || tokens.peek() === kind + 'Field') tokens.take()
    const values = tokens.list(value)
    check(values.length === n, 'field size does not match mesh')
    return values
  }
  t.take('dimensions')
  t.take('[')
  const dimensions = Array.from({ length: 7 }, () => t.number())
  t.take(']')
  t.take(';')
  t.take('internalField')
  const values = field(t, mesh.nCells)
  t.take(';')
  t.take('boundaryField')
  t.take('{')
  const boundaries: Record<string, FoamPatchField<FoamValue>> = Object.create(null)
  while (t.peek() !== '}') {
    const name = t.take(),
      p = mesh.patch(name),
      entries = t.dictionary()
    check(entries.type?.length === 1 && !boundaries[name], 'invalid patch field ' + name)
    const data: FoamPatchField<FoamValue> = { type: entries.type[0] }
    for (const key of ['value', 'gradient', 'inletValue'] as const) {
      if (!entries[key]) continue
      const local = new Tokens(entries[key].join(' '))
      data[key] = field(local, p.nFaces)
      local.finish()
    }
    boundaries[name] = data
  }
  t.take('}')
  t.finish()
  for (const p of mesh.patches) check(boundaries[p.name], 'missing patch field ' + p.name)
  return { dimensions, values, boundaries }
}
export function fieldText(values: readonly FoamValue[], kind: 'scalar' | 'vector') {
  const words = values.map((v) =>
    typeof v === 'number' ? String(finite(v, 'field')) : tuple(vec(v, 'field')),
  )
  if (words.length && words.every((w) => w === words[0])) return 'uniform ' + words[0]
  return 'nonuniform List<' + kind + '>\n' + list(words).trimEnd()
}
