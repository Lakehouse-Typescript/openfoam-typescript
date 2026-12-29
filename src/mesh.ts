import {
  add,
  sub,
  mul,
  dot,
  cross,
  norm,
  axes,
  check,
  count,
  positive,
  vec,
  zero,
  type Vec3,
} from './math.js'

export interface Patch {
  name: string
  type: 'wall' | 'patch' | 'empty' | 'symmetry' | 'symmetryPlane' | 'cyclic'
  startFace: number
  nFaces: number
  neighbourPatch?: string
}
export interface PolyMesh {
  points: readonly Vec3[]
  faces: readonly (readonly number[])[]
  owner: ArrayLike<number>
  /** Internal faces come first. Boundary faces are described by contiguous patches. */
  neighbour: ArrayLike<number>
  patches: readonly Patch[]
}
function centroid(points: readonly Vec3[]): Vec3 {
  let sum = zero
  for (const p of points) sum = add(sum, p)
  return mul(sum, 1 / points.length)
}
function polygon(points: readonly Vec3[], f: number) {
  const c = centroid(points)
  let area = zero
  const triangles = points.map((p, i) => {
    const q = points[(i + 1) % points.length]
    const a = mul(cross(sub(p, c), sub(q, c)), 0.5)
    area = add(area, a)
    return { a, center: mul(add(add(c, p), q), 1 / 3) }
  })
  const magnitude = positive(norm(area), 'face ' + f + ' area')
  let center = zero
  for (const t of triangles) center = add(center, mul(t.center, dot(t.a, area) / (magnitude * magnitude)))
  return { center, area, magnitude }
}

export class Mesh {
  readonly points: readonly Vec3[]
  readonly faces: readonly (readonly number[])[]
  readonly owner: Int32Array
  readonly neighbour: Int32Array
  readonly patches: readonly Patch[]
  readonly nCells: number
  readonly nFaces: number
  readonly nInternal: number
  readonly faceCenters: Vec3[] = []
  readonly areaVectors: Vec3[] = []
  readonly areas: Float64Array
  readonly centers: Vec3[] = []
  readonly volumes: Float64Array
  readonly cellFaces: number[][]
  readonly patchIndex: Int32Array
  /** Neighbour cell, -1 for a physical boundary, -2 for the second face of a cyclic pair. */
  readonly other: Int32Array
  readonly pair: Int32Array
  readonly delta: Vec3[] = []
  readonly distance: Float64Array
  readonly weight: Float64Array
  readonly correction: Vec3[] = []
  readonly component: Int32Array
  readonly references: number[] = []
  readonly maxNonOrthogonality: number
  readonly volume: number
  constructor(input: PolyMesh) {
    const { points, faces, owner, neighbour, patches } = input
    this.points = points.map((p) => [...vec(p, 'point')] as Vec3)
    this.faces = faces.map((face) => Array.from(face))
    this.nFaces = count(faces.length, 'faces')
    this.nInternal = neighbour.length
    check(owner.length === this.nFaces && this.nInternal <= this.nFaces, 'invalid owner or neighbour count')
    this.owner = Int32Array.from(owner)
    this.neighbour = Int32Array.from(neighbour)
    let last = -1
    this.areas = new Float64Array(this.nFaces)
    const used = new Set<number>()
    for (let f = 0; f < this.nFaces; f++) {
      const face = this.faces[f]
      check(face.length >= 3 && new Set(face).size === face.length, 'invalid polygon at face ' + f)
      for (const p of face) {
        check(Number.isInteger(p) && p >= 0 && p < points.length, 'invalid point at face ' + f)
        used.add(p)
      }
      const a = owner[f],
        b = f < this.nInternal ? neighbour[f] : -1
      check(
        a >= 0 &&
          a === this.owner[f] &&
          ((b === -1 && f >= this.nInternal) || (b > a && b === this.neighbour[f])),
        'invalid owner/neighbour at face ' + f,
      )
      last = Math.max(last, a, b)
      const { center, area, magnitude } = polygon(
        face.map((i) => this.points[i]),
        f,
      )
      this.faceCenters.push(center)
      this.areaVectors.push(area)
      this.areas[f] = magnitude
    }
    check(used.size === points.length, 'mesh has unused points')
    this.nCells = last + 1
    check(this.nCells <= this.nFaces / 2, 'invalid cell numbering')
    this.volumes = new Float64Array(this.nCells)
    this.cellFaces = Array.from({ length: this.nCells }, () => [])
    for (let f = 0; f < this.nFaces; f++) {
      this.cellFaces[this.owner[f]].push(f)
      if (f < this.nInternal) this.cellFaces[this.neighbour[f]].push(f)
    }
    let volume = 0
    for (let i = 0; i < this.nCells; i++) {
      const list = this.cellFaces[i]
      check(list.length >= 4, 'cell ' + i + ' needs at least four faces')
      const ref = centroid(list.map((f) => this.faceCenters[f]))
      const edges = new Map<number, number>()
      let closure = zero,
        totalArea = 0,
        moment = zero,
        vol = 0
      for (const f of list) {
        const sign = this.owner[f] === i ? 1 : -1
        closure = add(closure, mul(this.areaVectors[f], sign))
        totalArea += this.areas[f]
        const face = this.faces[f],
          c = sub(this.faceCenters[f], ref)
        for (let j = 0; j < face.length; j++) {
          const a = face[j],
            b = face[(j + 1) % face.length]
          const key = Math.min(a, b) * points.length + Math.max(a, b)
          const direction = sign * (a < b ? 1 : -1)
          const previous = edges.get(key)
          check(
            previous === undefined || previous === -direction,
            'invalid edge orientation or multiplicity in cell ' + i,
          )
          edges.set(key, previous === undefined ? direction : 0)
          // Signed tetrahedra around a local origin keep thin, translated cells accurate.
          const p = sub(this.points[a], ref),
            q = sub(this.points[b], ref)
          const dv = (sign * dot(c, cross(p, q))) / 6
          vol += dv
          moment = add(moment, mul(add(add(c, p), q), dv / 4))
        }
      }
      check(
        norm(closure) <= totalArea * 1e-10 && Array.from(edges.values()).every((x) => x === 0),
        'open cell ' + i,
      )
      this.volumes[i] = positive(vol, 'cell ' + i + ' volume')
      volume += vol
      this.centers.push(add(ref, mul(moment, 1 / vol)))
    }
    this.volume = volume
    this.patchIndex = new Int32Array(this.nFaces).fill(-1)
    this.patches = patches
      .map((p) => ({ ...p }))
      .sort((a, b) => a.startFace - b.startFace || a.nFaces - b.nFaces)
    let next = this.nInternal
    const names = new Set<string>()
    for (const [i, p] of this.patches.entries()) {
      check(/^[A-Za-z0-9_.:+-]+$/.test(p.name) && !names.has(p.name), 'invalid or duplicate patch ' + p.name)
      check(
        ['wall', 'patch', 'empty', 'symmetry', 'symmetryPlane', 'cyclic'].includes(p.type),
        'unsupported patch type ' + p.type,
      )
      names.add(p.name)
      check(p.startFace === next, 'patches must cover consecutive boundary faces')
      next += count(p.nFaces, 'nFaces', 0)
      this.patchIndex.fill(i, p.startFace, next)
    }
    check(next === this.nFaces, 'patches must cover every boundary face')
    this.other = new Int32Array(this.nFaces).fill(-1)
    this.other.set(this.neighbour)
    this.pair = new Int32Array(this.nFaces).fill(-1)
    for (const p of this.patches) {
      if (p.type !== 'cyclic') continue
      const q = this.patches.find((q) => q.name === p.neighbourPatch)
      check(
        q && q !== p && q.type === 'cyclic' && q.neighbourPatch === p.name && q.nFaces === p.nFaces,
        'invalid cyclic pair ' + p.name,
      )
      if (q.startFace < p.startFace || !p.nFaces) continue
      const shift = sub(this.faceCenters[p.startFace], this.faceCenters[q.startFace])
      for (let j = 0; j < p.nFaces; j++) {
        const f = p.startFace + j,
          g = q.startFace + j
        check(
          norm(add(this.areaVectors[f], this.areaVectors[g])) <= 1e-8 * this.areas[f] &&
            norm(sub(sub(this.faceCenters[f], this.faceCenters[g]), shift)) <=
              1e-8 * Math.sqrt(this.areas[f]),
          'cyclic faces must match by translation and order',
        )
        this.pair[f] = g
        this.pair[g] = f
        this.other[f] = this.owner[g]
        this.other[g] = -2
      }
    }
    this.distance = new Float64Array(this.nFaces)
    this.weight = new Float64Array(this.nFaces)
    let angle = 0
    for (let f = 0; f < this.nFaces; f++) {
      const a = this.owner[f],
        b = this.other[f],
        s = this.areaVectors[f]
      const left = sub(this.faceCenters[f], this.centers[a])
      const right =
        b < 0 ? zero : sub(this.centers[b], this.faceCenters[this.pair[f] >= 0 ? this.pair[f] : f])
      const delta = add(left, right)
      const ds = positive(dot(delta, s) / this.areas[f], 'normal distance at face ' + f)
      const w = dot(left, s) / (ds * this.areas[f])
      check(w > 0 && (b < 0 || w < 1), 'face ' + f + ' must lie between adjacent centers')
      this.delta.push(delta)
      this.distance[f] = ds
      this.weight[f] = w
      this.correction.push(sub(s, mul(delta, this.areas[f] / ds)))
      angle = Math.max(angle, (Math.acos(Math.min(1, ds / norm(delta))) * 180) / Math.PI)
    }
    this.maxNonOrthogonality = angle
    // Closed fluid regions each need their own independent pressure gauge.
    this.component = new Int32Array(this.nCells).fill(-1)
    for (let i = 0; i < this.nCells; i++) {
      if (this.component[i] !== -1) continue
      const id = this.references.push(i) - 1
      this.component[i] = id
      const stack = [i]
      while (stack.length) {
        const a = stack.pop()!
        for (const f of this.cellFaces[a]) {
          const b =
            this.pair[f] >= 0 ? this.owner[this.pair[f]] : this.owner[f] === a ? this.other[f] : this.owner[f]
          if (b >= 0 && this.component[b] === -1) {
            this.component[b] = id
            stack.push(b)
          }
        }
      }
    }
  }
  patch(name: string) {
    const p = this.patches.find((p) => p.name === name)
    check(p, 'unknown patch ' + name)
    return p
  }
  nearest(point: Vec3) {
    vec(point, 'probe')
    let best = Infinity,
      cell = 0
    for (let i = 0; i < this.nCells; i++) {
      const d = sub(point, this.centers[i]),
        r = dot(d, d)
      if (r < best) {
        best = r
        cell = i
      }
    }
    return cell
  }
}

export interface BoxOptions {
  nx: number
  ny: number
  /** Omit nz for one layer with empty front and back patches. */
  nz?: number
  size?: Vec3
  origin?: Vec3
  periodic?: readonly ('x' | 'y' | 'z')[]
  /** Transform vertices, e.g. to stretch or shear the mesh. */
  map?: (point: Vec3) => Vec3
  /** Keep selected cells. New interior walls form the obstacle patch. */
  keep?: (center: Vec3, i: number, j: number, k: number) => boolean
}
export function boxMesh(options: BoxOptions): Mesh {
  const {
    nx,
    ny,
    nz = 1,
    size = [1, 1, 1],
    origin = zero,
    periodic = [],
    map = (p: Vec3) => p,
    keep,
  } = options
  const dims = [nx, ny, nz]
  vec(origin, 'origin')
  vec(size, 'size')
  for (const a of axes) {
    count(dims[a], 'cell count')
    positive(size[a], 'domain length')
  }
  check(
    periodic.every((x) => ['x', 'y', 'z'].includes(x)) &&
      !(options.nz === undefined && periodic.includes('z')),
    'invalid periodic axis',
  )
  const coords = (i: number, j: number, k: number): Vec3 =>
    map([origin[0] + (i * size[0]) / nx, origin[1] + (j * size[1]) / ny, origin[2] + (k * size[2]) / nz])
  const points: Vec3[] = [],
    ids = new Map<number, number>()
  function vertex(i: number, j: number, k: number) {
    const key = i + (nx + 1) * (j + (ny + 1) * k)
    let id = ids.get(key)
    if (id === undefined) {
      id = points.push(coords(i, j, k)) - 1
      ids.set(key, id)
    }
    return id
  }
  const cells = new Int32Array(nx * ny * nz).fill(-1)
  let n = 0
  for (let k = 0; k < nz; k++)
    for (let j = 0; j < ny; j++)
      for (let i = 0; i < nx; i++)
        if (!keep || keep(coords(i + 0.5, j + 0.5, k + 0.5), i, j, k)) cells[i + nx * (j + ny * k)] = n++
  check(n > 0, 'mesh needs at least one fluid cell')
  const faces: number[][] = [],
    owner: number[] = [],
    neighbour: number[] = [],
    patches: Patch[] = []
  const names = ['left', 'right', 'bottom', 'top', 'front', 'back', 'obstacle']
  const groups = names.map(() => [] as { face: number[]; cell: number }[])
  const offsets = [-1, 1, -nx, nx, -nx * ny, nx * ny]
  for (let k = 0; k < nz; k++)
    for (let j = 0; j < ny; j++)
      for (let i = 0; i < nx; i++) {
        const key = i + nx * (j + ny * k),
          a = cells[key]
        if (a < 0) continue
        const v = [
          vertex(i, j, k),
          vertex(i + 1, j, k),
          vertex(i + 1, j + 1, k),
          vertex(i, j + 1, k),
          vertex(i, j, k + 1),
          vertex(i + 1, j, k + 1),
          vertex(i + 1, j + 1, k + 1),
          vertex(i, j + 1, k + 1),
        ]
        const sides = [
          [0, 4, 7, 3],
          [1, 2, 6, 5],
          [0, 1, 5, 4],
          [3, 7, 6, 2],
          [0, 3, 2, 1],
          [4, 5, 6, 7],
        ]
        const outer = [i === 0, i === nx - 1, j === 0, j === ny - 1, k === 0, k === nz - 1]
        for (let side = 0; side < 6; side++) {
          const b = outer[side] ? -1 : cells[key + offsets[side]]
          if (b >= 0 && b < a) continue
          const face = sides[side].map((id) => v[id])
          if (b < 0) groups[outer[side] ? side : 6].push({ face, cell: a })
          else {
            faces.push(face)
            owner.push(a)
            neighbour.push(b)
          }
        }
      }
  for (const [i, group] of groups.entries()) {
    if (!group.length) continue
    const cyclic = i < 6 && periodic.includes((['x', 'y', 'z'] as const)[i >> 1])
    patches.push({
      name: names[i],
      type: cyclic ? 'cyclic' : options.nz === undefined && (i === 4 || i === 5) ? 'empty' : 'wall',
      startFace: faces.length,
      nFaces: group.length,
      ...(cyclic ? { neighbourPatch: names[i ^ 1] } : {}),
    })
    for (const { face, cell } of group) {
      faces.push(face)
      owner.push(cell)
    }
  }
  return new Mesh({ points, faces, owner, neighbour, patches })
}
