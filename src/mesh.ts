import { axes, check, count, positive, vec, zero, type Vec3 } from './math.js'
import { type Patch, Mesh } from './mesh-geometry.js'
export { type Patch, type PolyMesh, Mesh } from './mesh-geometry.js'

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
