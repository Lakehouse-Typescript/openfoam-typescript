import { dot, sub, type Vec3 } from './math.js'

interface Bounds {
  lo: Vec3
  hi: Vec3
}
type Node = Bounds & ({ ids: number[] } | { axis: number; value: number; left: Node; right: Node })

// Mesh geometry stays fixed across steps. Keep the index out of checkpoints
// and mesh exports and let it expire with the mesh.
const cache = new WeakMap<readonly Vec3[], { queries: number; root?: Node }>()

function build(centers: readonly Vec3[], ids: number[]): Node {
  const lo: [number, number, number] = [Infinity, Infinity, Infinity]
  const hi: [number, number, number] = [-Infinity, -Infinity, -Infinity]
  let axis = 0
  for (let d = 0; d < 3; d++) {
    for (const id of ids) {
      const v = centers[id][d]
      if (v < lo[d]) lo[d] = v
      if (v > hi[d]) hi[d] = v
    }
    if (hi[d] - lo[d] > hi[axis] - lo[axis]) axis = d
  }
  if (ids.length <= 12) return { lo, hi, ids }
  ids.sort((i, j) => centers[i][axis] - centers[j][axis])
  const mid = ids.length >> 1
  return {
    lo,
    hi,
    axis,
    value: centers[ids[mid]][axis],
    left: build(centers, ids.slice(0, mid)),
    right: build(centers, ids.slice(mid)),
  }
}

function search(centers: readonly Vec3[], point: Vec3, root: Node) {
  let best = Infinity,
    cell = 0
  function visit(node: Node) {
    // Use all axes, including the distance to a flat layer for off-plane probes.
    // A tie across the split belongs to the lower original cell index.
    const { lo, hi } = node
    const x = Math.max(lo[0] - point[0], 0, point[0] - hi[0])
    const y = Math.max(lo[1] - point[1], 0, point[1] - hi[1])
    const z = Math.max(lo[2] - point[2], 0, point[2] - hi[2])
    if (x * x + y * y + z * z > best) return
    if ('ids' in node) {
      for (const i of node.ids) {
        const d = sub(point, centers[i]),
          r = dot(d, d)
        if (r < best || (r === best && i < cell)) {
          best = r
          cell = i
        }
      }
      return
    }
    const left = point[node.axis] < node.value
    visit(left ? node.left : node.right)
    visit(left ? node.right : node.left)
  }
  visit(root)
  return cell
}

export function nearestCenter(centers: readonly Vec3[], point: Vec3) {
  // Keep the common single-probe path linear for small batches.
  if (centers.length >= 128) {
    let entry = cache.get(centers)
    if (!entry) {
      entry = { queries: 0 }
      cache.set(centers, entry)
    }
    if (++entry.queries > 32) {
      entry.root ??= build(
        centers,
        centers.map((_, i) => i),
      )
      return search(centers, point, entry.root)
    }
  }
  let best = Infinity,
    cell = 0
  for (let i = 0; i < centers.length; i++) {
    const c = centers[i]
    const x = point[0] - c[0],
      y = point[1] - c[1],
      z = point[2] - c[2]
    const r = x * x + y * y + z * z
    if (r < best) {
      best = r
      cell = i
    }
  }
  return cell
}
