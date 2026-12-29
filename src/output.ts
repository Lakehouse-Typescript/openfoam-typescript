import { check, vectorAt } from './math.js'
import type { Mesh } from './mesh.js'
import { Simulation, type FlowState, type SimulationOptions } from './simulation.js'
import { divergence } from './finite-volume.js'

/** VTK XML polyhedra, with outward-oriented faces for every cell. */
export function writeVTU(mesh: Mesh, state: FlowState) {
  const connectivity: number[] = [],
    offsets: number[] = [],
    faces: number[] = [],
    faceOffsets: number[] = []
  check(
    state.U.every((c) => c.length === mesh.nCells) &&
      [state.p, state.T, state.nut].every((x) => x.length === mesh.nCells),
    'fields must cover the mesh',
  )
  for (const [i, local] of mesh.cellFaces.entries()) {
    const points = new Set<number>()
    faces.push(local.length)
    for (const f of local) {
      const face = mesh.faces[f]
      faces.push(face.length)
      for (let j = 0; j < face.length; j++) {
        const id = face[mesh.owner[f] === i ? j : face.length - 1 - j]
        points.add(id)
        faces.push(id)
      }
    }
    for (const point of points) connectivity.push(point)
    offsets.push(connectivity.length)
    faceOffsets.push(faces.length)
  }
  function data(name: string, type: string, values: ArrayLike<number> | string, components = 1) {
    const body = typeof values === 'string' ? values : Array.prototype.join.call(values, ' ')
    return `<DataArray type="${type}" Name="${name}"${components === 1 ? '' : ' NumberOfComponents="' + components + '"'} format="ascii">${body}</DataArray>`
  }
  const fields = {
    p: state.p,
    T: state.T,
    nut: state.nut,
    k: state.k,
    epsilon: state.epsilon,
    divPhi: divergence(mesh, state.phi),
    volume: mesh.volumes,
  }
  const scalars = Object.entries(fields)
    .filter(([, v]) => v !== undefined)
    .map(([name, v]) => data(name, 'Float64', v!))
  return `<?xml version="1.0"?>
<VTKFile type="UnstructuredGrid" version="1.0" byte_order="LittleEndian">
<UnstructuredGrid>
<FieldData><DataArray type="Float64" Name="TimeValue" NumberOfTuples="1" format="ascii">${state.time}</DataArray></FieldData>
<Piece NumberOfPoints="${mesh.points.length}" NumberOfCells="${mesh.nCells}">
<Points>
${data('Points', 'Float64', mesh.points.map((p) => p.join(' ')).join('\n'), 3)}
</Points>
<Cells>
${data('connectivity', 'Int64', connectivity)}
${data('offsets', 'Int64', offsets)}
${data('types', 'UInt8', new Uint8Array(mesh.nCells).fill(42))}
${data('faces', 'Int64', faces)}
${data('faceoffsets', 'Int64', faceOffsets)}
</Cells>
<CellData Vectors="U" Scalars="p">
${data('U', 'Float64', mesh.centers.map((_, i) => vectorAt(state.U, i).join(' ')).join('\n'), 3)}
${scalars.join('\n')}
</CellData>
</Piece>
</UnstructuredGrid>
</VTKFile>\n`
}

function geometry(mesh: Mesh) {
  return {
    points: mesh.points,
    faces: mesh.faces,
    owner: Array.from(mesh.owner),
    neighbour: Array.from(mesh.neighbour),
    patches: mesh.patches.map((p) => [p.name, p.startFace, p.nFaces, p.type, p.neighbourPatch]),
  }
}
/** Keep geometry and fields together. Callers supply model settings and functions on restart. */
export function checkpoint(sim: Simulation) {
  const { state, mesh, options } = sim
  return JSON.stringify({
    version: 1,
    mesh: geometry(mesh),
    model: options.turbulence?.model ?? 'laminar',
    time: state.time,
    timeCorrection: state.timeCorrection,
    step: state.step,
    U: state.U.map((x) => Array.from(x)),
    p: Array.from(state.p),
    T: Array.from(state.T),
    phi: Array.from(state.phi),
    k: state.k && Array.from(state.k),
    epsilon: state.epsilon && Array.from(state.epsilon),
  })
}
export function restart(options: SimulationOptions, text: string) {
  const data = JSON.parse(text)
  check(
    data?.version === 1 && JSON.stringify(geometry(options.mesh)) === JSON.stringify(data.mesh),
    'checkpoint version or mesh mismatch',
  )
  check(data.model === (options.turbulence?.model ?? 'laminar'), 'checkpoint turbulence model mismatch')
  const field = (a: unknown, n = options.mesh.nCells) => {
    check(Array.isArray(a) && a.length === n && a.every(Number.isFinite), 'invalid checkpoint field')
    return Float64Array.from(a)
  }
  check(
    Array.isArray(data.U) &&
      data.U.length === 3 &&
      Number.isFinite(data.time) &&
      Number.isSafeInteger(data.step),
    'invalid checkpoint',
  )
  return new Simulation({
    ...options,
    initial: {
      time: data.time,
      timeCorrection: data.timeCorrection,
      step: data.step,
      velocity: [field(data.U[0]), field(data.U[1]), field(data.U[2])],
      pressure: field(data.p),
      temperature: field(data.T),
      flux: field(data.phi, options.mesh.nFaces),
    },
    ...(options.turbulence?.model === 'kEpsilon'
      ? { turbulence: { ...options.turbulence, k: field(data.k), epsilon: field(data.epsilon) } }
      : {}),
  })
}
