import { check, positive, vectorAt, zero, type Vec3 } from './math.js'
import {
  flowBoundary,
  scalarBoundary,
  type Boundaries,
  type Boundary,
  type Profile,
  type ScalarCondition,
} from './boundary.js'
import {
  fieldText,
  header,
  parseNumber,
  readFoamField,
  readFoamMesh,
  Tokens,
  writeFoamMesh,
  type FoamFiles,
  type FoamPatchField,
  type FoamValue,
} from './foam-format.js'
import type { Simulation, SimulationOptions } from './simulation.js'
import type { Patch } from './mesh.js'

const dimensions = {
  U: '0 1 -1 0 0 0 0',
  p: '0 2 -2 0 0 0 0',
  T: '0 0 0 1 0 0 0',
  nut: '0 2 -1 0 0 0 0',
  k: '0 2 -2 0 0 0 0',
  epsilon: '0 2 -3 0 0 0 0',
}
function constrained(p: Patch) {
  return p.type !== 'patch' && p.type !== 'wall'
}
/** Write cell fields for visualization at the current time. Profiles are sampled at the snapshot time. */
export function writeFoamFields(sim: Simulation, location = String(sim.state.time)): FoamFiles {
  check(Number.isFinite(Number(location)) && /^[+\d.eE-]+$/.test(location), 'invalid time directory')
  const { mesh, state, options } = sim
  const boundaries = options.boundaries ?? {}
  const bc = flowBoundary(mesh, boundaries, state.U, state.time)
  const files: FoamFiles = {}
  function write(
    name: keyof typeof dimensions,
    values: FoamValue[],
    describe: (patch: Patch, config: Boundary) => string,
  ) {
    const kind = name === 'U' ? 'vector' : 'scalar'
    const patches = mesh.patches.map((p) => {
      const entries = constrained(p) ? 'type ' + p.type + ';' : describe(p, boundaries[p.name] ?? {})
      return '    ' + p.name + '\n    {\n        ' + entries + '\n    }'
    })
    files[location + '/' + name] =
      header(name, name === 'U' ? 'volVectorField' : 'volScalarField', location) +
      'dimensions [' +
      dimensions[name] +
      '];\ninternalField ' +
      fieldText(values, kind) +
      ';\nboundaryField\n{\n' +
      patches.join('\n') +
      '\n}\n'
  }
  function values<T>(p: Patch, read: (f: number) => T) {
    return Array.from({ length: p.nFaces }, (_, i) => read(p.startFace + i))
  }
  write(
    'U',
    mesh.centers.map((_, i) => vectorAt(state.U, i)),
    (p, c) => {
      if (c.velocity === 'slip') return 'type slip;'
      if (c.pressure !== undefined) return 'type zeroGradient;'
      const v = values(
        p,
        (f) => [bc.velocity[0].value[f], bc.velocity[1].value[f], bc.velocity[2].value[f]] as Vec3,
      )
      return 'type fixedValue; value ' + fieldText(v, 'vector') + ';'
    },
  )
  write('p', Array.from(state.p), (p, c) =>
    c.pressure === undefined
      ? 'type zeroGradient;'
      : 'type fixedValue; value ' +
        fieldText(
          values(p, (f) => bc.pressure.value[f]),
          'scalar',
        ) +
        ';',
  )
  for (const name of ['T', 'k', 'epsilon', 'nut'] as const) {
    const field = state[name]
    if (
      !field ||
      (name === 'T' && !options.heat) ||
      (name === 'nut' && (!options.turbulence || options.turbulence.model === 'laminar'))
    )
      continue
    write(name, Array.from(field), (p, c) => {
      if (name === 'nut')
        return (
          'type calculated; value ' +
          fieldText(
            values(p, (f) => field[mesh.owner[f]]),
            'scalar',
          ) +
          ';'
        )
      const spec =
        (name === 'T' ? c.temperature : c[name]) ??
        (name === 'k' && c.pressure === undefined && c.velocity !== 'slip' ? 0 : 'zeroGradient')
      if (spec === 'zeroGradient') return 'type zeroGradient;'
      if (typeof spec === 'object' && 'inletValue' in spec) {
        const inlet = scalarBoundary(mesh, { [p.name]: spec.inletValue }, state.time)
        return (
          'type inletOutlet; inletValue ' +
          fieldText(
            values(p, (f) => inlet.value[f]),
            'scalar',
          ) +
          '; value ' +
          fieldText(
            values(p, (f) => (state.phi[f] < 0 ? inlet.value[f] : field[mesh.owner[f]])),
            'scalar',
          ) +
          ';'
        )
      }
      const sb = scalarBoundary(mesh, { [p.name]: spec }, state.time)
      if (typeof spec === 'object')
        return (
          'type fixedGradient; gradient ' +
          fieldText(
            values(p, (f) => sb.gradient[f]),
            'scalar',
          ) +
          ';'
        )
      return (
        'type fixedValue; value ' +
        fieldText(
          values(p, (f) => sb.value[f]),
          'scalar',
        ) +
        ';'
      )
    })
  }
  return files
}
/** Runnable icoFoam flow or laplacianFoam conduction at a constant time step. */
export function writeFoamCase(sim: Simulation, steps = 1): FoamFiles {
  const { mesh, options, state } = sim
  check(Number.isSafeInteger(steps) && steps > 0, 'invalid output step count')
  const heat = options.heat
  check(
    !options.buoyancy &&
      !options.acceleration &&
      (!options.turbulence || options.turbulence.model === 'laminar'),
    'icoFoam and laplacianFoam support unforced laminar flow or conduction. Use writeFoamFields for other snapshots',
  )
  if (heat) {
    const bc = flowBoundary(mesh, options.boundaries ?? {}, state.U, state.time)
    check(
      typeof heat.diffusivity === 'number' &&
        Number.isFinite(heat.diffusivity) &&
        heat.diffusivity > 0 &&
        !heat.source &&
        state.U.every((u) => u.every((v) => v === 0)) &&
        state.phi.every((q) => q === 0) &&
        state.p.every((p) => p === 0) &&
        bc.velocity.every((b) => b.value.every((v) => v === 0)) &&
        !bc.pressure.fixed.some(Boolean) &&
        Object.values(options.boundaries ?? {}).every(
          (b) => typeof b.temperature !== 'object' || !('inletValue' in b.temperature),
        ),
      'laplacianFoam requires stationary conduction with constant diffusivity. Use writeFoamFields for coupled heat snapshots',
    )
  }
  const start = String(state.time),
    end = state.time + steps * options.dt
  const files: FoamFiles = { ...writeFoamMesh(mesh), ...writeFoamFields(sim, start) }
  function dict(where: string, name: string, body: string) {
    files[where + '/' + name] = header(name, 'dictionary', where) + body + '\n'
  }
  if (heat) {
    delete files[start + '/U']
    delete files[start + '/p']
    dict('constant', 'transportProperties', `DT [0 2 -1 0 0 0 0] ${heat.diffusivity};`)
  } else
    dict(
      'constant',
      'transportProperties',
      `transportModel Newtonian;
nu [0 2 -1 0 0 0 0] ${options.nu};`,
    )
  dict(
    'system',
    'controlDict',
    `application ${heat ? 'laplacianFoam' : 'icoFoam'};
startFrom startTime;
startTime ${start};
stopAt endTime;
endTime ${end};
deltaT ${options.dt};
writeControl timeStep;
writeInterval ${steps};
writeFormat ascii;
writePrecision 16;
timeFormat general;
timePrecision 12;
runTimeModifiable false;`,
  )
  dict(
    'system',
    'fvSchemes',
    `ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss ${options.scheme ?? 'upwind'}; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
fluxRequired { default no; p; }`,
  )
  if (heat)
    dict(
      'system',
      'fvSolution',
      `solvers
{
    T { solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; }
}
SIMPLE { nNonOrthogonalCorrectors 0; }`,
    )
  else
    dict(
      'system',
      'fvSolution',
      `solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-11; relTol 0; }
    pFinal { solver PCG; preconditioner DIC; tolerance 1e-11; relTol 0; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-11; relTol 0; }
}
PISO
{
    nCorrectors ${options.correctors ?? 2};
    nNonOrthogonalCorrectors ${options.nonOrthogonalCorrectors ?? (mesh.maxNonOrthogonality > 1e-5 ? 2 : 0)};
    pRefCell ${options.pressureReference?.cell ?? 0};
    pRefValue ${options.pressureReference?.value ?? 0};
}`,
    )
  return files
}

function profile<T extends FoamValue>(p: Patch, data: T[] | undefined): Profile<T> {
  check(data?.length, 'missing patch values on ' + p.name)
  if (data.every((v) => String(v) === String(data[0]))) return data[0]
  return (_, __, f) => data[f - p.startFace]
}
function scalarCondition(p: Patch, data: FoamPatchField<number>): ScalarCondition {
  switch (data.type) {
    case 'zeroGradient':
      return 'zeroGradient'
    case 'fixedValue':
      return profile(p, data.value)
    case 'fixedGradient':
      return { gradient: profile(p, data.gradient) }
    case 'inletOutlet':
      return { inletValue: profile(p, data.inletValue) }
    default:
      throw new Error('unsupported scalar boundary ' + data.type + ' on ' + p.name)
  }
}
/** Import expanded ASCII fields. Solver controls can be changed on the returned options. */
export function readFoamCase(files: FoamFiles, location = '0'): SimulationOptions {
  const mesh = readFoamMesh(files)
  const control = new Tokens(files['system/controlDict']).dictionary(false)
  const dt = positive(parseNumber(control.deltaT?.[0]), 'deltaT')
  const time = parseNumber(location)
  const transport = new Tokens(
    files['constant/transportProperties'] ?? files['constant/physicalProperties'],
  ).dictionary(false)
  const property = (name: string) => {
    const words = transport[name]
    check(words?.length, 'missing transport property ' + name)
    if (words.includes('['))
      check(
        words.slice(words.indexOf('[') + 1, words.indexOf(']')).join(' ') === dimensions.nut,
        'expected diffusivity dimensions for ' + name,
      )
    return parseNumber(words.at(-1)!)
  }
  const T = files[location + '/T'] ? readFoamField(files[location + '/T'], mesh, 'scalar') : undefined
  if (T) check(T.dimensions.join(' ') === dimensions.T, 'expected temperature dimensions')
  if (control.application?.[0] === 'laplacianFoam') {
    check(T, 'laplacianFoam needs a T field')
    const boundaries: Boundaries = Object.create(null)
    for (const patch of mesh.patches) {
      const field = T.boundaries[patch.name]
      if (constrained(patch)) check(field.type === patch.type, 'inconsistent constrained patch ' + patch.name)
      else if (patch.nFaces) boundaries[patch.name] = { temperature: scalarCondition(patch, field) }
    }
    return {
      mesh,
      nu: 0,
      dt,
      initial: { time, temperature: T.values },
      heat: { diffusivity: positive(property('DT'), 'DT') },
      boundaries,
    }
  }
  for (const path of ['constant/turbulenceProperties', 'constant/momentumTransport']) {
    if (files[path]) {
      const mode = new Tokens(files[path]).dictionary(false).simulationType?.[0]
      check(mode === 'laminar', 'set turbulence explicitly on imported fields for ' + mode + ' cases')
    }
  }
  const U = readFoamField(files[location + '/U'], mesh, 'vector'),
    p = readFoamField(files[location + '/p'], mesh, 'scalar')
  check(
    U.dimensions.join(' ') === dimensions.U && p.dimensions.join(' ') === dimensions.p,
    'expected velocity and kinematic pressure dimensions',
  )
  const nu = property('nu')
  check(
    !transport.transportModel || transport.transportModel[0] === 'Newtonian',
    'expected Newtonian transport',
  )
  const boundaries: Boundaries = Object.create(null)
  for (const patch of mesh.patches) {
    if (!patch.nFaces) continue
    const name = patch.name,
      u = U.boundaries[name],
      pressure = p.boundaries[name]
    if (constrained(patch)) {
      check(
        u.type === patch.type &&
          pressure.type === patch.type &&
          (!T || T.boundaries[name].type === patch.type),
        'inconsistent constrained patch ' + name,
      )
      continue
    }
    const b: Boundary = {}
    if (u.type === 'fixedValue') b.velocity = profile(patch, u.value)
    else if (u.type === 'noSlip') b.velocity = zero
    else if (u.type === 'slip' || u.type === 'zeroGradient') b.velocity = u.type
    else throw new Error('unsupported velocity boundary ' + u.type)
    if (pressure.type === 'fixedValue') b.pressure = profile(patch, pressure.value)
    else check(pressure.type === 'zeroGradient', 'unsupported pressure boundary ' + pressure.type)
    if (T) b.temperature = scalarCondition(patch, T.boundaries[name])
    boundaries[name] = b
  }
  const solutions = files['system/fvSolution'] ? new Tokens(files['system/fvSolution']).dictionary(false) : {}
  const piso = solutions.PISO ? new Tokens(solutions.PISO.join(' ')).dictionary() : {}
  const schemeText = files['system/fvSchemes']?.replace(/\/\*[\s\S]*?\*\/|\/\/[^\r\n]*/g, ' ')
  const div = schemeText?.match(/div\(phi,\s*U\)\s+Gauss\s+([^;]+);/)?.[1]?.trim()
  check(div === undefined || div === 'upwind' || div === 'linear', 'unsupported div(phi,U) scheme ' + div)
  const fixedPressure = Object.values(boundaries).some((b) => b.pressure !== undefined)
  return {
    mesh,
    nu,
    dt,
    boundaries,
    scheme: div ?? 'upwind',
    initial: {
      time,
      velocity: (_, i) => U.values[i],
      pressure: p.values,
      ...(T ? { temperature: T.values } : {}),
    },
    ...(T ? { heat: { diffusivity: property('alpha') } } : {}),
    ...(piso.nCorrectors ? { correctors: parseNumber(piso.nCorrectors[0]) } : {}),
    ...(piso.nNonOrthogonalCorrectors
      ? { nonOrthogonalCorrectors: parseNumber(piso.nNonOrthogonalCorrectors[0]) }
      : {}),
    ...(!fixedPressure && piso.pRefCell
      ? {
          pressureReference: {
            cell: parseNumber(piso.pRefCell[0]),
            value: parseNumber(piso.pRefValue?.[0] ?? '0'),
          },
        }
      : {}),
  }
}
