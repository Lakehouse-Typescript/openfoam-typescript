import { flowBoundary, type Boundaries } from './boundary.js'
import { divergence, faceFlux, gradient, transportMatrix, type AdvectionScheme } from './finite-volume.js'
import { advanceHeat, type HeatOptions, type HeatBalance } from './heat.js'
import {
  axes,
  check,
  count,
  finite,
  maxAbs,
  positive,
  scalar,
  vec,
  vector,
  vectorAt,
  vectorField,
  zero,
  type ScalarInput,
  type Vec3,
  type VectorField,
  type VectorInput,
} from './math.js'
import type { LinearReport } from './matrix.js'
import type { Mesh } from './mesh.js'
import { correctPressure, type PressureOptions } from './pressure.js'
import {
  initialTurbulence,
  transposeStress,
  updateTurbulence,
  velocityGradient,
  type TurbulenceModel,
  type TurbulenceState,
} from './turbulence.js'

export interface InitialFields {
  velocity?: VectorInput
  pressure?: ScalarInput
  temperature?: ScalarInput
  flux?: ArrayLike<number>
  time?: number
  /** Rounding error carried by a checkpoint. */
  timeCorrection?: number
  step?: number
}
export interface SimulationOptions extends PressureOptions {
  mesh: Mesh
  /** Kinematic viscosity, m²/s. */
  nu: number
  dt: number
  initial?: InitialFields
  boundaries?: Boundaries
  acceleration?: VectorInput
  buoyancy?: { beta: number; referenceTemperature: number; gravity?: Vec3 }
  heat?: HeatOptions
  turbulence?: TurbulenceModel
  scheme?: AdvectionScheme
  maxCourant?: number
}
export interface FlowState extends TurbulenceState {
  U: VectorField
  /** Kinematic pressure in m²/s². */
  p: Float64Array
  phi: Float64Array
  T: Float64Array
  time: number
  timeCorrection: number
  step: number
}
export interface Diagnostics {
  step: number
  time: number
  dt: number
  courant: number
  maxDivergence: number
  meanAbsDivergence: number
  netFlux: number
  patchFlux: Record<string, number>
  kineticEnergy: number
  maxSpeed: number
  meanTemperature: number
  maxNut: number
}
export interface StepReport extends Diagnostics {
  velocityChange: number
  temperatureChange: number
  nutChange: number
  kChange: number
  epsilonChange: number
  linear: Record<string, LinearReport>
  heat?: HeatBalance
}
export interface RunOptions {
  steps?: number
  endTime?: number
  /** Stop when each enabled field changes by at most its absolute tolerance per second. */
  steady?: {
    velocity: number
    temperature?: number
    nut?: number
    k?: number
    epsilon?: number
    minSteps?: number
  }
  onStep?: (report: StepReport, state: FlowState) => void
}
function courantRate(mesh: Mesh, phi: Float64Array) {
  const sums = new Float64Array(mesh.nCells)
  for (let f = 0; f < mesh.nFaces; f++) {
    const q = Math.abs(phi[f])
    sums[mesh.owner[f]] += q
    if (f < mesh.nInternal) sums[mesh.neighbour[f]] += q
  }
  let max = 0
  for (let i = 0; i < mesh.nCells; i++) max = Math.max(max, (0.5 * sums[i]) / mesh.volumes[i])
  return max
}
export function diagnostics(mesh: Mesh, state: FlowState, dt = 0): Diagnostics {
  const { U, phi, T, nut, time, step } = state
  let kineticEnergy = 0,
    maxSpeed = 0,
    meanTemperature = 0,
    meanAbsDivergence = 0,
    netFlux = 0
  const div = divergence(mesh, phi)
  for (let i = 0; i < mesh.nCells; i++) {
    const speed2 = U[0][i] ** 2 + U[1][i] ** 2 + U[2][i] ** 2
    kineticEnergy += 0.5 * speed2 * mesh.volumes[i]
    maxSpeed = Math.max(maxSpeed, Math.sqrt(speed2))
    meanTemperature += (T[i] * mesh.volumes[i]) / mesh.volume
    meanAbsDivergence += (Math.abs(div[i]) * mesh.volumes[i]) / mesh.volume
  }
  const patchFlux: Record<string, number> = Object.create(null)
  for (const p of mesh.patches) {
    let sum = 0
    for (let f = p.startFace; f < p.startFace + p.nFaces; f++) sum += phi[f]
    patchFlux[p.name] = sum
    netFlux += sum
  }
  return {
    time,
    step,
    dt,
    courant: dt * courantRate(mesh, phi),
    maxDivergence: maxAbs(div),
    meanAbsDivergence,
    netFlux,
    patchFlux,
    kineticEnergy,
    maxSpeed,
    meanTemperature,
    maxNut: maxAbs(nut),
  }
}
export function probe(mesh: Mesh, state: FlowState, point: Vec3) {
  const cell = mesh.nearest(point)
  return {
    cell,
    center: mesh.centers[cell],
    velocity: vectorAt(state.U, cell),
    pressure: state.p[cell],
    temperature: state.T[cell],
    nut: state.nut[cell],
    k: state.k?.[cell],
    epsilon: state.epsilon?.[cell],
  }
}
export class Simulation {
  readonly mesh: Mesh
  readonly options: SimulationOptions
  private current: FlowState
  get state() {
    return this.current
  }
  constructor(options: SimulationOptions) {
    const {
      mesh,
      initial = {},
      nu,
      dt,
      boundaries = {},
      buoyancy,
      heat,
      turbulence = { model: 'laminar' },
    } = options
    this.mesh = mesh
    this.options = options
    positive(dt, 'dt')
    check(finite(nu, 'nu') >= 0, 'nu must be nonnegative')
    if (options.maxCourant !== undefined) positive(options.maxCourant, 'maxCourant')
    if (buoyancy) {
      check(heat, 'buoyancy requires heat transport')
      finite(buoyancy.beta, 'thermal expansion')
      finite(buoyancy.referenceTemperature, 'reference temperature')
      if (buoyancy.gravity) vec(buoyancy.gravity, 'gravity')
    }
    const U = vector(initial.velocity ?? zero, mesh.centers),
      p = scalar(initial.pressure ?? 0, mesh.centers, 'pressure')
    const T = scalar(
      initial.temperature ?? buoyancy?.referenceTemperature ?? 300,
      mesh.centers,
      'temperature',
    )
    const time = finite(initial.time ?? 0, 'time'),
      step = count(initial.step ?? 0, 'step', 0)
    const bc = flowBoundary(mesh, boundaries, U, time)
    const phi = faceFlux(mesh, U, bc)
    if (initial.flux !== undefined) {
      check(initial.flux.length === mesh.nFaces, 'flux length must equal face count')
      for (let f = 0; f < phi.length; f++) {
        const v = finite(initial.flux[f], 'flux')
        if (bc.prescribed[f])
          check(Math.abs(v - phi[f]) <= 1e-10 * (1 + Math.abs(phi[f])), 'inconsistent boundary flux')
        if (mesh.other[f] === -2) check(v === -phi[mesh.pair[f]], 'inconsistent cyclic flux')
        phi[f] = v
      }
    }
    const turbulenceState = initialTurbulence(mesh, turbulence, velocityGradient(mesh, U, bc.velocity))
    const timeCorrection = finite(initial.timeCorrection ?? 0, 'time correction')
    check(Math.abs(timeCorrection) <= Number.EPSILON * Math.abs(time), 'invalid checkpoint time correction')
    this.current = { U, p, T, phi, time, timeCorrection, step, ...turbulenceState }
  }
  /** All solves finish before a new state replaces the previous time level. */
  step(maxDt = this.options.dt): StepReport {
    const old = this.state,
      mesh = this.mesh,
      options = this.options
    const {
      nu,
      heat,
      buoyancy,
      boundaries = {},
      acceleration = zero,
      scheme = 'upwind',
      turbulence = { model: 'laminar' },
      maxCourant,
    } = options
    let dt = Math.min(positive(maxDt, 'maxDt'), positive(options.dt, 'dt'))
    if (maxCourant !== undefined)
      dt = Math.min(dt, positive(maxCourant, 'maxCourant') / courantRate(mesh, old.phi))
    // Residuals of the integrated transport equations scale with volume / time.
    const linear = {
      absoluteTolerance: 1e-13 * Math.min(1, mesh.volume / mesh.nCells / dt),
      ...options.linear,
    }
    // Compensated addition avoids a spurious tiny final step in long integrations.
    const increment = dt - old.timeCorrection
    const time = finite(old.time + increment, 'time')
    const timeCorrection = time - old.time - increment
    check(time > old.time, 'time step too small to advance')
    const bc = flowBoundary(mesh, boundaries, old.U, time)
    const g = velocityGradient(mesh, old.U, bc.velocity)
    const force = vector(acceleration, mesh.centers, 'acceleration')
    if (buoyancy) {
      const { gravity = [0, -9.81, 0], beta, referenceTemperature } = buoyancy
      for (const d of axes)
        for (let i = 0; i < mesh.nCells; i++)
          force[d][i] -= gravity[d] * beta * (old.T[i] - referenceTemperature)
    }
    if (turbulence.model !== 'laminar') {
      const extra = transposeStress(mesh, g, old.nut)
      for (const d of axes) for (let i = 0; i < mesh.nCells; i++) force[d][i] += extra[d][i]
    }
    const nuEff = old.nut.map((v) => v + nu)
    const skewed = mesh.maxNonOrthogonality > 1e-5
    const gradP = gradient(mesh, old.p, bc.pressure, skewed ? 1 : 0)
    const predicted = vectorField(mesh.nCells)
    const reports: Record<string, LinearReport> = {}
    const momentum = axes.map((d) => {
      const A = transportMatrix(mesh, old.U[d], {
        dt,
        flux: old.phi,
        boundary: bc.velocity[d],
        diffusivity: nuEff,
        source: force[d],
        scheme,
        ...(skewed ? { correctionGradient: g[d] } : {}),
      })
      const original = A.rhs.slice()
      for (let i = 0; i < mesh.nCells; i++) A.rhs[i] -= mesh.volumes[i] * gradP[d][i]
      predicted[d].set(old.U[d])
      const report = (reports['U.' + d] = A.solve(predicted[d], { ...linear, method: 'bicgstab' }))
      check(report.converged, 'momentum solve failed to converge, residual ' + report.residual)
      A.rhs.set(original)
      return A
    })
    const flow = correctPressure(mesh, bc, momentum, predicted, old.p, old.U, old.phi, dt, options, reports)
    const turbulent =
      turbulence.model === 'laminar'
        ? { nut: old.nut }
        : updateTurbulence(
            mesh,
            turbulence,
            old,
            velocityGradient(mesh, flow.U, flowBoundary(mesh, boundaries, flow.U, time).velocity),
            nu,
            dt,
            time,
            flow.phi,
            boundaries,
            linear,
            reports,
          )
    const thermal = heat
      ? advanceHeat(mesh, old.T, flow.phi, turbulent.nut, dt, time, heat, boundaries, linear)
      : undefined
    if (thermal) reports.T = thermal.report
    const next: FlowState = {
      ...flow,
      ...turbulent,
      time,
      timeCorrection,
      step: old.step + 1,
      T: thermal?.T ?? old.T,
    }
    let velocityChange = 0,
      temperatureChange = 0,
      nutChange = 0,
      kChange = 0,
      epsilonChange = 0
    for (let i = 0; i < mesh.nCells; i++) {
      for (const d of axes) velocityChange = Math.max(velocityChange, Math.abs(next.U[d][i] - old.U[d][i]))
      temperatureChange = Math.max(temperatureChange, Math.abs(next.T[i] - old.T[i]))
      nutChange = Math.max(nutChange, Math.abs(next.nut[i] - old.nut[i]))
      if (next.k && old.k) kChange = Math.max(kChange, Math.abs(next.k[i] - old.k[i]))
      if (next.epsilon && old.epsilon)
        epsilonChange = Math.max(epsilonChange, Math.abs(next.epsilon[i] - old.epsilon[i]))
    }
    const stats = diagnostics(mesh, next, dt)
    finite(stats.maxDivergence, 'divergence')
    finite(stats.kineticEnergy, 'kinetic energy')
    finite(stats.meanTemperature, 'temperature')
    this.current = next
    return {
      ...stats,
      velocityChange,
      temperatureChange,
      nutChange,
      kChange,
      epsilonChange,
      linear: reports,
      ...(thermal ? { heat: thermal.balance } : {}),
    }
  }
  run(input: number | RunOptions) {
    const { steps, endTime, steady, onStep } = typeof input === 'number' ? { steps: input } : input
    check(steps !== undefined || endTime !== undefined, 'supply steps or endTime')
    if (steps !== undefined) count(steps, 'steps')
    if (endTime !== undefined)
      check(finite(endTime, 'endTime') > this.state.time, 'endTime must be in the future')
    if (steady) {
      positive(steady.velocity, 'velocity tolerance')
      count(steady.minSteps ?? 1, 'minSteps')
      for (const key of ['temperature', 'nut', 'k', 'epsilon'] as const)
        positive(steady[key] ?? steady.velocity, key + ' tolerance')
    }
    let last: StepReport,
      performed = 0
    do {
      last = this.step(
        endTime === undefined ? this.options.dt : endTime - this.state.time + this.state.timeCorrection,
      )
      performed++
      onStep?.(last, this.state)
      if (
        steady &&
        performed >= (steady.minSteps ?? 1) &&
        last.velocityChange <= steady.velocity * last.dt &&
        last.temperatureChange <= (steady.temperature ?? steady.velocity) * last.dt &&
        last.nutChange <= (steady.nut ?? steady.velocity) * last.dt &&
        last.kChange <= (steady.k ?? steady.velocity) * last.dt &&
        last.epsilonChange <= (steady.epsilon ?? steady.velocity) * last.dt
      )
        return { last, performed, reason: 'steady' as const }
      if (
        endTime !== undefined &&
        endTime - last.time <= Number.EPSILON * 8 * Math.max(Math.abs(endTime), Math.abs(last.time))
      )
        return { last, performed, reason: 'endTime' as const }
    } while (steps === undefined || performed < steps)
    return { last, performed, reason: 'steps' as const }
  }
  probe(point: Vec3) {
    return probe(this.mesh, this.state, point)
  }
  diagnostics() {
    return diagnostics(this.mesh, this.state)
  }
}
