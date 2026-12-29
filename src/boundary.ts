import {
  axes,
  check,
  dot,
  finite,
  mul,
  sub,
  vec,
  vectorAt,
  zero,
  type Vec3,
  type VectorField,
} from './math.js'
import type { Mesh } from './mesh.js'

export type Profile<T> = T | ((center: Vec3, time: number, face: number) => T)
export type ScalarCondition =
  Profile<number> | 'zeroGradient' | { gradient: Profile<number> } | { inletValue: Profile<number> }
export interface Boundary {
  velocity?: Profile<Vec3> | 'noSlip' | 'slip' | 'zeroGradient'
  pressure?: Profile<number>
  temperature?: ScalarCondition
  k?: ScalarCondition
  epsilon?: ScalarCondition
}
export type Boundaries = Record<string, Boundary>
export interface ScalarBoundary {
  fixed: Uint8Array
  value: Float64Array
  gradient: Float64Array
  /** For slip, the tangential projection contributes an implicit owner term. */
  ownerFraction?: Float64Array
}
export function emptyBoundary(mesh: Mesh): ScalarBoundary {
  return {
    fixed: new Uint8Array(mesh.nFaces),
    value: new Float64Array(mesh.nFaces),
    gradient: new Float64Array(mesh.nFaces),
  }
}
export type VectorBoundary = [ScalarBoundary, ScalarBoundary, ScalarBoundary]
function sample<T>(profile: Profile<T>, center: Vec3, t: number, f: number): T {
  return typeof profile === 'function'
    ? (profile as (c: Vec3, t: number, f: number) => T)(center, t, f)
    : profile
}
export function scalarBoundary(
  mesh: Mesh,
  conditions: Record<string, ScalarCondition>,
  time = 0,
  flux?: Float64Array,
) {
  const bc = emptyBoundary(mesh)
  for (const [name, condition] of Object.entries(conditions)) {
    const patch = mesh.patch(name)
    if (condition === 'zeroGradient') continue
    check(
      !['empty', 'cyclic', 'symmetry', 'symmetryPlane'].includes(patch.type),
      'constrained patch ' + name + ' uses its mesh boundary type',
    )
    for (let f = patch.startFace; f < patch.startFace + patch.nFaces; f++) {
      const c = mesh.faceCenters[f]
      if (typeof condition === 'object' && condition !== null && 'gradient' in condition) {
        bc.gradient[f] = finite(sample(condition.gradient, c, time, f), 'gradient on ' + name)
      } else {
        let v: Profile<number>
        if (typeof condition === 'object' && condition !== null && 'inletValue' in condition) {
          check(flux?.length === mesh.nFaces, 'inletValue requires face fluxes')
          if (flux[f] >= 0) continue
          v = condition.inletValue
        } else v = condition
        bc.fixed[f] = 1
        bc.value[f] = finite(sample(v, c, time, f), 'value on ' + name)
      }
    }
  }
  return bc
}
export function flowBoundary(mesh: Mesh, conditions: Boundaries, U: VectorField, time: number) {
  const velocity = axes.map(() => emptyBoundary(mesh)) as VectorBoundary
  const pressure = emptyBoundary(mesh)
  const normalFlux = new Float64Array(mesh.nFaces)
  const prescribed = new Uint8Array(mesh.nFaces)
  const outlet = new Uint8Array(mesh.references.length)
  const net = new Float64Array(outlet.length),
    through = new Float64Array(outlet.length)
  for (const name of Object.keys(conditions)) mesh.patch(name)
  for (const patch of mesh.patches) {
    const { name, type } = patch
    const bc = Object.hasOwn(conditions, name) ? conditions[name] : {}
    if (type === 'cyclic' || type === 'empty' || type.startsWith('symmetry')) {
      check(Object.keys(bc).length === 0, 'constrained patch ' + name + ' uses its mesh boundary type')
      if (type === 'cyclic') continue
    }
    const spec =
      type === 'empty' || type.startsWith('symmetry')
        ? 'slip'
        : (bc.velocity ?? (bc.pressure !== undefined ? 'zeroGradient' : 'noSlip'))
    check(
      (spec === 'zeroGradient') === (bc.pressure !== undefined),
      'use fixed pressure with zeroGradient velocity on ' + name,
    )
    for (let f = patch.startFace; f < patch.startFace + patch.nFaces; f++) {
      const a = mesh.owner[f],
        id = mesh.component[a],
        c = mesh.faceCenters[f],
        area = mesh.areaVectors[f]
      if (bc.pressure !== undefined) {
        pressure.fixed[f] = 1
        pressure.value[f] = finite(sample(bc.pressure, c, time, f), 'pressure on ' + name)
        outlet[id] = 1
        continue
      }
      prescribed[f] = 1
      if (type === 'empty') continue
      let u: Vec3
      if (spec === 'slip') {
        const cell = vectorAt(U, a)
        u = sub(cell, mul(area, dot(cell, area) / mesh.areas[f] ** 2))
      } else if (spec === 'noSlip') u = zero
      else {
        check(spec !== 'zeroGradient', 'pressure required on ' + name)
        u = vec(sample(spec, c, time, f), 'velocity on ' + name)
        normalFlux[f] = dot(u, area)
      }
      net[id] += normalFlux[f]
      through[id] += Math.abs(normalFlux[f])
      for (const d of axes) {
        const component = velocity[d]
        component.fixed[f] = 1
        component.value[f] = u[d]
        if (spec === 'slip') {
          const fraction = Math.max(0, 1 - (area[d] / mesh.areas[f]) ** 2)
          component.ownerFraction ??= new Float64Array(mesh.nFaces)
          component.ownerFraction[f] = fraction
          component.value[f] -= fraction * U[d][a]
        }
      }
    }
  }
  for (let i = 0; i < outlet.length; i++)
    check(
      outlet[i] || Math.abs(net[i]) <= 1e-10 * through[i] + 1e-14,
      'unbalanced prescribed flux in region ' + i + '; set an outlet pressure',
    )
  return { velocity, pressure, normalFlux, prescribed, outlet }
}
export type FlowBoundary = ReturnType<typeof flowBoundary>
