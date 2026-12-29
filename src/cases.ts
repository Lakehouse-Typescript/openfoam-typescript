import { boxMesh, Mesh, type BoxOptions, type PolyMesh } from './mesh.js'
import { check, count } from './math.js'
import type { SimulationOptions } from './simulation.js'

export const caseNames = ['cavity', 'convection', 'vortices', 'wake', 'duct', 'channel'] as const
export type CaseName = (typeof caseNames)[number]
/** n is the number of cells in the y direction. */
export function exampleCase(name: CaseName, n = 20): SimulationOptions {
  count(n, 'resolution', 4)
  const square = () => boxMesh({ nx: n, ny: n, size: [1, 1, 1 / n] })
  switch (name) {
    case 'cavity':
      return {
        mesh: square(),
        nu: 0.01,
        dt: 0.4 / n,
        scheme: 'linear',
        boundaries: { top: { velocity: [1, 0, 0] } },
      }
    case 'convection':
      return {
        mesh: square(),
        nu: 0.006,
        dt: 1 / n,
        heat: { diffusivity: 0.008 },
        initial: { temperature: 300 },
        buoyancy: { beta: 1 / 300, referenceTemperature: 300 },
        boundaries: { left: { temperature: 320 }, right: { temperature: 280 } },
      }
    case 'vortices': {
      const length = 2 * Math.PI
      return {
        mesh: boxMesh({ nx: n, ny: n, periodic: ['x', 'y'], size: [length, length, length / n] }),
        nu: 0.05,
        dt: 0.6 / n,
        scheme: 'linear',
        heat: { diffusivity: 0.025, scheme: 'linear' },
        initial: {
          velocity: ([x, y]) => [Math.sin(x) * Math.cos(y), -Math.cos(x) * Math.sin(y), 0],
          pressure: ([x, y]) => (Math.cos(2 * x) + Math.cos(2 * y)) / 4,
          temperature: ([x, y]) => 300 + 20 * Math.sin(x) * Math.sin(y),
        },
      }
    }
    case 'wake': {
      const mesh = boxMesh({
        nx: 3 * n,
        ny: n,
        size: [3, 1, 1 / n],
        keep: ([x, y]) => Math.hypot(x - 0.7, y - 0.48) > 0.145,
      })
      return {
        mesh,
        nu: 0.0015,
        dt: 0.32 / n,
        scheme: 'linear',
        maxCourant: 0.65,
        heat: { diffusivity: 0.0025 },
        initial: { velocity: [1, 0, 0], temperature: 290 },
        boundaries: {
          left: { velocity: [1, 0, 0], temperature: 290 },
          right: { pressure: 0, temperature: { inletValue: 290 } },
          bottom: { velocity: 'slip' },
          top: { velocity: 'slip' },
          obstacle: { temperature: 355 },
        },
      }
    }
    case 'duct':
      return {
        mesh: boxMesh({ nx: 2 * n, ny: n, nz: Math.ceil(n / 2), size: [2, 1, 0.5] }),
        nu: 0.04,
        dt: 0.25 / n,
        heat: { diffusivity: 0.025 },
        initial: { velocity: [0.5, 0, 0], temperature: 290 },
        boundaries: {
          left: { velocity: [0.5, 0, 0], temperature: 290 },
          right: { pressure: 0 },
          bottom: { temperature: 340 },
        },
      }
    case 'channel':
      return {
        mesh: boxMesh({ nx: 2 * n, ny: n, periodic: ['x'], size: [2, 1, 1 / n] }),
        nu: 0.001,
        dt: 0.35 / n,
        acceleration: [0.01, 0, 0],
        initial: { velocity: ([, y]) => [4 * y * (1 - y), 0, 0] },
        turbulence: { model: 'kEpsilon', k: 0.002, epsilon: 0.001 },
        heat: { diffusivity: 0.002 },
        boundaries: { bottom: { temperature: 320 }, top: { temperature: 280 } },
      }
    default:
      throw new RangeError('unknown example ' + String(name))
  }
}
export type CaseInput = Omit<SimulationOptions, 'mesh'> & { mesh: BoxOptions | PolyMesh }
export function createCase(input: CaseInput): SimulationOptions {
  check(input?.mesh && typeof input.mesh === 'object', 'expected case with a mesh')
  const { mesh, ...options } = input
  return { ...options, mesh: 'points' in mesh ? new Mesh(mesh) : boxMesh(mesh) }
}
