# Simulation guide

[Project overview](README.md) · [Quick start](README.md#run-locally) · [CLI](README.md#command-line) · [Features](FEATURES.md)

[Start from a case](#start-from-a-case) · [Fields and units](#fields-and-units) · [Mesh and boundary conditions](#mesh-and-boundary-conditions) · [Numerical method](#numerical-method) · [Turbulence choices](#turbulence-choices) · [Conservation and output](#conservation-and-output) · [OpenFOAM interoperability](#openfoam-interoperability) · [Validation](#validation)

## Start from a case

```ts
import { Simulation, exampleCase, checkpoint, restart } from 'openfoam-typescript'

const options = exampleCase('cavity', 24)
const sim = new Simulation(options)
const result = sim.run({
  steps: 200,
  endTime: 2,
  steady: { velocity: 1e-6, minSteps: 10 },
  onStep(report) {
    if (report.step % 10 === 0) console.log(report.time, report.maxDivergence)
  },
})

const saved = checkpoint(sim)
const resumed = restart(options, saved)
console.log(result.reason, resumed.step().step)
```

`exampleCase(name, n)` sets the number of cells along y. `cavity` drives flow with the top wall. `convection` heats and cools opposite walls. `vortices` evolves a periodic Taylor-Green mode. `wake` masks cells to form a heated obstacle. `channel` uses a periodic pressure-gradient equivalent body force. `duct` resolves all three velocity components in a 3D volume.

`step()` advances one time level. `step(maxDt)` caps that step. `run(number)` takes a fixed number of steps. Pass an object to stop at the first of a step limit, absolute end time or steady criterion. The steady test compares maximum field changes per second with tolerances for velocity, temperature, eddy viscosity, k and epsilon. Omitted scalar tolerances inherit the velocity tolerance numerically. Set each tolerance in its own physical units for a quantitative study. The return value includes `performed`, `reason` and `last`.

A successful step replaces the state after all solves complete. A failed solve throws and leaves the previous state available. Treat mesh and state arrays as read-only during use. Checkpoints store numerical fields, oriented face fluxes, geometry, model name, step and time. Supply the original options and profile functions on restart. Matching geometry and model are checked before advancing.

## Fields and units

| Name | Meaning | SI units |
| --- | --- | --- |
| `mesh.centers[i]`, `mesh.volumes[i]` | Cell centroid and volume | m, m³ |
| `state.U[d][i]` | Cell velocity component, d = 0, 1, 2 | m/s |
| `state.p[i]` | Kinematic pressure, relative to a reference | m²/s² |
| `state.phi[f]` | Oriented volumetric face flux | m³/s |
| `state.T[i]` | Temperature | K |
| `nu`, `state.nut[i]`, `heat.diffusivity` | Kinematic viscosity, eddy viscosity, thermal diffusivity | m²/s |
| `state.k[i]`, `state.epsilon[i]` | Turbulent kinetic energy and dissipation per unit mass | m²/s², m²/s³ |
| `acceleration`, `heat.source` | Body acceleration and thermal source | m/s², K/s |
| `dt`, `state.time` | Maximum time step and current time | s |

Cell scalars accept a number, a cell array or a function of `(center, cell)`. A cell vector accepts a three-number tuple, three component arrays or a function returning a tuple. Use `vectorAt(state.U, i)` to get one velocity. `sim.probe([x,y,z])` returns the nearest cell center and its values. It also returns that cell's index for tracking the same location over time. Repeated probes on larger meshes reuse a spatial index. Equidistant centers resolve to the lowest cell index, including across mesh regions.

## Mesh and boundary conditions

```ts
import { boxMesh } from 'openfoam-typescript'

const mesh = boxMesh({
  nx: 40, ny: 20, size: [2, 1, 0.05],
  periodic: ['x'],
  map: ([x, y, z]) => [x, y * y, z],
  keep: ([x, y]) => Math.hypot(x - 1, y - 0.5) > 0.15,
})
console.log(mesh.volume, mesh.maxNonOrthogonality, mesh.patch('obstacle'))
```

Omit `nz` for a single layer with empty front and back patches. Set `nz` explicitly for 3D. The physical thickness affects volume integrals and the LES filter width. Box faces are named `left`, `right`, `bottom`, `top`, `front`, `back`. A mask produces an `obstacle` patch on the remaining fluid cells. The mask samples transformed logical cell centers. A curved body is represented by the retained cell faces.

For arbitrary cells, construct `new Mesh({ points, faces, owner, neighbour, patches })`. Use zero-based indices and the [OpenFOAM mesh convention](https://doc.cfd.direct/openfoam/user-guide-v13/mesh-description). List internal faces first, ordered outward from the lower-numbered owner to its neighbour. Boundary faces point out of the domain. Each patch has a name, type, startFace and nFaces. Cyclic patches also name their neighbourPatch. Pair corresponding faces in the same order with a constant translation.

The constructor checks edge multiplicity, orientation, area closure, signed volume, patch coverage and positive center-to-face distances. Use cell centers on opposite sides of each common face. Check the maximum nonorthogonality angle in degrees and perform mesh refinement for skewed cells.

Set `boundaries` by patch name. Ordinary patches default to stationary no-slip walls and insulated temperature.

| Setting | Effect |
| --- | --- |
| `velocity: [1, 0, 0]` | Prescribed velocity on an inlet or moving wall |
| `velocity: ([, y], t) => [4*y*(1-y)*Math.min(t,1), 0, 0]` | Ramped parabolic profile |
| `velocity: 'slip'` | Impermeable face with free tangential motion |
| `pressure: 0` | Fixed kinematic pressure with zero-gradient velocity |
| `temperature: 320` | Fixed temperature |
| `temperature: { gradient: 2 }` | Outward normal gradient of 2 K/m |
| `temperature: { inletValue: 290 }` | Prescribed inflow, zero-gradient outflow |

Profiles receive the face center, time and face index. The same scalar choices apply to k and epsilon. Mesh types `empty`, `cyclic`, `symmetry` and `symmetryPlane` supply their own conditions. Balance the prescribed normal flow in each sealed region or include a pressure opening. Each closed region has one pressure gauge. Set `pressureReference: { cell, value }` to select a datum in one of them.

## Numerical method

For a scalar q, `transportMatrix` integrates the equation below over each cell.

```text
∂q/∂t + div(U q) = div(Γ grad q) + source - sink q
```

An internal face contributes equal and opposite fluxes. Backward Euler handles time. Upwind convection is the default. Choose `scheme: 'linear'` for central interpolation on resolved flows, and choose `heat.scheme` separately. Linear convection can overshoot near steep gradients. Harmonic interpolation accounts for the two distances to a material interface. The pressure operator uses linear interpolation of the inverse momentum diagonal. A deferred gradient contribution accounts for nonorthogonal faces.

1. Assemble three momentum equations with the previous conservative flux. Include viscous stress, prescribed acceleration and optional Boussinesq acceleration `-gravity * beta * (T - referenceTemperature)`. The default gravity vector is `[0, -9.81, 0]`.
2. Predict velocity with the previous pressure gradient. PISO reconstructs the momentum contribution, corrects the collocated face flux for the previous time level, solves the pressure equation and updates flux and cell velocity. The [pressure-velocity coupling notes](https://doc.cfd.direct/notes/cfd-general-principles/pressure-velocity-coupling) describe this split. The temporal correction uses a [flux-normalized limiter](https://cpp.openfoam.org/v13/ddtScheme_8C_source.html).
3. Update the turbulence fields using the corrected flow. The next momentum equation uses molecular plus eddy viscosity, including a transposed gradient contribution for spatially varying eddy viscosity.
4. Transport temperature with the same corrected flux and effective diffusivity `alpha + nut / turbulentPrandtl`. The default turbulent Prandtl number is 0.85. The new temperature drives the next buoyancy calculation.

Set `correctors` for PISO iterations, default 2. `nonOrthogonalCorrectors` adds pressure passes, with defaults of 0 on orthogonal grids and 2 on skewed grids. Set `maxCourant` to cap the next time step using the previous face fluxes. The reported Courant number uses the new fluxes, so accelerating flow can briefly exceed the target.

Pressure uses PCG with diagonal incomplete Cholesky. Set `pressurePreconditioner: 'jacobi'` to compare. The transport solves use Jacobi-preconditioned BiCGStab. `linear` accepts `tolerance`, `absoluteTolerance` and `maxIterations`. The default relative tolerance is 1e-10. The solver checks the Euclidean norm of the true residual against the larger of the absolute target and the initial residual times the relative tolerance, with a floating-point roundoff allowance. Default absolute targets account for the integrated cell volume.

### Assemble a steady diffusion problem

```ts
import { boxMesh, scalarBoundary, transportMatrix } from 'openfoam-typescript'

const mesh = boxMesh({ nx: 32, ny: 2 })
const T = new Float64Array(mesh.nCells)
const boundary = scalarBoundary(mesh, { left: 340, right: 300 })
const A = transportMatrix(mesh, T, { diffusivity: 0.02, boundary })
const report = A.solve(T, { method: 'pcg' })
console.log(report.converged, T[0])
```

Omitting `dt` assembles a steady equation. `FvMatrix` stores the diagonal and right-hand side per cell and lower and upper entries per face. `constrain` eliminates a fixed unknown symmetrically. The lower-level API also exposes interpolation, Gauss gradients, face fluxes, divergence, diffusion stencils and Laplacians.

## Turbulence choices

| `turbulence.model` | Calculation | Defaults |
| --- | --- | --- |
| `laminar` | Molecular transport | Eddy viscosity zero |
| `smagorinsky` | Strain-based LES, νt = (Cs Δ)² √(2 S:S) | Cs = 0.17 |
| `wale` | Wall-adapting local eddy viscosity from the symmetric traceless square of the velocity gradient | Cw = 0.325 |
| `kEpsilon` | Transport equations for k and ε, νt = Cμ k²/ε | Cμ = 0.09, C1 = 1.44, C2 = 1.92, σk = 1, σε = 1.3 |

The LES filter width Δ defaults to the cube root of cell volume and accepts a constant `filterWidth`. The k-epsilon closure initializes k to 0.001 and epsilon to 0.0001. Supply positive initial fields through `turbulence.k` and `turbulence.epsilon`. Its production is νt times twice the squared strain norm. Destruction is implicit with a lagged ε/k ratio. Transported values have a 1e-14 positivity floor. Prescribed-velocity faces default to zero k and zero normal gradient for ε. Specify inlet k and ε for turbulent inflow. Wall treatment uses these scalar patch conditions. The [OpenFOAM model references](https://cpp.openfoam.org/v13/classFoam_1_1RASModels_1_1kEpsilon.html) and [WALE documentation](https://cpp.openfoam.org/v13/classFoam_1_1LESModels_1_1WALE.html) give background on the model families.

## Conservation and output

`last.maxDivergence` is the largest absolute cell sum of oriented face fluxes divided by cell volume, in s⁻¹. Use `state.phi` for continuity checks. `last.patchFlux` counts outward flow as positive. `last.kineticEnergy` integrates one half of speed squared over the domain. Multiply by constant density for joules. Heat rates use K m³/s. Multiply by constant volumetric heat capacity for watts. The heat imbalance is storage plus outward transport minus sources.

`writeVTU(mesh, state)` returns a VTK XML string with full polyhedron geometry and cell data. `--vtu build/flow.vtu --every 10` also writes numbered frames. `--history build/log.jsonl` records each completed step. `--probe x,y,z` adds the nearest cell to the final CLI report. `--restart` reads a checkpoint associated with the supplied case.

The viewer runs the solver in a local worker. Its initial wake comes from 290 computed steps. Reset restores the original fields. The color legend tracks the visible slice. Streamlines follow the instantaneous in-plane velocity. Turn on **Cell edges** to see piecewise constant values. Pressure is kinematic, and displayed vorticity is the z component of curl U.

## OpenFOAM interoperability

The interchange functions accept and return maps of relative case paths to text, so the same API works in a browser. Use expanded [ASCII OpenFOAM files](https://doc.cfd.direct/openfoam/user-guide-v13/basic-file-format) with explicit patch names, numeric dimensions and uniform or nonuniform field lists.

- `readFoamMesh` and `writeFoamMesh` use points, faces, owner, neighbour and boundary under `constant/polyMesh`.
- `readFoamField(text, mesh, 'vector')` and the `'scalar'` overload read cell fields. `writeFoamFields(sim)` samples the current fields and patch profiles at the snapshot time.
- `readFoamCase(files, '0')` loads U and kinematic p with Newtonian nu, or T with DT for laplacianFoam. An optional T field alongside U and p uses alpha. The reader uses deltaT, selected PISO settings and Gauss upwind or linear momentum convection. Specify run length separately. For other model families, load mesh and fields individually and supply TypeScript solver settings.
- `writeFoamCase(sim, steps)` creates an icoFoam case for unforced laminar isothermal flow, or a laplacianFoam case for stationary, source-free conduction with constant thermal diffusivity. Both use fixed time steps and snapshot patch values. Use a checkpoint to preserve the exact time-level face flux and evolving turbulence state.
- Generate a `polyMesh` with a mesher before loading a case. Expand dictionary directives and convert binary data to ASCII in the source installation.

## Validation

Run these checks locally after `npm ci`.

| Command | Coverage |
| --- | --- |
| `npm test` | Mesh, operators, conservation, boundary conditions, solver error handling, coupled simulations, restart and CLI |
| `npm run reference` | Analytical and published benchmarks with refinement |
| `npm run test:openfoam` | Native blockMesh, checkMesh, icoFoam and laplacianFoam on the path |
| `npm run typecheck` | Library and strict example consumer |
| `npm run test:package` | Local tarball installed offline in a fresh directory |
| `npm run test:viewer` | Offline Chromium controls and downloads. Install the browser with `npx playwright install chromium` |
| `npm run bench` | Jacobi and incomplete Cholesky pressure timings and iteration counts |

The [reference script](scripts/reference.mjs) checks errors across three resolutions or time steps. For the natural-convection square, the reported number is the total advective and conductive heat flow through the vertical midplane divided by the pure conduction rate. [De Vahl Davis, Table V](https://doi.org/10.1002/fld.1650030305) gives 2.243 at Ra = 10,000 and Pr = 0.71.

| Quantity | Coarse | Medium | Fine |
| --- | ---: | ---: | ---: |
| Plane Poiseuille velocity RMS error, 8 / 16 / 32 cells across | 0.015619 | 0.003905 | 0.000976 |
| Taylor-Green x velocity RMS error at 0.1 s, 8² / 16² / 32² | 0.012599 | 0.004327 | 0.000998 |
| Taylor-Green thermal RMS error, K | 0.002517 | 0.000649 | 0.000172 |
| Homogeneous ε decay absolute error at 1 s, 10 / 20 / 40 steps | 3.83e-5 | 1.91e-5 | 9.54e-6 |
| Midplane Nusselt number, 12² / 24² / 48² | 2.39784 | 2.28213 | 2.25384 |

The [native comparison](scripts/openfoam.mjs) uses independent OpenFOAM executables. It also imports a graded, sheared 48-cell blockMesh grid and checks continuity. One run against OpenFOAM v1912 gave the following results. The metrics describe these meshes, settings and time horizons. For a new case, check time and grid convergence, conservation and a reference quantity of interest.

| Case | Cells | Steps | Field comparison |
| --- | ---: | ---: | --- |
| Moving lid | 256 | 20 | Relative L2 errors of 3.55e-12 in U and 1.78e-12 in p |
| 3D duct | 288 | 10 | Relative L2 errors of 1.31e-7 in U and 3.60e-7 in p |
| Wall heating | 128 | 15 | Maximum absolute temperature error of 5.62e-10 K |
