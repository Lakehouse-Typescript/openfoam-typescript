# Feature map

[Project overview](README.md) · [Quick start](README.md#run-locally) · [CLI](README.md#command-line) · [Guide](GUIDE.md)

| Area | Implementation | Example or check |
| --- | --- | --- |
| Mesh | Polyhedral cells, oriented polygon faces, signed volumes, geometric and topological closure, connected regions | [Mesh tests](test/mesh.test.mjs) |
| Grid construction | 2D extrusions, 3D boxes, coordinate transformations, cell masks, matching translation-periodic faces | [Six cases](src/cases.ts) |
| Finite volume | Cell and face interpolation, Gauss gradients, divergence, Laplacian, harmonic diffusivity, nonorthogonal correction | [Operators](src/finite-volume.ts) |
| Momentum | Transient incompressible Navier-Stokes, backward Euler, PISO correctors, body forces and collocated flux correction | [Flow solver](src/simulation.ts) |
| Linear algebra | Face-addressed sparse matrices, PCG with diagonal incomplete Cholesky or Jacobi, Jacobi-preconditioned BiCGStab | [Linear solver](src/matrix.ts) |
| Boundary data | Fixed profiles, moving and stationary walls, slip, symmetry, pressure openings, normal gradients and scalar inflow reversal | [Channel](examples/channel.ts) |
| Turbulence | Smagorinsky and WALE subgrid viscosity, transported k and epsilon, eddy heat diffusivity | [Turbulence](src/turbulence.ts) |
| Temperature | Conduction, advection, spatial diffusivity, sources, Boussinesq buoyancy and heat budgets | [Conduction](examples/conduction.json) |
| Monitoring | Courant control, residuals, steady criteria, patch flow, maximum cell divergence, probes, temperature and kinetic energy | [Simulation tests](test/simulation.test.mjs) |
| Interchange | ASCII polyMesh, scalar and vector fields, icoFoam flow and laplacianFoam conduction, VTU polyhedra, JSON restart | [I/O tests](test/io.test.mjs) |
| Local viewer | Worker-based stepping, depth slices, cell values, speed, temperature, pressure, vorticity, eddy viscosity and streamlines | [Viewer](viewer/) |
| Verification | Analytical refinement, coupled cavity heat transfer, native OpenFOAM comparisons and offline package installation | [Validation](GUIDE.md#validation) |

## Scope

The engine targets fixed meshes and single-phase Newtonian flow with constant reference density and molecular viscosity. Temperature couples to momentum through the Boussinesq approximation. The k-epsilon model uses explicit patch data and a simple near-wall treatment. LES and RANS examples illustrate the closures. For quantitative turbulence studies, select boundary data and grid spacing appropriate to the flow and verify against measurements.

The library owns the numerical solve. OpenFOAM exchange focuses on expanded ASCII mesh and field files, laminar case controls and static boundary snapshots. The browser viewer runs the bundled examples. The library and CLI accept custom meshes and cases.

[Quick start](README.md) · [Guide](GUIDE.md)
