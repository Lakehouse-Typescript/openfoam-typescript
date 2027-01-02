# OpenFOAM TypeScript - Finite-volume CFD for fluid flow and heat transfer

Simulate incompressible flow and heat transport in Node.js or a browser. This independent TypeScript engine solves the Navier-Stokes equations on 2D and 3D finite-volume meshes. The library has zero runtime dependencies.

[Quick start](#run-locally) · [Install from source](#install-from-source) · [CLI](#command-line) · [Guide](https://github.com/Lakehouse-Typescript/openfoam-typescript/blob/main/GUIDE.md) · [Features](https://github.com/Lakehouse-Typescript/openfoam-typescript/blob/main/FEATURES.md) · [Numerical validation](GUIDE.md#validation) · [Ecosystem](https://github.com/Lakehouse-Typescript/lakehouse-ecosystem-docs) · [Apache 2.0](LICENSE) · [Notice](NOTICE)

![Heated wake with speed contours, streamlines and live solver diagnostics](examples/flow-lab.png)

## Run locally

Use Node.js 22 or later in the repository root.

```sh
npm ci
npm run demo
npm run viewer
```

The [demo](examples/demo.mjs) heats one side of a cavity and cools the other. It prints temperatures and vertical velocities, writes a ParaView file and a checkpoint to `build/demo`, then resumes the calculation.

Open `build/viewer.html` directly in a browser. The self-contained viewer starts with a computed wake. Select **Temperature** and **Run** to follow the thermal plume. Hover over a cell for its value. Select **Heated duct · 3D**, press **Apply & restart**, and move the depth slider to inspect a slice. **Export VTU** saves the entire volume.

## Solve a case

After `npm run build`, run this example as an ES module from the project directory.

```ts
import { Simulation, boxMesh, writeVTU } from 'openfoam-typescript'
import { writeFileSync } from 'node:fs'

const sim = new Simulation({
  mesh: boxMesh({ nx: 32, ny: 16, size: [2, 1, 0.05] }),
  nu: 0.02,
  dt: 0.01,
  initial: { velocity: [1, 0, 0], temperature: 290 },
  boundaries: {
    left: { velocity: [1, 0, 0], temperature: 290 },
    right: { pressure: 0 },
    bottom: { temperature: 340 },
  },
  heat: { diffusivity: 0.025 },
  turbulence: { model: 'wale' },
})

const { last } = sim.run({ endTime: 0.5 })
console.log(last.maxDivergence, last.heat?.imbalance)
console.log(sim.probe([1, 0.1, 0.025]))
writeFileSync('heated-channel.vtu', writeVTU(sim.mesh, sim.state))
```

The [typed channel example](examples/channel.ts) shows spatially varying inlet data. Choose laminar flow, Smagorinsky or WALE large-eddy simulation, or a two-equation k-epsilon closure.

## Command line

The installed command is `foam-ts`. In a checkout, run `npm run build` first. Use `node dist/cli.js --help` for solver options or `node dist/cli.js --version` to check the build.

```sh
node dist/cli.js examples
node dist/cli.js inspect wake --resolution 24
node dist/cli.js run convection --steps 50 --vtu build/hot.vtu --checkpoint build/hot.json
node dist/cli.js run convection --restart build/hot.json --steps 10 --probe 0.1,0.5,0
node dist/cli.js run examples/heated-channel.json --steps 30 --history build/history.jsonl
node dist/cli.js export cavity --steps 20 --out build/cavity
node dist/cli.js run build/cavity --steps 20 --vtu build/cavity.vtu
```

Use `examples` to list built-in cases. Start with `inspect` to check the mesh, then reuse the same resolution for the run and any restart.

## Install from source

### Run the local CLI

After `npm install` and `npm run build` in the repository root, use these commands to see the options and version for `foam-ts`.

```sh
npm run --silent cli -- --help
npm run --silent cli -- --version
```

### Test the npm archive

Pack the checkout and install the archive in a temporary project. The final command prints the version of `foam-ts` from that project.

```sh
npm install
app=$(mktemp -d)
npm pack --silent --pack-destination "$app"
npm --prefix "$app" install "$app"/*.tgz
"$app/node_modules/.bin/foam-ts" --version
```

## Verification

`npm test` runs the numerical and I/O regression suite. `npm run reference` checks grid refinement, turbulent decay and natural convection. With OpenFOAM tools on the path, `npm run test:openfoam` compares cavity, duct and heat-conduction fields directly with native solvers.

The [guide](GUIDE.md) covers units, boundary conditions, pressure references, solver tolerances, checkpoints and the supported OpenFOAM formats. Use `npm pack` for a local installable package.
