# Rubber Vulcanization: Heat Transfer and Cure Kinetics

Numerical simulation of the **vulcanization process** in rubber molds, coupling the heat equation with a cure kinetics reaction term. The project solves the coupled PDE–ODE system on 2D domains using an implicit Crank–Nicolson scheme, then extends to arbitrary 3D geometries via signed distance fields (SDFs).

This is a numerical methods / scientific computing project, combining theoretical derivations (non-dimensionalization, consistency and stability analysis) with Python implementations and convergence studies.

## Physical Model

The governing equation is the heat equation with a reaction source term from cure kinetics:

ρ c_p ∂T/∂t = k ΔT + ρ H_r ∂α/∂t

where T is temperature, α ∈ [0, 1] is the degree of cure, and ∂α/∂t follows an Arrhenius-type kinetic law that activates only above a threshold temperature T_s.

After non-dimensionalization, the system is governed by three dimensionless parameters:
- **β = H_r / (c_p (T_m − T_0))** — ratio of reaction enthalpy to sensible heat
- **γ = hL/k** — Biot number (convective vs. conductive heat transfer at the boundary)
- **ζ = A·t_diff** — reaction-to-diffusion time scale ratio

with Robin-type boundary conditions −∂u/∂n = γu.

## Topics Covered

1. **Non-dimensionalization** of the coupled heat + cure system, identifying the three governing dimensionless parameters.

2. **Crank–Nicolson scheme in 2D** for the pure heat equation
   - Derivation of the 5-point discrete Laplacian and the implicit time-stepping
   - Consistency analysis via Taylor expansion (second-order in space and time)
   - Von Neumann stability analysis showing A-stability
   - Ghost-point treatment of Robin boundary conditions

3. **Implementation as a sparse linear system**
   - Grid is flattened row-wise into a vector U ∈ ℝ^((N+1)²)
   - Step matrix built as (I − k/(2h²)·T) U^(n+1) = (I + k/(2h²)·T) U^n
   - Solved at each time step with sparse linear algebra

4. **Verification via convergence studies** — empirical order of convergence (EOC) in both space and time against a high-resolution reference solution.

5. **Cure kinetics via operator splitting**
   - Heat equation solved first, then cure-kinetic ODE advanced on the updated temperature field
   - Tracking of maximum temperature and center-point cure progression over ~24 hours

6. **Extension to arbitrary 3D geometries**
   - 7-point stencil for the 3D Laplacian
   - Stencil variants for boundary points with 1, 2, or 3 missing neighbors (incorporating Robin BC)
   - **Signed distance field (SDF)** approach: geometry defined implicitly (torus in the example), with every grid point classified as interior or exterior by the sign of the SDF
   - Enables simulation on complex shapes without explicit meshing

## Key Implementations

| Function | Purpose |
|---|---|
| `matrix_T(N, h)` | Builds the 2D Laplacian stencil matrix with Robin BC ghost points |
| `solver(Tmat, k, h, source_term, MaxTime)` | Crank–Nicolson solver, with or without cure-kinetics source term |
| `compute_EOC(...)` | Empirical order of convergence in space and time |
| `build_sdf(N, sdf_fn)` | Discretizes an arbitrary 3D shape via signed distance field |
| `PlotTemp`, `PlotCure`, `plot_maxT`, `plot_temp_voxel`, `plot_cure_voxel`, `plot_cure_delta_voxel` | Visualization of temperature and cure fields in 2D and 3D |

## Selected Findings

- Crank–Nicolson is A-stable and achieves second-order convergence in both space and time, confirmed empirically via EOC tables.
- With cure kinetics enabled, temperature rises faster than in pure diffusion due to the exothermic reaction, showing a clear early peak before settling toward the mold temperature T_m.
- The center of the mold reaches ~90% cure around 24 hours in the reference simulation.
- For coarse time steps, the maximum-temperature curve oscillates — the implicit solver overshoots and corrects; refining the time grid removes this.
- In the 3D torus geometry, both temperature and cure develop faster near the surface than in the bulk, consistent with the Robin boundary condition drawing heat in from the mold wall.

## Requirements

```
numpy
scipy
matplotlib
```

## Usage

Open `Prosjekt__1_.ipynb` in Jupyter and run the cells top to bottom. The notebook is self-contained: each task (1–4) builds on the previous, with theory in markdown cells and implementations + plots in code cells. Task 4 (3D) is the most computationally expensive — consider reducing `N` or `MaxTime` for a faster first run.

## Files

```
.
└── Prosjekt__1_.ipynb   # main notebook (Tasks 1–4)
```

## Notes

- All domains use Robin boundary conditions −∂u/∂n = γu, representing convective heat exchange with the surrounding mold.
- The splitting scheme (heat step → cure step) is first-order accurate overall; the dominant error in the combined simulation comes from the splitting, not the Crank–Nicolson solver itself.
- In 3D, the boundary stencils for 1, 2, and 3 missing neighbors are derived by applying the Robin condition along each missing direction independently — this works because the SDF locally gives the outward normal direction.
- Derivations of consistency, von Neumann stability, and the ghost-point formulas are included as markdown cells alongside the code.
