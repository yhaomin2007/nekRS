# Method 2 — turbulent bubbly sudden expansion

New standalone case based on `../bubblecolumn2new` (930b599), with no core
or other example modifications. Benchmark: Bel Fdhila air–water sudden
expansion, as simulated by Mimouni et al. (2009), §4.2,
[DOI 10.1155/2009/792395](https://doi.org/10.1155/2009/792395).
Further dispersion comparisons:
[Generalized Turbulent Dispersion Model, NURETH-16 (2015), §3.1.2](https://glc.ans.org/nureth-16/data/papers/13504.pdf);
[Ullrich (2017), chapter 6](https://tuprints.ulb.tu-darmstadt.de/server/api/core/bitstreams/114eff13-3bf7-4e54-89f2-9a2e3cb7ee9e/content).

**Development benchmark, not yet an experimentally validated solution.**
The reference uses a Reynolds-stress closure and measured inlet profiles.
This first implementation uses liquid k-tau, an approximate prescribed inlet
profile, no bubble-induced turbulence, no lift, no wall lubrication, no
interfacial pressure and no laminar dispersion. It retains the parent
Schiller–Naumann drag and constant Cvm=0.5 rather than claiming the exact
NEPTUNE_CFD closure set. No gas-phase RANS equations.

## Run

```bash
cd examples/bubbleSuddenExpansion
python3 make_mesh.py  # deterministic native RE2, no mesher/converter needed
nrsmpi bubbleSuddenExpansion 4
# Or ./run.sh 4 (automatically unpacks included mesh or generates it)
```

The repository includes the compressed native mesh `bubbleSuddenExpansion.re2.gz`;
`gzip -dk bubbleSuddenExpansion.re2.gz` is an alternative to regeneration.
Use the same NekRS v26 build as bubblecolumn2new. Mesh units are metres.
The default p=4, cubature p=8, BDF1, dt=1e-5 s, endTime=0.5 s is a
development run, not a converged statistical experiment. For initial
GPU smoke testing use dt=1e-6 and stopAt=numSteps/numSteps=100–1000,
then check actual gas CFL and explicit force/viscosity restrictions.
The k-tau source sinks and scalar diffusivities are implicit; TD and
stress correction are explicit. Reduce dt if needed. For statistics extend
the run over many flow-through times (roughly 0.8 s downstream at bulk
mixture velocity) after the transient, and check convergence in dt, h, p.

## Geometry / boundary IDs

- D1 = 0.05 m; D2 = 0.10 m; expansion at z=0.
- Inlet z=-0.02 m; outlet z=0.36 m (0.38 m computational domain).
  This placement is a reconstruction using the paper's cropped length and
  first measurement plane, not a claim that the exact outlet geometry was
  published.
- 21,828 conformal hexes; central square plus four O-grid sectors and the
  outer annulus. Quadratic midside curvature on circular rings.
- Axial and radial stretching including first downstream dz=0.4 mm and
  outermost radial thickness=0.25 mm. This is a starter wall-resolved mesh;
  verify actual y+ and refine for low-Re k-tau.
- ID 1: 204 inlet faces. Alpha=0.12; both phase velocities directed +z.
- ID 2: 396 outlet faces. Native pressure outlet, zero normal gradients of
  velocities/alpha/k/tau. Monitor recirculating outlet flow; no prescribed
  backflow phase conditions in this initial example.
- ID 3: 1608 no-slip wall/annular expansion shoulder faces; k=tau=0,
  zero-Neumann alpha. Both phase velocities zero at walls.
- Refine: `python3 make_mesh.py --refine 2 --output refined.re2`, then
  change [MESH] file. Refines each base interval in all three directions.

## Inlet / initial state

| Parameter | Value |
|---|---:|
| j_g | 0.30 m/s |
| j_l | 1.57 m/s |
| alpha_g | 0.12 |
| intrinsic mean U_g | 2.50 m/s |
| intrinsic mean U_l | 1.784090909 m/s |
| mean U_m | 1.87 m/s |
| assumed bubble diameter | 0.002 m |
| nominal Re based on j_l and D1 | 78,500 |
| k_l inlet | 0.0119358 m²/s² |
| tau_l inlet | 0.01755 s |

The inlet shape is max(0,1-(r/R1)^inletProfilePower), with wall precedence at
shared CG nodes, discretely normalized using the curved inlet area. Thus
Qg=alpha*Ug*area and Ql=(1-alpha)*Ul*area to prescribed accuracy. K and tau
are estimated from 5% turbulence intensity and length scale 0.07*D1, tapered
to zero at the rim. Fresh start uses uniform alpha and a continuous axial
core jet across the step, no flow in the annulus, and wall-tapered k/tau.
The existing field snapshot is retained on restart (must contain six
scalars); do not restart this case directly from a four-scalar bubblecolumn
file. For experimental validation, replace the assumed inlet profiles with
measured/digitized radial profiles (not included), preserve superficial
flow rates, and establish developed turbulence.

## Liquid turbulence implementation

Native scalar order: ALPHA, UGX, UGY, UGZ, K, TAU. Native velocity is
U_m=alpha U_g+(1-alpha) U_l. The case-local kernel adapts the native
RANSktau KTAU branch (not SST, no core modifications). It reconstructs
U_l=(U_m-alpha U_g)/(1-alpha), computes assembled strong gradients from U_l,
and replaces native mixture scalar advection for K and TAU by liquid
material advection. The native scalar solver handles div(D grad(phi));
the explicit correction -D/(1-alpha)*grad(alpha).grad(phi) restores
the normalized liquid-volume-weighted diffusion in the continuum.

nu_t=k*tau; D_k=nu_l+0.6*nu_t, D_tau=nu_l+0.5*nu_t. The k-tau source split
uses native KTAU constants beta*=0.09, beta=0.0708, gamma=0.52 and
cross-diffusion coefficient 0.125. k production is limited (native 10×
dissipation cap); the deviatoric strain and isotropic stress work account
for nonzero div(U_l), with negative production clipped. K/tau are projected
nonnegative before closure; raw minima are logged (not a conservative
positivity limiter). The k/tau advection uses assembled nodal gradients
rather than the gas cubature operator; this requires numerical convergence
checks. Gas-induced turbulence source terms are not present.

Liquid stress:
```
T_l = (1-a)*[(mu_l+rho_l*nu_t)*(grad(U_l)+grad(U_l)^T-2/3 I div(U_l))
             -2/3 rho_l*k I]
```
It is transformed along with gas stress using the parent analytic virtual
mass matrix. Native implicit mixture viscosity uses
rho_pressure*((1-a)*(mu_l/rho_l+nu_t)+a*mu_g/rho_g);
the explicit stress correction replaces the lagged approximation by the
transformed physical stress. This is an IMEX time split, not a monolithic
conservative phase stress solve. Keep mixtureViscousCorrectionEnabled=1
whenever turbulence is enabled. Gravity and parent drift stress remain.

## Turbulent dispersion (Lopez de Bertodano)

```
F_g = -C_TD rho_l k_l grad(a),   F_l=-F_g.
b=1-a, C=Cvm, Q=b rho_g+C(a rho_g+b rho_l).
S_g=b F_g/(a Q),   S_l=-(rho_g/rho_l) F_g/Q.
S_m=a S_g+b S_l.
```

All F are forces per mixture volume [N/m³]; S are accelerations. The code
applies S_g to the gas source and S_m to mixtureInterphaseAcceleration
before mixture-force assembly; does not put TD directly into alpha
diffusion. Equal/opposite force is preserved when transformed. For
a below alphaFloor the force is tapered by a/max(a,alphaFloor), and it
vanishes at either exactly absent phase endpoint. Q uses the parent
liquid denominator floor. This regularization is not a physical
near-pure-phase model. Use Timestep convergence.

Default C_TD=2 from the reference; use 1 as an additional literature
comparison. Setting turbulentDispersionEnabled=0 or coefficient=0 leaves
liquid turbulence active but disables TD. Setting turbulenceEnabled=0
disables nu_t, turbulence reaction and turbulent dispersion; K and TAU
remain transport scalars for consistent restart layout.

## Controlled striping tests

| Run | turbulenceEnabled | turbulentDispersionEnabled | C_TD | alpha diffusionCoeff |
|---|---:|---:|---:|---:|
| A | 1 | 0 | 0 | 1e-5 |
| B | 1 | 1 | 1 | 1e-5 |
| C default | 1 | 1 | 2 | 1e-5 |
| D | 1 | 1 | 1 | 0 |
| E | 1 | 1 | 2 | 0 |

Do separate runs/folders; leave alphaExplicitFilterStrength=0 and native
alpha regularization=none for a controlled comparison. Alpha clipping is
still ON, which can change total gas mass; the inherited validation output
tracks that change. The UG scalars retain the parent's small numerical
diffusion. No artificial turbulent diffusivity is added to alpha. The
physical dispersion term may improve stability without guaranteeing
well-posedness or absence of striping.

## Outputs / validation

- Standard checkpoint: velocity=U_m, pressure, scalar order
  alpha, ugx, ugy, ugz, k, tau.
- Separate gas/liquid checkpoint fields `ug`, `ul`.
- `radialProfiles.csv` at checkpoints: azimuthally averaged alpha, axial
  and radial liquid velocity, axial gas velocity, k, tau, nu_t; stations
  z≈-0.02, +0.07, +0.13, +0.18, +0.25, +0.32 m. Near-wall r/R=0.99,
  21 radii/24 azimuths; valid point count included. These are instantaneous
  azimuthal means, not time means. Average after transient; compare alpha
  and liquid velocity to literature curves. No experimental raw CSV included.
- Stability log: alpha extrema, max k/tau/nu_t/TD force, raw turbulence
  minima, actual max|div Um|, phase inlet flux Jg/Jl, gas CFL and drag lambda*dt.
- Parent validation diagnostics: phase-volume and mass balances, alpha
  clipping and conservative advection defects. A zero divergence target
  alone is not evidence of a converged projection.

## Offline checks

```sh
python3 make_mesh.py
python3 tests/test_mesh.py  # NumPy, RE2 readback, topology/curved Jacobian
python3 tests/test_kernels.py  # g++, actual pointwise OKL → serial C++
python3 tests/test_boundary.py # g++, actual boundary function
```

All three offline tests passed locally. They do NOT constitute a full
NekRS/OCCA JIT build, MPI/GPU smoke run, grid-convergence test, or
experimental validation; a NekRS executable was not available here.
