# Vaidheeswaran & Lopez de Bertodano (2017) — rectangular bubble plume

Independent Method 2 example derived from `../bubblecolumn2new` at
`930b599`. No NekRS core changes. Reference:
Vaidheeswaran, A. and Lopez de Bertodano, M., *Chemical Engineering Science*
160 (2017), 210–226, [DOI:10.1016/j.ces.2016.11.032](https://doi.org/10.1016/j.ces.2016.11.032),
section 5, Figures 8–16 (Vanga experiment). This is a **controlled physics
verification case**, not yet a complete reproduction of the Fluent LES.

## Run

The included `bubbleColumnVaidheeswaran2017.re2` is ready to use; no external
mesh conversion is required. Use the compatible Method 2 NekRS v26 build:

```sh
cd examples/bubbleColumnVaidheeswaran2017
nrsmpi bubbleColumnVaidheeswaran2017 4
```

The default is $j_g=2$ mm/s, IP ON, collision OFF, initially stationary water,
0.05 s inlet-alpha ramp, p=4, cubature order=8, dt=1e-5 s, endTime=2 s.
The updated default enables weak one-mode filters on alpha, UG, UM and
lagged gas pressure forcing; Vreman AV remains OFF.
For long-time statistics, extend endTime and collect at least 100 s of
post-transient data, as distinct from the short smoke test. The paper's
implicit Fluent time steps (1–8 ms) should **not** be copied directly into
this sequential explicit-source SEM algorithm. Check gas as well as mixture
CFL and perform timestep sensitivity before increasing dt.

## Mesh and boundary conditions

- x: 0–0.1 m, y: -0.01–0.01 m, z: 0–0.30 m, gravity in -z.
- Sparger: x=0.035–0.065 m, y=-0.005–0.005 m, z=0; area 3e-4 m².
- 20 x 4 x 60 conformal Cartesian hexes, 4800 elements, 5 mm element edge.
- Boundary ID 1: 12 faces, sparger. UG vertical Dirichlet, alpha Dirichlet,
  UM=alpha*UG (UL=0 at inlet).
- Boundary ID 2: 80 faces, top outlet. Zero-Neumann velocity and scalars,
  native pressure outlet treatment.
- Boundary ID 3: 2948 faces, all four vertical walls plus bottom outside
  the sparger. No-slip both phase velocities; zero-Neumann alpha.

The paper specifies the domain, sparger and gas superficial velocities, but
does not explicitly specify the separate inlet alpha/UG values and detailed
CFD wall/outlet conditions in section 5. These boundary choices are documented
assumptions for the Method 2 replication; the paper uses a more elaborate
near-wall model. The pressure variable is liquid bulk pressure, not p_g.

The midplane is now y=0 (the original 20 mm thickness and sparger area are
unchanged). The included .re2 and mesh generator use centered coordinates.
The usrdat2 hook also translates a legacy or custom mesh by its measured
global y midpoint, without scaling it. Use a fresh run when comparing the
centered coordinates; old field files may still contain unshifted geometry.

Regenerate the deterministic native mesh with standard-library Python:

```sh
python3 make_mesh.py
# Optional h-refinement: separate filename (change [MESH] file to use it).
python3 make_mesh.py --refine 2 --output bubbleColumnVaidheeswaran2017_h2.re2
```

The paper's 5, 2.5, 1.25 mm FV sizes are not identical to SEM resolution. At
p=4 this 5 mm element mesh has 1.25 mm mean within-element nodal spacing,
with nonuniform GLL spacing. Use p=2,4,6 etc. for a p study (set
cubaturePolynomialOrder >= twice polynomialOrder), and h-refinement at
fixed p for independent convergence. More resolution is not proof of
convergence by itself.

## Match the two gas injection rates

Change only `superficialGasVelocity` under [CASEDATA]:

| jg (m/s, column area) | Qg (m³/s) | Sparger flux (m/s) | alphaInlet for mean UG=0.3 m/s |
|---:|---:|---:|---:|
| 0.002 | 4e-6 | 0.0133333 | 0.0444444 |
| 0.006 | 1.2e-5 | 0.040 | 0.1333333 |

The UDF derives alphaInlet as jg*Acolumn/(Asparger*gasInletVelocity)
before compiling the boundary UDF. The nominal gas velocity 0.3 m/s is a
choice inherited from the existing case, not a reported experimental value.
The no-slip rim mask is normalized using the assembled numerical surface
integral, making the mean sparger UG equal to the configured gasInletVelocity
and the discrete prescribed Qg equal to the target (after the ramp). Peak
UG is slightly higher than the nominal mean. Actual flux and target flux
are printed in the stability monitor. Set superficialGasVelocity=0 to use
alphaInlet directly instead. Mesh area is validated at startup.

## Physical terms

| Option | Default | Meaning |
|---|---:|---|
| dragEnabled | 1 | drag |
| dragModel | 1 | 1 Ishii–Chawla paper Eq. (5)–(7); 0 inherited Schiller–Naumann |
| surfaceTension | 0.072 | N/m (assumed air-water value) |
| virtualMassEnabled | 1 | analytical VM |
| virtualMassCoefficient | 0.5 | Cvm |
| interfacialPressureEnabled | 1 | Eq. (16) |
| interfacialPressureCoefficient | 0.25 | Cp |
| bubbleCollisionEnabled | 0 | optional Eq. (36) |
| bubbleCollisionCoefficient | 1.8 | Ccoll; 0.18 also discussed in paper Appendix A |
| driftStressEnabled | 1 | required kinematic volume-average drift stress |

Air/water densities, viscosities and D_b=3 mm are in the par file.
Using rhoL=998.2, rhoG=1.2, muL=1e-3 and muG=1.8e-5 is an assumed
room-temperature air-water property set. For the initial comparisons lift,
wall lubrication, Sato bubble-induced viscosity and Smagorinsky LES are
not implemented; turbulent/laminar dispersion are also absent. For strict
comparison of Fig. 12/other measured statistics, those model differences
must be addressed. The inherited native UM viscosity approximation remains
default; mixtureViscousCorrectionEnabled=1 optionally corrects its base
acceleration to the volume-weighted transformed phase stresses.

### VM-coupled IP and collision

Let a=alpha, b=1-a, C=Cvm, w=UG-UL, Q=b*rhoG+C*(a*rhoG+b*rhoL).
The native pressure p is p_l. IP defines P_I=Cp*rhoL*|w|² and p_g=p_l-P_I.
In phase force density units:

    Fg_IP = a*grad(P_I)
    Fl_IP = P_I*grad(a)

Optional collision is a gas-phase stress divergence from Eq. (36),
not an equal-opposite drag force:

    chi = (2-a)/(2*b^3)
    Pc = Ccoll*rhoL*C^2*chi*a^3*|w|^2
    Fg_coll = -grad(Pc)
    Fl_coll = 0

The implementation uses the same analytic inversion as the parent case,
with fg=(Fg_IP+Fg_coll)/a and fl=Fl_IP:

    Sg = ((b+C*a)*fg + C*fl)/Q
    Sl = (C*a*fg + (rhoG/rhoL+C)*fl)/Q
    Sm = a*Sg+b*Sl

Both grad(|w|²) and grad(a) are assembled SEM strong gradients. For collision,
the product/chain rule in Eq. (37) is evaluated analytically after canceling
alpha in fg, avoiding division by zero as a -> 0. This is a pointwise
chain-rule approximation of the continuous stress divergence, not a
discrete conservative weak-stress operator. The parent alphaFloor protects
1-a denominators near the absent-liquid limit; neither the collision law nor
dispersed-bubble assumptions are appropriate for alpha near 1 (the stress
can be extremely large). Collision vanishes with Cvm=0. The same lagged
fields and VM coefficient are used for both sources; the additional terms
are explicit, added to gas acceleration and volume-weighted acceleration,
with no changes to the pressure mobility or conservative alpha advection.
The two IP phase forces sum to grad(a*P_I) in the continuum, and gas collision
adds -grad(Pc). Do not treat them as an equal-opposite interphase force.
See the parent README for the unchanged pressure, drift, drag IMEX and
transport algorithms. The inherited time splitting/nonconservative clipping
still need full-run validation.

## Controlled test matrix

Keep all other controls identical in paired runs. For each row use a fresh
case directory/run or explicitly remove startFrom and avoid mixing output.

| Run | superficialGasVelocity | IP | collision | alpha diffusionCoeff |
|---|---:|---:|---:|---:|
| L0 | 0.002 | 0 | 0 | 1e-5 |
| L1 (default) | 0.002 | 1 | 0 | 1e-5 |
| L2 | 0.002 | 1 | 0 | 0 |
| H0 | 0.006 | 0 | 0 | 1e-5 |
| H1 | 0.006 | 1 | 0 | 1e-5 |
| H2 | 0.006 | 1 | 1 | 1e-5 |
| H3 | 0.006 | 1 | 1 | 0 |

Initially retain low alpha numerical diffusivity 1e-5; the paper's
high-order bounded FVM scheme itself has numerical dissipation. In NekRS,
setting alpha diffusionCoeff=0 is an experiment, not a guarantee of
stability. For the original unfiltered matrix, set all four explicit filter
strengths to 0; native HPFRT remains disabled. No artificial
outlet damping (factor=1), alpha clipping retained with integrated correction
reported in validation CSV. Monitor alpha extrema, gas volume/flux balance,
clipping, gas CFL and large-scale plume deflection. Compare phase velocities,
time-averaged alpha and temporal spectra over matching time windows. If
local alpha exceeds about 26%, IP alone is predicted to lose hyperbolicity
in the paper's 1D inviscid approximation; try optional collision carefully
and perform timestep sensitivity. Retain collision OFF for the low-alpha
IP control. Do not interpret all unsteadiness as numerical stripes.

The startup modes remain: 0 axial profile (legacy), 1 initially gas-free
column with smooth inlet ramp, 2 uniform alphaInitial. The default starts
with alpha=0 and UG=UM=0. Restart fields take precedence over all startup
initializations; mode-1 ramp is based on absolute simulation time.

## Verification

Run:

```sh
python3 tests/check_mesh.py
python3 tests/analytical_virtual_mass.py
python3 tests/startup_conditions.py
python3 tests/short_wave_closures.py
```

The scripts independently verify the binary mesh and BC counts/areas, the
actual OKL pointwise kernels (compiled as serial C++), the 28 inherited VM
matrix cases, all three startup options and 126 IP/collision matrix cases,
Ishii–Chawla drag, padded offsets, dilute limit and GLL inlet normalization.
Full UDF/OCCA compilation, MPI/GPU case startup and quantitative comparison
with the paper require the actual NekRS v26 installation; no full
simulation has been run here.

## Optional Vreman (2011) artificial diffusion

Reference: A.W. Vreman, *Stabilization of the Eulerian model for
incompressible multiphase flow by artificial diffusion*, JCP 230 (2011)
1639–1651, [DOI:10.1016/j.jcp.2010.11.025](https://doi.org/10.1016/j.jcp.2010.11.025),
Eqs. (4), (5), (12), (23), (53), (70). This is a numerical regularization,
not turbulent dispersion or a physical collision closure.

For an initial paired experiment keep all current physics, inlet conditions,
mesh, dt, and scalar diffusion coefficients unchanged, then change only:

    [CASEDATA]
    vremanDiffusionEnabled = 1
    vremanCoefficient = 0.1
    vremanMomentumCorrectionEnabled = 1

(The keys already exist in the supplied par; edit them in place.) The default
is OFF to preserve previous solutions. Try Ceta=0.3 and 1.0 separately if the
neck instability persists; do not assume larger is better. The paper reports
that Ceta=0.1 stabilizes short waves but allows long waves in its example,
whereas Ceta=1 meets the uniform-flow theoretical bound. Those results do
not guarantee stability in this case. Keep the same IP/collision switches
for each comparison. Compare the onset time, plume neck, alpha extrema,
gas and volume CFL, clipping history and large-scale unsteadiness. The
monitor prints the maximum and volume mean of the *lagged added* eta
in m²/s. For a pure Vreman sensitivity study, subsequently reduce the
baseline alpha diffusion to a small positive value (e.g. 1e-8); avoid a
degenerate zero startup coefficient in the native Helmholtz solver.

### Mapping the drag coefficient

Let a=alpha, b=1-a, w=UG-UL, U=|w|, rhoM=b*rhoL+a*rhoG.
The existing gas drag force density is Fg=-a*Ki*w, with Ki=3*muL*CD*Re/(4*d^2).
Vreman uses Fg=-a*b*gamma*w, hence gamma=Ki/b and
hatGamma=(Ki+U*dKi/dU)/b at fixed a. His diffusivity is

    eta = Ceta*a*b*rhoM*U^2/hatGamma
        = Ceta*a*b^2*rhoM*U^2/(Ki+U*dKi/dU).

For Ishii–Chawla CD is independent of U at fixed a so the denominator is
2*Ki (analytically cancel U, set eta=0 at rest); for Schiller–Naumann
the tangent uses 24*(1+0.15*1.687*Re^0.687) or 0.88*Re times
3*muL/(4*d^2). The latter uses the local branch derivative; the original
piecewise drag law is unchanged. Both models make eta vanish at pure phase
endpoints. The usual alphaFloor guards b denominators.

Requires unmodified enabled gas and mixture drag (no cutoff, ramp, or slip
limiter) and subtractAlphaDiffusion=0. Ishii–Chawla requires nonzero gravity.
The coefficient is refreshed in the source callback from the same lagged
alpha, UG, UL as the other nonlinear terms. Alpha's native implicit
scalar coefficient becomes baseline diffusion (including existing outlet
ramp) + eta. Repeated property callbacks restore the baseline then re-add
the frozen eta; it is not accumulated or recomputed mid-step. No core
changes, no added Laplacian viscosity in UG or UM, no change to pressure
mobility or div(UM)=0.

### Consistent momentum contribution and VM extension

Write J=eta*grad(a), so the gas phase has a diffusive volume flux -J and
the liquid has +J. Their sum vanishes. Vreman's conservative phase-momentum
fluxes on the RHS are rhoG*UG tensor J and -rhoL*UL tensor J. Subtracting
the continuity terms gives the additional primitive forces per unit
phase volume:

    fg = rhoG*eta/a * (grad(a) dot grad) UG
    fl = -rhoL*eta/b * (grad(a) dot grad) UL

The code uses the existing alphaFloor in the phase-volume denominators.
The uncoupled primitive accelerations are ag0=fg/rhoG, al0=fl/rhoL. With
VM on, apply the case's existing phase force inversion (C=Cvm,
Q=b*rhoG+C*rhoM, with b floored only where the existing formulas do):

    ag = ((b+C*a)*fg+C*b*fl)/Q
    al = (C*a*fg+b*(rhoG/rhoL+C)*fl)/Q

The additional gas velocity source is ag. The UM source must also account
for the changing volume fractions in its time derivative. In continuum
notation the source is

    a*ag + b*al + w*div(J)
      = div(w tensor J) + a*(ag-ag0) + b*(al-al0).

This last expression is implemented with assembled strong SEM row-wise
divergences of the product flux and explicit phase acceleration changes.
With VM off the volume-momentum correction is exactly the conservative
added flux divergence rather than a discrete product rule. With VM on
this is an extension of Vreman's model using the case's physical
material-acceleration coupling, not a formulation proven stable in that
paper. The phase-volume sum remains unchanged. It does not prove discrete
energy or momentum conservation for the existing segregated, lagged SEM
scheme. The corrections apply to the *added eta* only, not the separate
baseline numerical diffusion. Alpha-only comparison is possible using
vremanMomentumCorrectionEnabled=0, but is not Vreman's consistent coupled
form. Existing scalar clipping and explicit physical-force splitting remain.

The conservation CSV now includes the paired phase-volume diffusive flux in
total mass flux, i.e. rhoL*UM+(rhoG-rhoL)*(a*UG-Dtotal*grad(a)), even
when Vreman AV is disabled. This corrects a prior diagnostic omission;
it changes no solved field in disabled mode.

    python3 tests/vreman_artificial_diffusion.py

The standalone regression compiles the actual OKL kernels as serial C++
and verifies drag tangents numerically, phase momentum fluxes, independent
dimensional VM matrix solutions, zero-VM limit, rest, pure phase endpoints,
and padded arrays. It does not run native MPI/GPU NekRS or verify stability
of the actual plume. The new coefficients and sources still require a
full NekRS v26 case run.

## High-order modal filters on all transported fields and pressure

The supplied par enables a mild highest-mode filter (0.005) for the
filter-only experiment. Vreman remains disabled. Use the following
independent controls in CASEDATA; zero strength disables that field's
filter (set all four to zero for the no-filter control):

    alphaExplicitFilterModes = 1
    alphaExplicitFilterStrength = 0.005
    gasVelocityExplicitFilterModes = 1
    gasVelocityExplicitFilterStrength = 0.005
    volumeVelocityExplicitFilterModes = 1
    volumeVelocityExplicitFilterStrength = 0.005
    pressureExplicitFilterMode = 0
    pressureExplicitFilterModes = 1
    pressureExplicitFilterStrength = 0.005

All use the existing tensor-product Legendre bubble basis. For each
coordinate the highest selected mode has amplitude factor 1-strength,
with quadratic taper across lower selected modes. Low polynomial modes,
including constant and linear fields, are unchanged. A 3D tensor product
can damp a mode in more than one coordinate. After filtering, use
mass-weighted CG assembly. These are not physically derived viscosity
models, and the bubble-basis alpha filter is not guaranteed to conserve
gas volume; alpha filtering and clipping corrections remain in the
conservation CSV.

- Alpha and all three UG scalars: filter solved scalar fields in postScalar
  once per scalar solve; restore Dirichlet values, then clip alpha and
  refresh phase properties. UG is filtered at the same point as alpha
  rather than modifying individual scalar solver histories.
- UM: add (F(UM)-UM)/dt to the explicit acceleration before the native
  momentum/pressure solve. For BDF1/EXT1 alone this has the per-step
  decrement of the direct filter; other time integrators do not give
  exactly the same damping. Never overwrite the projected UM with an
  unprojected filtered field.
- Pressure mode 0 (recommended): spatially filter a copy of the lagged P
  field for both strong and weak gas pressure gradients, leaving the
  native projection and stored pressure exactly as solved. Native pressure
  and its output are unfiltered in this mode. Pressure mode 1 instead
  filters the stored P once at the end of each completed step, restoring
  native pressure Dirichlet nodes from the unfiltered solution. It
  changes the discrete pressure-equation residual after the solve and
  the pressure history; next step re-solves P. In mode 1 the UG pressure
  gradient is not filtered a second time. Both modes are experimental.
  The existing separate temporal pressure-gradient filter remains OFF
  by default.

For BDF1 at dt=1e-5 s, a 0.005 damping fraction is already an effective
highest-mode relaxation rate of approximately 500/s per coordinate;
increase cautiously, e.g. 0.01 then 0.02. If dt changes, these strengths
are not invariant in physical time. Do not also activate native HPFRT
unless deliberately testing the combined effect. Keep Vreman off
initially and all other settings, including alpha baseline diffusion
and IP/collision, identical to the unfiltered control. Filter-only
options do not prove stability or physical convergence. In particular,
a localized short-wave instability of the continuum two-fluid model
can persist even with modal damping.

Run `python3 tests/modal_filters.py` to check the actual filter matrix
and tensor factors in serial C++. Full NekRS UDF compilation, GPU kernels,
MPI assembly and the stability of the plume require a separate solver run.
