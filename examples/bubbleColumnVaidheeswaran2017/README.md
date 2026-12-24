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
0.05 s inlet-alpha ramp, p=4, cubature order=8, dt=1e-5 s, endTime=4 s.
The default includes Tomiyama lift, Sato bubble-induced viscosity,
Smagorinsky LES, the geometric near-wall cutoff and VM-consistent phase
stresses. Native NekRS HPFRT on alpha, UG and UM is retained; pressure is
unfiltered and Vreman AV remains OFF.
For long-time statistics, extend endTime and collect at least 100 s of
post-transient data, as distinct from the short smoke test. The paper's
implicit Fluent time steps (1–8 ms) should **not** be copied directly into
this sequential explicit-source SEM algorithm. Check gas as well as mixture
CFL and perform timestep sensitivity before increasing dt.

## Mesh and boundary conditions

- x: 0–0.1 m, y: -0.01–0.01 m, z: 0–0.60 m, gravity in -z.
- Sparger: x=0.035–0.065 m, y=-0.005–0.005 m, z=0; area 3e-4 m².
- 20 x 4 x 120 conformal Cartesian hexes, 9600 elements, 5 mm element edge.
- Boundary ID 1: 12 faces, sparger. UG vertical Dirichlet, alpha Dirichlet,
  UM=alpha*UG (UL=0 at inlet).
- Boundary ID 2: 80 faces, top outlet. Zero-Neumann velocity and scalars,
  native pressure outlet treatment.
- Boundary ID 3: 5828 faces, all four vertical walls plus bottom outside
  the sparger. No-slip both phase velocities; zero-Neumann alpha.

**Outlet-backflow sensitivity test:** the original 0.30 m paper domain is
extended to 0.60 m by appending 60 identical 5 mm element layers. The
original lower half is unchanged and the former outlet at z=0.30 m is
now an internal plane. This is not the original-height benchmark, and
extension may delay/reduce backflow rather than eliminate it. Start from
a fresh solution (the old 4800-element checkpoint cannot be directly
restarted on the 9600-element mesh).

The paper specifies the domain, sparger and gas superficial velocities, but
does not explicitly specify the separate inlet alpha/UG values and detailed
CFD wall/outlet conditions in section 5. These boundary choices are documented
assumptions for the Method 2 replication; the paper uses near-wall averaging; the geometric part is implemented
below, while the resolved no-slip walls are retained. The pressure variable is liquid bulk pressure, not p_g.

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
# Original paper height, for a controlled comparison (also restore ramp below).
python3 make_mesh.py --height 0.30 --output bubbleColumnVaidheeswaran2017_H030.re2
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

The default par retains only the benchmark physical controls and required
numerical settings. Old inlet-pressure masking, drag limiting/ramping,
velocity clipping, diffusion subtraction and Vreman AV
options have been removed from the supplied par; their inactive defaults
are explicit in Parameters for backward compatibility with older runs.

| Model | Default | Reference |
|---|---:|---|
| Ishii–Chawla drag | on | Eqs. (5)–(7) |
| Virtual mass | Cvm=0.5 | Eqs. (14)–(15) |
| Interfacial pressure | Cp=0.25 | Eq. (16) |
| Bubble collision | off (low jg); Ccoll=1.8 | Eq. (36) |
| Auton/Tomiyama lift | on | Eqs. (8)–(13) |
| Sato bubble-induced viscosity | CBI=0.6 | Eq. (19) |
| Smagorinsky shear-induced LES | Cs=0.1 | Eq. (18) |
| Geometric near-wall cutoff | on | companion JFE paper, Eq. (24) |
| VM-consistent phase stresses | on | Method 2 phase inertia inverse |

Air/water densities, viscosities, surface tension and D_b=3 mm are in the
par file. The property values are an assumed room-temperature air-water
set. Turbulent dispersion is explicitly neglected in the paper, and
neither it nor laminar dispersion nor Antal wall lubrication is added here.
The paper's near-wall treatment is not fully reproducible in this resolved
wall LES: see the near-wall section below.

### Lift and turbulence closures

Let a=alpha, b=1-a, C=Cvm, w=UG-UL, Q=b*rhoG+C*(a*rhoG+b*rhoL).
The liquid velocity gradient is assembled on the SEM mesh. For the lift
law as written in the reference, use molecular liquid viscosity for Re,
and the deformed-bubble Eotvos number:

    Eo = |g|*(rhoL-rhoG)*Db^2/sigma
    Dh = Db*(1+0.163*Eo^0.757)^(1/3)
    Eop = |g|*(rhoL-rhoG)*Dh^2/sigma
    f(Eop) = 0.00104*Eop^3-0.0159*Eop^2-0.0204*Eop+0.474
    CL = min(0.288*tanh(0.121*Re), f(Eop))
    Fg_lift = -a*rhoL*CL*(w cross curl(UL))
    Fl_lift = -Fg_lift

The intended case is 3 mm air-water bubbles; Eq. (9) is used as stated in
the reference, not a generalized Tomiyama model for arbitrary bubble sizes.
For fg=Fg_lift/a, the normalized VM-inverted accelerations are

    Ag_lift = b*fg/Q
    Al_lift = -a*(rhoG/rhoL)*fg/Q
    Am_lift = a*Ag_lift+b*Al_lift

Liquid effective viscosity follows Eqs. (17)–(19):

    S = (grad(UL)+grad(UL)^T)/2
    |S| = sqrt(2*S:S)
    nuBIT = CBI*a*Db*|w|
    nuSGS = (Cs*Delta)^2*|S|
    nuL_eff = muL/rhoL + nuBIT + nuSGS

The paper uses an FV filter width. For SEM choose Delta=V_element^(1/3)/p
where p is the polynomial degree, mass-weighted at shared GLL nodes.
For the original 5 mm Cartesian elements at p=4, Delta=1.25 mm. This is
a documented SEM filter-width choice, not a claim of equivalent FV/SEM
resolution. The solver prints the min/max Delta at startup and the maxima
of nuBIT, nuSGS and nuL_eff at the stability-monitor interval.

The three enable flags and two turbulence coefficients can be adjusted
independently for controlled closure comparisons. The viscosity terms act
in momentum; they are NOT directly added to the alpha diffusivity.

### VM-consistent phase stress and implicit UM splitting

The physical liquid and gas shear stresses are evaluated from the
reconstructed respective phase velocities:

    T_l = b*rhoL*nuL_eff*(grad(UL)+grad(UL)^T-(2/3)*div(UL)*I)
    T_g = a*muG*(grad(UG)+grad(UG)^T-(2/3)*div(UG)*I)
    F_l = div(T_l)
    F_g = div(T_g)
    f_g = F_g/a
    f_l = F_l/b
    A_g = ((b+C*a)*f_g+C*b*f_l)/Q
    A_l = (C*a*f_g+b*(rhoG/rhoL+C)*f_l)/Q
    A_m = a*A_g+b*A_l

The same analytical inertia inverse is used for both phase stresses;
denominator floors are applied at absent-phase limits. UG is advanced
with the transformed physical stress and existing separate implicit scalar
numerical diffusion. UM uses a positive native implicit stress coefficient
matching the frozen-alpha, common-velocity limit of the transformed stresses:

    muL_eff = rhoL*nuL_eff
    nu_common = (a*(b+C)*muG+b*(C+b*rhoG/rhoL)*muL_eff)/Q
    mu_native = rho_pressure*nu_common

The native stress formulation is active through variableViscosity. At
the lagged source time, subtract the native base acceleration and add the
full transformed phase stress acceleration:

    S_m,stress = A_m - div(mu_native*(grad(UM)+grad(UM)^T))/rho_pressure

The base tensor uses prescribed div(UM)=0, matching the native stress
formulation. The implicit native viscosity acts on the updated UM. The
phase stress divergences and subtraction use assembled strong SEM operators,
not exactly the native weak Helmholtz operator, so this remains a
first-order lagged split rather than an exact discrete block implicit
phase-stress solve. The explicit parts still impose a timestep restriction.
The property callback refreshes coefficients after the scalar solve as in
the existing Method 2 sequence.

### Near-wall averaging

The companion paper is Vaidheeswaran et al., *New Two-Fluid Model Near-Wall
Averaging and Consistent Matching for Turbulent Bubbly Flows*, J. Fluids
Eng. 139(1), [DOI:10.1115/1.4034327](https://doi.org/10.1115/1.4034327).
Its spherical-bubble geometric cutoff is yc=1.67 Rb=0.835 Db
(Eq. 24); lift and Sato viscosity are omitted within that layer, instead
of using a wall lubrication force. The local distance to the nearest of
the four vertical walls is calculated on the centered Cartesian mesh.
For Db=3 mm, yc=2.505 mm. This hard cutoff applies only to lift and BIT,
not SGS, molecular stress, drag, virtual mass or alpha. The lower sparger
and top outlet are not included in the vertical-wall mask.

The companion article also discusses a two-phase logarithmic wall function
for a k-epsilon RANS model and reconstruction of the physical near-wall
void profile. These are NOT implemented in this resolved-wall SEM LES;
the averaged alpha is transported, and the previous no-slip phase
velocities / zero-Neumann alpha conditions are retained. The abrupt model
cutoff is intentional for fidelity to the geometric prescription and may
itself need a resolved layer or a separately documented smooth sensitivity
test in a high-order method.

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

## Outlet momentum and alpha diffusion sponges

The default case includes a numerical outlet sponge to reduce the velocity
gradients/CFL excursions when the plume first encounters the open outlet.

    zRampBottom = 0.58
    zRampTop = 0.59
    outletDampingFactor = 100

For s = clamp((z-zRampBottom)/(zRampTop-zRampBottom),0,1),
the local multiplier is F = 1+(outletDampingFactor-1)*s^2*(3-2*s).
Thus F=1 in the interior, rises smoothly from z=0.58 to 0.59 m,
and is constant at 100 from z=0.59 to the outlet at z=0.60 m.

For the original 0.30 m mesh, set [MESH] file to the H030 mesh and
restore zRampBottom=alphaRampBottom=0.28 and
zRampTop=alphaRampTop=0.29 (or disable both sponges).

The sponge multiplies the positive native implicit UM dynamic viscosity
and the implicit UGX/UGY/UGZ scalar numerical diffusivities. With the
supplied UG diffusionCoeff=1e-5 m^2/s, the plateau is 1e-3 m^2/s.
The physical phase stresses and their VM transformation are unmodified:
the explicit UM stress correction subtracts the unramped base stress
only, leaving the extra implicit numerical viscosity in the solve.
ALPHA now has an independently adjustable numerical diffusion sponge:

    alphaRampBottom = 0.58
    alphaRampTop = 0.59
    alphaDampingFactor = 100

The same smoothstep ramp is applied to ALPHA's original .par diffusionCoeff:
Dalpha(z)=Dalpha_base*Falpha(z). With the supplied base 1e-5 m^2/s,
this gives 1e-5 below z=0.58, 5.05e-4 at z=0.585, and 1e-3
from z=0.59 to the outlet. NekRS solves the variable-coefficient
div(Dalpha(z)*grad(alpha)) term implicitly; no explicit diffusion
source or gradient-of-coefficient approximation is added. Each callback
restores the original coefficient before applying the ramp, so the factor
does not accumulate. A zero base coefficient stays zero. If alpha ramp
locations are omitted, they inherit the momentum ramp locations; absent
alphaDampingFactor defaults to 1 for compatibility with old .par files.

If the instability first appears near the former outlet (z=0.30), before
the plume reaches the new sponge, try alphaRampBottom=0.28 and
alphaRampTop=0.30 without moving the momentum sponge. This deliberately
adds diffusion over the extension and the last 0.02 m of the original
domain; it is a separate sensitivity test, not the default.

The pressure mobility, drag, lift, collision and SGS/BIT closures are
unchanged; Vreman AV remains off. The gas-flux validation uses the actual
ramped alpha diffusion coefficient. These are numerical treatments, not
physical dispersion/viscosity models or changes to outlet BCs. Set
alphaDampingFactor=1 to disable alpha damping alone, and both damping
factors=1 to disable both sponges. Test the sensitivity of the upstream
plume statistics to the strength and placement; stabilization remains
to be verified.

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
stability. For the original unfiltered matrix, set regularization = none
in all five velocity/scalar sections. For a no-sponge reference comparison,
set outletDampingFactor=alphaDampingFactor=1. Alpha clipping is retained with integrated correction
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
python3 tests/paper_les_closures.py
python3 tests/outlet_sponge.py
```

The scripts independently verify the binary mesh and BC counts/areas, the
actual OKL pointwise kernels (compiled as serial C++), the 28 inherited VM
matrix cases, all three startup options and 126 IP/collision matrix cases,
Ishii–Chawla drag, padded offsets, dilute limit and GLL inlet normalization.
The paper LES test verifies Tomiyama lift signs, near-wall suppression, Sato
and Smagorinsky viscosities, native common-velocity coefficient and both
VM-transformed stress loads against independent 2x2 dimensional matrix
inversion (288 combinations plus pure-phase/rest checks).
Full UDF/OCCA compilation, MPI/GPU case startup and quantitative comparison
with the paper require the actual NekRS v26 installation; no full
simulation has been run here.

## Legacy optional Vreman (2011) artificial diffusion (off; not in default par)

Reference: A.W. Vreman, *Stabilization of the Eulerian model for
incompressible multiphase flow by artificial diffusion*, JCP 230 (2011)
1639–1651, [DOI:10.1016/j.jcp.2010.11.025](https://doi.org/10.1016/j.jcp.2010.11.025),
Eqs. (4), (5), (12), (23), (53), (70). This is a numerical regularization,
not turbulent dispersion or a physical collision closure.

For a separate legacy sensitivity experiment add the following options manually;
keep all current physics, inlet conditions,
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

## Native NekRS high-pass filter relaxation (HPFRT)

The supplied par uses the native NekRS v26 regularization operator
independently in [FLUID VELOCITY], [SCALAR ALPHA], [SCALAR UGX],
[SCALAR UGY] and [SCALAR UGZ]:

    regularization = hpfrt+nmodes=1+scalingCoeff=500

The one-mode native high-pass relaxation acts through the existing
explicit velocity and scalar RHS assembly, not by replacing the
completed fields. The rate 500/s is a case-specific starting value
(not a NekRS default): dt*scalingCoeff = 0.005 at dt=1e-5 s.
This is not identical to the former custom tensor filter. Tune the
rate independently in each section, or disable it with
regularization = none. Keep the baseline alpha diffusivity and
physical closures unchanged for controlled comparisons.

The pressure section does not support native HPFRT; the pressure
and its lagged gradient used in gas forcing are not filtered.
All case-local modal filters and the optional temporal pressure
gradient relaxation have been removed. Existing alpha bounds
clipping is unchanged. The legacy alpha_filter_delta_volume and
alpha_filter_cumulative_volume CSV columns are retained as zeros
for compatibility: they do not measure the native HPFRT contribution
to the transport equation.

Vreman artificial diffusivity remains disabled by default.
HPFRT may suppress element-scale errors, but does not guarantee
boundedness, well-posedness or physical convergence.
