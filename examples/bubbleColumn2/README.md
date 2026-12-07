# bubbleColumn2: method2 with native SEM gas transport

The native velocity is the volume average
`UM=(1-alpha)*UL+alpha*UG`, with `div(UM)=0`.
`UL=(UM-alpha*UG)/(1-alpha)` uses denominator protection near alpha=1.
The checkpoint scalars are `ALPHA,UGX,UGY,UGZ`; `qg=alpha*UG` is derived.
NekRS core and scalar / pressure / velocity solve ordering are unchanged.
Method1 and other cases are unchanged by this update.

## Native UM viscosity

The supplied native dynamic viscosity is the volume-weighted closure
`muBase=(1-alpha)*muLiquid+alpha*muGas`. The pressure density remains
`rhoPressure=1/[(1-alpha)/rhoLiquid+alpha/rhoGas]`.
NekRS solves with rhoPressure on the LHS and native implicit UM diffusion
`div(muSolver*grad(UM))`, where `muSolver=R(z)*muBase` retains the existing
outlet enhancement (1 below z=0.9, smoothly increasing to 20 at z=0.95).
For locally constant coefficients, acceleration diffusion is
`R(z)*muBase/rhoPressure * laplacian(UM)`.
The optional phase-stress correction remains disabled; its baseline subtraction
uses the same muBase for consistency if enabled later. This is an approximate
UM viscosity closure, not an exact reduction of separate phase viscous forces.

## Alpha and gas velocity

The restored baseline now uses native SEM operators for alpha/UG convection:

- Alpha uses `opSEM::strongDivergence(alpha*UG)`, with native shared-node
  assembly and normalization. This represents
  `d(alpha)/dt + div(alpha*UG) = numerical diffusion/regularization`.
- UG uses `opSEM::strongGradVec(UG)` (assembled component gradients),
  followed by pointwise contraction `UG.grad(UG)`. It is material convection,
  not `div(UG tensor UG)`. No custom cubature transport kernels are registered.
- The exact native mixture-advection contribution is canceled in each scalar
  RHS with matching mass assembly; native scalar velocity pointers still refer
  to UM. There is no temporary replacement of the fluid velocity.
- All scalar nonlinear sources/advection use EXT1, using separate scalar EXT
  coefficient storage. Native BDF history/order and fluid EXT are retained.
- Gas drag uses the native scalar implicit reaction: `lambda=Ki/rhoEff`,
  with lagged `Ki` and `UL`; the explicit RHS contains `lambda*UL` and the
  left side contains `lambda*UG`. Mixture drag remains a full explicit slip
  force, with its existing independent switch/ramp/cutoff/limiter.
- UG is retained at zero/dilute alpha by default, as in method1.
  `gasVelocityLowAlphaCutoffEnabled=1` enables the optional hard/smooth mask;
  magnitude clipping remains independent. Physical stress uses
  `div(alpha*tau_g)/(max(alpha,alphaFloor)*rhoEff)`.

The native strong operators return pointwise derivatives after shared-node
assembly. The bare `opSEM::divergence` API returns a weak volume load instead;
it cannot directly replace the pointwise alpha source without boundary and
mass treatment. No extra mass assembly is applied after the strong operators.

The user gas operators are evaluated at GLL nodes without cubature projection.
Native UM/scalar advection cancellation still uses native cubature, with the
restored P7 / cubature14 settings and interpolation compatibility helper.
There is no longer a `cubaturePolynomialOrder >= 2*polynomialOrder` requirement
for the user gas operators. Fixed mesh, four native scalars with
`transportCoeff=1`, and no scalar subcycling are required.

This changes spatial discretization only. Scalar EXT1, native BDF, implicit UG
drag with lagged UL, UM drag excluded from EXT, pressure forcing, inlet profile,
outlet enhancement retain the restored baseline treatment. The additional
user alpha filter has been removed; native HPFRT and alpha clipping remain.
The supplied input has `virtualMassEnabled = 0`. This change does not establish
long-time stability; compare alpha volume balance and stripe onset in runs.

There is no additional user alpha filter or filter-kernel registration.
The supplied input retains diffusion 1e-5 and native HPFRT (one mode, scaling
10) for alpha/UG. `postProcessAlpha` only applies the configured clipping and
records its gas-volume change. Historical conservation CSV filter columns
are retained as zeros for compatibility. The old standalone filter source
files are unused by the active case.

## Laminar dispersion (P-LD)

The supplied input enables the same P-LD closure used by the current CG/DG
cases, with Schiller–Naumann drag coefficient and Cdis=4.545:

```ini
laminarDispersionEnabled = 1
laminarDispersionCoefficient = 4.545
```

Omitting the enabled key leaves LD off for older inputs. Set it to 0 for a
baseline comparison; coefficient 0 also gives no force. No lift is added.
With ur=UG-UL and beta=1-alpha, define the physical force per mixture volume

\[
\mathbf F_{LD,g}=-\frac34 C_{dis}\rho_l C_D|\mathbf u_r|^2
\alpha\beta(1-1.166\alpha+0.5\alpha^2)\nabla\alpha,
\qquad \mathbf F_{LD,l}=-\mathbf F_{LD,g}.
\]

The beta factor is included, matching the current production kernel in
`bubbleColumn`, rather than its older README formula which omits beta.
Reference: Fazeli et al., *Laminar dispersion force effects on two-fluid
modelling and simulation of bubble column hydrodynamics*, DOI:
https://doi.org/10.1016/j.ijmultiphaseflow.2025.105590.
This is the P-LD/SN choice, not the MP-LD/Tomiyama Cdis=3.2 choice.

UG receives the explicit acceleration

\[
\mathbf a_{LD,g}=\frac{\mathbf F_{LD,g}}
 {\alpha[\rho_g+c(step)]},\qquad
c(step)=virtualMassEnabled\,ramp(step)\,C_{VM}\rho_l.
\]

The alpha factor cancels analytically. There is no extra division by
alphaFloor or low-alpha cutoff; the limiting gas acceleration is finite at
alpha=0. Cd*|ur|^2 is evaluated without dividing by slip, so zero slip gives
exactly zero LD. The same assembled `opSEM::strongGrad(alpha)` supplies all
three components. Alpha is bounded to [0,1] inside the coefficient; the gradient
comes from the transported alpha field, as in the other cases.

Method2's native UM is a **volume average**, so its paired LD acceleration is

\[
\mathbf a_{LD,m}=\left(\frac1{\rho_g}-\frac1{\rho_l}\right)\mathbf F_{LD,g}.
\]

It vanishes for equal phase densities and at alpha=0/1. It does not vanish for
unequal densities merely because physical phase forces are equal/opposite.
The UM load uses the physical gas density, not the VM effective gas inertia;
NekRS supplies its usual rhoPressure multiplier when assembling the velocity
RHS. LD is added to the interphase acceleration buffer, not the drag-only
buffer, and is not modified by the mixture-drag switch/ramp/history freezing.

The gas source uses the existing scalar EXT1; UM LD follows native source EXT.
The source fields are evaluated before scalar advancement, consistently with
the current one-pass method. This is a momentum force, not an additional
alpha diffusion/filter, and changes no convection or pressure algorithm.
VM remains off in the supplied input. Explicit LD can impose a timestep
restriction; full target runs and stripe/stability improvement remain unverified.

`python3 tests/laminar_dispersion.py` checks the actual LD and UM force kernels
against phase-force balances, including the beta factor, both SN Reynolds
branches, zero slip, pure/dilute alpha, VM normalization, density ratios,
source signs and padded strides.

## Initial and boundary conditions

Fresh starts fill the column with initially stationary liquid and a configurable
uniform gas-velocity field:

```text
alpha = 0
UG = (0,0,gasInitialVelocity)
UM = (0,0,0)
p = 0
```

There is no prefilled bottom plume, tanh profile or initial gas layer.
Inlet alpha increases smoothly from zero to `alphaInlet` using

\[
\alpha_{in}(t)=\alpha_{in,final}\,s^2(3-2s),\qquad
s=\mathrm{clamp}(t/T,0,1),\quad T=\texttt{alphaInletRampTime}.
\]

The supplied `alphaInletRampTime=0.05` seconds gives zero slope at both ramp
endpoints. Set it to zero for an instantaneous step. Time is the simulation's
absolute time, so restarting beyond T does not replay the ramp.
Inlet UG remains (0,0,gasInletVelocity), while inlet UMz uses
`alphaIn(t)*gasInletVelocity` to keep reconstructed inlet liquid velocity zero.
The full inlet targets remain alpha=0.016667 and UGz=0.3 m/s.
The smooth front enters from the boundary rather than being planted in the
domain; its resolved thickness also depends on transport/diffusion/LD.

Shared inlet/wall rim nodes retain zero UG/UM for no-slip consistency; inlet
alpha has the same time ramp everywhere, including the rim. Outlet conditions
are unchanged. The initial domain has zero alpha/UM/pressure and uniform
configurable UG. UM is solved normally and is not held at zero. The inlet-flux
diagnostic uses the same ramp when reporting the prescribed gas flow.

Restart files take precedence. Start without `startFrom` to run this test.
Set `gasInitialVelocity` in CASEDATA (m/s) for the initial axial UG; horizontal
UG remains zero. It defaults to `gasInletVelocity` if omitted. The supplied
input sets both to 0.3 m/s; set `gasInitialVelocity=0` for the previous test.
Alpha remains zero everywhere initially, so the reconstructed liquid velocity
and UM are zero even when initial UG is nonzero. Native boundary handling
subsequently imposes wall/inlet conditions; the initial setting does not freeze
UG during advancement. The plume height/thickness controls remain removed. Only UG checkpoints are compatible;
old QG checkpoint scalars cannot be interpreted as gas velocity.

UG pressure remains lagged. `gasPressureGradientMethod=0/1` selects assembled
strong / mass-normalized weak **volume** gradient; it is not a new-pressure or
full native phase-pressure boundary correction. Optional exponential filtering
uses `gasPressureGradientFilterEnabled/Weight`. `gasPressureInletMaskEnabled=1`
suppresses UG pressure forcing only on inlet nodes (including shared copies);
the outlet remains active. Defaults match method1: strong, unfiltered, unmasked.

## Virtual mass consistency

Define one physical coefficient for both equations:

`c = virtualMassEnabled * ramp(step) * virtualMassCoefficient * rhoLiquid`.

UG solves the normalized semiimplicit equation

```
(rhoGas+c) * Dg(UG)/Dt = -gradP + rhoGas*g + Ki*(UL-UG)
                         + div(alpha*tau_g)/alpha + c*aL_lagged
```

The gas BDF time derivative uses native UG histories; its own acceleration is
not added again as an explicit VM source. All gas physical forces use the same
`rhoEff=rhoGas+c`. Numerical diffusion/HPFRT remain in their configured UG units.

UM retains the explicit physical volume-mixture source

`alpha*(1-rhoGas/rhoLiquid)*(c/rhoGas)*(aL_lagged-aG_lagged)`.

Do not divide this UM source by rhoEff or omit it as if UM were a density
average. Its liquid acceleration comes from the same completed-step history
field used in UG. The gas history and liquid history use the same selected
first/second-order variable-dt derivative and current material convection.
`virtualMassTimeDerivativeOrder=1` matches method1's liquid-history derivative;
2 remains available, with first-order startup until enough samples exist.
The implicit gas derivative order is controlled by native `timeStepper`.

`virtualMassStartStep=S` leaves VM off through S;
`virtualMassRampStep=R>0` gives `min(1,(step-S)/R)` afterward, and R=0 activates
immediately. History is collected during the delay when VM is enabled.
The supplied input disables VM; coefficient 0.5 and zero delay/ramp
remain configured for optional VM-on tests. UM remains explicit with native fluid EXT, while scalar explicit
parts use EXT1. Physical coefficients are paired; the coupled equations are
not solved implicitly together. Pressure mobility remains
`(1-alpha)/rhoLiquid + alpha/rhoGas`. Stability at larger dt is not established.

## Verification

Tests under `tests/` exercise actual kernels/native BDF forcing, cubature
transport and high-degree quadrature, shared-node cancellation, initialization,
inlet rim agreement, dilute UG, implicit gas drag, explicit mixture drag/ramp,
VM histories/coefficient pairing, alpha postprocessing and interpolation fallback.
Full NekRS MPI/GPU build and flow stability require a run on the target system.

### SEM transport check

`OCCA_DIR=/path/to/occa python3 tests/sem_transport.py` executes the actual
native GLL gradient/divergence kernels and the actual pointwise UG contraction
with OCCA Serial. It checks polynomial derivatives, nonzero compression,
material versus conservative UG convection, mass normalization, padding and
source wiring. `conservative_alpha.py` checks source signs and exact native
advection cancellation. The retained custom-cubature source file and its old
kernel tests are historical comparisons; that source is not registered or
called by this case. Full target MPI/GPU time integration remains untested.
