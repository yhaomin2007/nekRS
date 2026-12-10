# bubblecolumn2new — analytical virtual mass in Method 2

Independent example derived from `bubbleColumn2` at d235b01f. Original case and
NekRS core are unchanged. Only drag and virtual mass are modeled as interfacial
forces; no laminar/turbulent dispersion, lift or wall lubrication.

## Run
Copy the existing case's mesh to `bubblecolumn2new.re2` in this directory
(the source repository does not track a bubble-column mesh), or specify your
existing mesh with `file = path/to/mesh.re2` in [MESH]. Use the same boundary IDs:
1 inlet, 2 outlet, 3 wall. Launch as usual for your NekRS build, e.g.
`nrsmpi bubblecolumn2new 4`. No new core build is needed if the installed
NekRS is compatible with the baseline Method 2 (v26).

Default settings: `virtualMassEnabled=1`, `virtualMassCoefficient=0.5`,
`dragEnabled=1`, `mixtureDragEnabled=1`, `timeStepper=tombo1` (BDF1),
`dt=1e-5`. Switch VM off using `virtualMassEnabled=0` or
`virtualMassCoefficient=0`. The VM-off continuum equations agree with
Method 2, but its gas drag implicit splitting now uses lagged UM instead of
lagged UL, so time-discrete results need not be identical.

## Governing equations
Let a=alpha, b=1-a, C=enabled*Cvm, rhoM=a*rhoG+b*rhoL,
Q=b*rhoG+C*rhoM, and Ki=Kd/a (Schiller-Naumann, evaluated without dividing by a).

The physical equations have inertia matrix
`[[a*rhoG+Kvm,-Kvm],[-Kvm,b*rhoL+Kvm]]`, Kvm=C*a*rhoL.
Analytically invert it at the material-acceleration level, then form the
volume-weighted momentum equation (not the mass-weighted momentum equation).

    UM = a*UG + b*UL,   div(UM)=0
    UL = (UM-a*UG)/b,   Ur = UG-UL
    d(a)/dt + div(a*UG) = numerical stabilization

    Bg = (b+C)/Q
    Bl = (b*rhoG/rhoL+C)/Q
    Bm = a*Bg + b*Bl
    lambdaG = Ki/Q
    lambdaM = a*(1-rhoG/rhoL)*lambdaG

    Dg(UG)/Dt = -Bg*grad(p) + g - lambdaG*(UG-UM) + stressG
    Dm(UM)/Dt = -Bm*grad(p) + g - div(a*b*Ur tensor Ur)
                -lambdaM*(UG-UM) + stressM

The acceleration-history VM source is eliminated entirely. Gravity is
unchanged, since equal phase gravity accelerations are in the null space of
the interphase acceleration difference. The kinematic drift stress is essential
and remains enabled. The original boundary conditions, smooth plume
initialization, outlet damping, conservative cubature alpha transport, material
UG advection and all numerical regularization settings are retained.

The analytic pressure and drag formulas are exact for 0<a<1. As in the parent
case, b is floored by alphaFloor (default 1e-6) where needed; at a=0 the gas
equation is evaluated by its continuous dilute limit. Phase stress division
uses floored fractions; the absent-phase limit is regularized, not exact.

## Viscosity
Let Fg=div(a*tauG), Fl=div(b*tauL), and fg=Fg/a, fl=Fl/b.
The gas physical stress load uses the same inverse inertia matrix:

    stressG = ((b+C*a)*fg + C*b*fl)/Q
    stressL = (C*a*fg + b*(rhoG/rhoL+C)*fl)/Q

By default, the native UM diffusion retains the parent approximation:
muSolver = rhoSolver*(b*muL/rhoL+a*muG/rhoG). The optional
`mixtureViscousCorrectionEnabled=1` replaces its base acceleration with
a*stressG+b*stressL explicitly at the source time level (the extra outlet
damping is preserved). It is off for the initial controlled comparison.
This means the default native mixture viscosity is an approximation; full
stress equivalence requires enabling the correction and timestep convergence.

## Time integration and pressure
The core call sequence remains unchanged, with the case sources evaluated at
the old time level:

- Evaluate Ki, Bg, Bm, lambdaG and lambdaM from lagged fields.
- Advance alpha and UG components with native scalar solves; UG's implicit
  diagonal is g0/dt+lambdaG, its drag RHS is +lambdaG*UM_lagged.
- Refresh rhoSolver=1/Bm from the updated alpha in userProperties.
  Set FLUID PRESSURE ELLIPTIC COEFF FIELD=TRUE, RHO SPLITTING=FALSE.
  Native NekRS uses 1/rhoSolver in its pressure elliptic operator and
  multiplies its normalized acceleration RHS by rhoSolver.
- Solve native mixture pressure and velocity with zero divergence target.
  Mixture drag remains explicit, using the same lagged Ki and alpha as UG.
- Reconstruct UL and output phase velocities/diagnostics.

Gas pressure remains lagged (strong gradient by default). These equations
incorporate the continuum VM coupling exactly for pressure and drag; the
sequential IMEX time discretization still has splitting error and does not
guarantee exact discrete mass-weighted momentum conservation. No change to the
alpha solver is intended; the old numerical diffusion, filters and clipping
remain distinct from physical interphase dispersion.

## Verification
Run `python3 tests/analytical_virtual_mass.py`. This compiles the actual
modified pointwise kernels as C++ and compares 28 combinations of alpha and
Cvm with direct dimensional two-by-two inversion, including pressure, gravity,
drag and physical viscous stress. It verifies the drag-only momentum identity,
zero drag, finite endpoints, and first-order convergence of the split
constant-Kd relaxation test. The host UDF and OCCA-translated equation kernels
were syntax checked locally. A full mesh/GPU NekRS simulation is still needed.
