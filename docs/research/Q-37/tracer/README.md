# Q-37: shared two-stage finite water tracer (research only)

This ledger uses **actual accepted dry mass fluxes** from `../core/thermo.py`. It does not prescribe winds, add water, or update canonical IX. The tracer is passive: dry dynamics and their energy equation do not depend on tracer state. It is not a moisture-coupled climate solver.

## Discrete contract

For each cell, let `M0 = sigma0 * area`, and let `W0` be its extensive tracer inventory (kg). One oriented face rate `F` (kg/s, positive left to right) transports dry mass `d = dt * abs(F)` and at the same time transports `d*(W_donor/M_donor)`. Each physical face transfer is shared by the two adjacent cells. We accumulate nonnegative retained mass `(M-out)` plus positive incoming contributions and reject an Euler stage when its summed outgoing transfer exceeds donor mass. No state-clipping, renormalization, independent wind, or tracer source is used.

Using the actual signed rates at stage 1 and stage 2, the ledger applies

- `M1 = M0 + dt*Lmass(F1)` and `W1 = Euler(M0,W0,F1)`;
- `M2 = M1 + dt*Lmass(F2)` and `W2 = Euler(M1,W1,F2)`;
- `Mf = (M0+M2)/2` and `Wf = (W0+W2)/2`.

Both mass updates must match the corresponding dry solver states to relative tolerance `2e-12`. This detects accidental use of the first-stage flux twice or inconsistent stage mass. If `W0=c*M0`, then each shared transfer equals `c*d`, hence `W1=c*M1`, `W2=c*M2`, and `Wf=c*Mf`. Each Euler stage is a conservative redistribution; the final convex combination preserves total inventory and nonnegativity. This is donor-cell spatial tracer transport even though the dry mass flux uses MUSCL reconstruction: uniform mixing and conservation do **not** make the tracer second-order in space or nondiffusive. Tracer sharp-front advection warrants an independent positive high-resolution limiter later.

## Phase and energy boundary

The ledger transports **one finite total-water inventory**. The equilibrium diagnostic partitions it into water vapor and suspended ice at the core's calculated `T` and surface pressure `p=g*sigma`. The approximation uses a constant latent heat of sublimation, ideal mixing over ice, cold/dilute domain 150–250 K and water/dry-mass ratio ≤0.01; diagnostic `vapor + ice = W` in every cell. No aerosols, kinetics, settling, precipitation, liquid phase, ocean transfer, radiative feedback, or vertical resolution is represented. This is not a prediction of real cloud cover.

The dry core integrates `sigma*(cp*T + u²/2 + g*z)`, not moist enthalpy. Diagnostic `Ls * vapor` is **reported separately**, not added to the dry core's conserved energy or used as a heat source. Evaporation/condensation energy transfer is absent. A moist-energy solver would need a single consistent total energy including latent energy and a phase-equilibrium inversion, plus consistent moist pressure and mass treatment and validation. Applying an ad hoc latent source here would silently change the tested energy contract.

The `on_flux` accepted-step callback provides both energy rates and heat sources alongside the mass rates. This suite checks the local dry energy update for both RK stages separately (signed face accumulation and source, then convex combination) while checking both mass/tracer stages. Rotation and drag do not alter the dry total E by design. Independent scalar oracle in `verify.py` tests randomly reversing face directions, finite inventory, dry uniform ratio, rejection of first/second mass mismatches and invalid CFL, and cold-domain phase rejection.

## Reproduction

From this directory, `python verify.py > verification.json`; `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python run.py > results.jsonl`. The latter runs actual Q37 dynamics for ±2.5% pressure, ±5 K initial temperature perturbations, ±10 W/m² spatial heat forcing, dry, rare cloud, and exact rest controls on three grid sizes, plus 11-sol controls on two coarser grids. Each completed scenario is flushed separately. Run `python stress.py > stress.json` and `python decoupling.py > decoupling.json` for donor CFL stress and bitwise dry dynamics equivalence. Outputs are reproducible for the sibling core version, subject to floating-point and platform roundoff. No external data or network is required. Water thresholds and initial patches are synthetic numerical controls, not evidence of Mars water inventory.

A useful bound on the omitted feedback is `Ls*w/cp`: at the largest prescribed patch ratio ≈0.00103 in the short controls, complete local vapor-to-ice conversion could release energy corresponding to ≈3.97 K of dry sensible warming (or the same magnitude of cooling on reversal). This is only an upper bound, not a phase-coupled temperature prediction; actual local conversion and vapor fraction differ. The counterfactual dry-core decoupling test intentionally uses even wetter passive tracers to verify identical dry states, proving implementation isolation rather than physical adequacy.

## Observed results

- 500 independent ring cases with 7,865 face-direction reversals between stages: max intermediate oracle error 1.78e-15 kg, inventory error 4.26e-14 kg, uniform ratio error 1.67e-16; all four rejection controls passed.
- 29 actual core cases, 10,807 accepted steps: max individual mass-stage relative residual 4.44e-16, dry energy-stage relative residual 1.45e-16, tracer total relative residual 3.88e-15, uniform ratio absolute residual 1.19e-14. Whole-run dry energy residual ≤2.06e-15 relative. Two 11-sol runs finished at 80 and 320 cells (2680/5530 steps, no retries); initial patch mixing RMS retention 91.20%/91.05%, i.e. significant accumulated mixing/diffusion despite conservation.
- Pressure +2.5% spatial perturbation produces centroid longitude displacement −0.17699/−0.17715/−0.17707° at 320/1280/5120 cells after 2 h. Sign-reversed and temperature/heating controls produce reversed drift, exact rest produces none, dry stays dry. The corresponding concentration RMS retention is 99.8856%/99.9405%/99.9701%; these are finite resolution comparisons, not a proof of convergence order.
- In the rare-cloud case, final diagnosed ice is 0.01114/14.595/14.145 billion kg at 320/1280/5120 cells. Clouded area fraction ≈0.353%/0.560%/0.612%; the 320-cell result is drastically underresolved around the saturation threshold. The 1280→5120 cloud mass changes by ~3%; even those grids do not establish cloud coverage convergence. These synthetic numbers are not a real-world water prediction.
- 24 random 320-cell stress controls at parameter CFL 0.45, 540 accepted steps, max donor outgoing fraction 0.15003, generated peak wind 122.84 m/s, no violations. The core itself presently accepts dry/intermediate positivity, not donor CFL; a future coupled version should explicitly negotiate shared stage rejection/retry criteria rather than assuming this test bound for arbitrary states.
- Three independent moisture-loading controls returned bitwise-identical dry dynamics arrays and metrics with and without tracer, including dry and very wet passive controls. This proves diagnostic isolation, not physical climate coupling.
