# Q-54 · Shared high spatial correction on actual Q49 mixed-phase baseline

Research only, flat sphere. Uses actual Q49 finite mixed cold/warm phase projection and low-order donor operator, with a conservative local spatial correction to recover Q43-quality dilute transport. Does not change IX, water stock, planetary clock, geographic parameters or real climate assumptions.

## Algorithm

Every public q8 state is σ, tangent momentum (3), E, W, V, L, with independent I=(W−V)−L and D=σ−W. The entire computation is in a fixed canonical water reference E'=E−href·W, using Q45 caloric parameters with href=0. Restored public E and all actual callback energy fluxes receive +href·W or +href·FW exactly once. This is a linear coordinate change, not a global state/energy correction; finite input/output arithmetic can still perturb ulps.

The actual Q49 quadrature low Rusanov anchor F0 and local geometric north source are imported unchanged. We add a deferred midpoint MUSCL correction Δ=Fhi_mid−Flo_mid, preserving low-order spherical quadrature reference and applying the same local source. Q43 tangent residual-vector reconstruction is used for U and meridional residual; local rotating balance B, log canonical specific enthalpy, logT, and all four fractions (D,V,I,L)/σ reconstructed from local tangent least-squares gradients. A common cell slope factor across the complete four-part partition maintains local bounds. Arithmetic-scale slopes ≤128 machine eps times a local coordinate scale are set to zero **before** limiting, to avoid amplifying numerical ties. This suppresses negligible gradients, not mass stocks. High reconstructed face traces use reconstructed σ/enthalpy/momentum and finite W; active mode projects with actual full Q49 stable mixed-phase equilibrium. Frozen comparison decodes calorically stable traces only. A failed high trace gets zero correction on that whole face, never extrapolated metastable caloric values. The physical face high flux uses the actual Q43 normal acoustic vs tangential shear dissipation split, common four species, pressure work, E and absolute J; all seven independent flux columns D,V,I,L,E,J,K participate, K meridional momentum. Metric source remains the accepted Q49 cell reference. No per-component face limiter or independent passive trajectory.

For each actual finite time step, validate gross donor limit on low anchor; low anchor must be admissible. Define Fh=F0+Δ. For each cell/species (and total σ) compute low gross outward flux and residual available stock per dt. By convexity of max(signed flux,0), outgoing F0+α(Fh−F0) ≤ outgoing F0 + α max(outgoing Fh−outgoing F0,0). Accumulate positive extra outward amounts, form per-cell ratios, then one α_edge≤1 as minimum of affected left/right donor/species ratios. This allows correction that remains inflow even at an exactly empty species, never outgoing from zero stock. All flux columns use that same α. Actual gross donor is checked again after correction.

Energy/phases are not assumed convex from an algebraic bracket. Compute raw simultaneous shared flux update, analytic finite enthalpy bracket screen, then **actual production phase inversion and quantities** for all cells. Any vector inversion failure is localized to actual failing rows, not hidden. If a candidate cell fails, halve all incident α on those shared edges and retry. After 12 repairs set failing incident corrections zero; bound total iterations; if no remaining correction can fix it, reject time step and reduce dt. No silent clipping, no global rescaling of state or target entropy. Validate independently transported four species against actual raw q8 representation and conserved phase projection. Only then accept the first-order time step. This is a sufficient donor bound plus explicit observed stage checks, not a proof of arbitrary physical invariant set or universal positivity of all high-order states.

Callback actual accepted raw/projected state in caller gauge; public flux [F,E,FW,FV,J,FD,FI,FL], low/high fluxes and α explicitly provided for independent face and cell scatter audit. Actual K correction and common absolute J reconstruct tangent east/north rates. Finite supplied heat enters E once; no drag or implicit heat. Exactly-empty gas-vapour permitted, no logarithm of species mass in flux. Raw non-equilibrium mixed I/L states are projected directly at fixed conserved E/W, not assigned metastable entropy.

## Reproduction

From this directory use OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1.
- `python test.py > results.jsonl`: direct matched Q49 anchor & high, 80/320 full sol dilute, actual mixed fields 80/2h and 320/1 sol, exact-empty wet/dry, previous warm mixed-zero gauge input at ±href (both frozen and active). Actual accepted stage independent face interpolation and eight-flux scatter, finite donor, exact phase invariant first six coordinates.
- `python acoustic.py > acoustic.jsonl`: frozen cold fully vapour and warm liquid-bearing linear l=1 acoustic controls, actual high vs low at three mesh resolutions. No claim about observed Mars sound speed.
- Independent QA is separate Q54 directory and must audit actual final source.

## Numerical interpretation

Q49 low-order spatial diffusion was enormous. First observed Q54 results on the exact same dilute pattern:
- 80/one sol low variance1.6556%, high84.8789%;
- 320/one sol low12.6885%, high98.3515% (prior Q43 high98.3482%), mean α=1; approximate rigid-rotation L1 5.4702e−7→6.7572e−9 (~81× smaller), matched CPU2.50→5.57s including audit callbacks. Approximate rigid rotation is not exact active PDE truth (tiny vapour feeds back).
- 80 actual mixed 2h low68.7643%, high87.8281%, final mixed triple cells22→12. Mean α=.991319, no invalid high face traces; stage common flux scatter ≤6.43e−14. Fewer mixed-triple cells can reduce artificial numerical mixing, not prove actual environmental phase physics.

This is a research path toward better front fidelity, not a generic entropy-compatible scheme. First-order explicit time remains; the high spatial correction can change dispersion and stability. No fully discrete area-entropy theorem, no pressure/phase entropy assertion across incompatible raw states, no calibrated climate, terrain, vertical pressure, realistic cloud microphysics or browser performance guarantee. Independent gauge challenge is essential before any replacement claim.

## Additional measured controls

The prior exact source (before adding a separate explicit low-anchor actual phase check) is archived as core-pre-anchor.py, SHA-256 14480c6051c516c2e6f7298a9b6aed2ebf67af27b0f3981ecd4fee1ce35ab00b. Final source SHA-256 3869351d704011bd73f47e1f497baf375a38d4d3336296fa07f27e43d621a470. Its extra guard evaluates actual low_raw with production projection/quantities before applying any α; a donor-safe low flux alone is not enough. Invalid low anchor retries dt. All-zero α reuses already validated low_final. Callback exports low_raw and low_final for independent checks. Earlier timing estimates in this README correspond to the earlier source; final archives include this extra cost.

Actual full 320/1 sol mixed initial W250 kg/m², T=273.16±4 K, both cold/warm condensates and rotation. Q49 low retains9.63288% of initial W/σ variance, Q54 high62.0184%; final mixed triple cells256→101, αmean .920435. Q54 final mean W249.99999999999994, V66.59081, I97.55486, L85.85433 kg/m²; final 112 cold/107 warm/101 mixed triple, compared low26/38/256. No invented water; the change is reduced numerical homogenization under this controlled model, not verification of local environmental phase processes. Prior matched CPU28.12→63.86s with audit callbacks (final stricter anchor cost separately archived). Exact-empty wet/dry high passes with αmean .86164, retained variance69.1652% vs low67.8677%, triple cells8 vs12. No invalid high trace in ordinary matched suite.

Six tests reproduce the *exact prior Q47 high-order warm mixed-zero-condensate gauge counterexample* 320 cells,6×100s, plus active projection counterpart. Frozen ±7 MJ/kg and +2.31234567 MJ/kg offsets: max normalized component discrepancy0 /1.1422e−10 /1.5632e−10 (negative shift bitwise); max wind3.11e−13 m/s, W8.53e−14 kg/m², T5.12e−13 K, E7.16e−7 J/m² corrected back. Active phase equivalents max1.18e−9/0/1.19e−9, max wind2.93e−12 m/s. All matched steps, α unchanged in these tests. Earlier Q47 high case normalized difference2.184 and W/V .0295 kg/m². This is measured robustness in the reproduced input, not a proof of arbitrary gauge trajectory invariance.

16 main records, 2812 accepted stage callbacks; max normalized common α face interpolation discrepancy4.22e−16, independent eight-flux cell scatter7.54e−14, maximum finite gross donor .999999999999986, 24,362 high limited stage-face events; no ordinary retries/invalid traces/energy bracket shrinks. Global relative total/dry/water/E/V-phase/L-phase/J maxima4.652e−16/4.652e−16/2.958e−16/5.701e−16/2.958e−16/1.122e−16/1.958e−16. Phase first six columns exact at both accepted low and final raw/projection states.

### Acoustic control

Frozen small l=1 wave, amplitude1e−5, analytic effective sound speed linearization, rotation0. Cold vapour T210 and warm frozen liquid-bearing T285, W/σ=.08,V/σ=.04,L/σ=.04. 80/320/1280 controls all complete (same domain and alpha bound). At 1280:
| | normalized T error | normalized wind error | earlier CPU s |
|---|---:|---:|---:|
| Q54 low cold | .0547364 | .0881504 | .57 |
| Q54 high cold | .0109062 | .0155672 | 1.41 |
| Q54 low warm liquid | .0547364 | .0881504 | 5.91 |
| Q54 high warm liquid | .0109062 | .0155672 | 11.79 |

Previous Q47 high .014872/.027447 thus improved by ~1.36×/1.76×. But Q43 cold high .0024542/.0062562 still much better; do not claim acoustic solution. High reduces Q49-type low acoustic errors ~5.02×/5.66× here. First-order Euler remains, and no independently measured actual Martian acoustic validation.

### Actual bracket path challenge

Ordinary cases did not exercise energy-bracket shrinking, so guards.py injects a deliberately nonphysical **single-face E flux correction** into the actual production path for a 1s dry T309.9 K domain-boundary state. Magnitude1e18 W caused 18 local incident-edge halving events, α_injected=.015625, 3 affected α<1, final Tmax309.972812 K; all conservative. Magnitude1e22 W forced zero repair on 3 incident edges, α_injected=0, 5 affected α<1, final Tmax309.9 K. This directly exercises actual local whole-row projection/phase acceptance and finite fallback, not a claim that physical MUSCL generates such huge fluxes. No global scaling or state clipping. Independent adversarial limiter stress uses actual low anchors but is a separate numerical oracle.

### Remaining limitations

Trace projection may increase work substantially in richly condensed states, and no guarantee every physical correction is admitted. No universal entropy inequality, time stability/accuracy theorem or physical validation of rich warm opacity. The alternate low-only operator remains useful for bounded fallback. High-order gauge solution is demonstrated only on specified heldouts, including independent tests. **GO:** conservative research candidate genuinely recovering lost transport accuracy and solving reproduced gauge issue. **NO-GO:** universal replacement/live IX, realistic forecast, validated terrain/vertical structure/cloud physics. Preserve actual prior controls and don't change canonical time/state.

Independent actual previous all-vapour entropy counterexample (Q54/qa/entropy-results.json, exact final source): 1280/3600 s low ΔS_A +1.32769e−4 J/(kg·K), cap30 +1.36381e−4, all steps nonnegative; **high** ΔS_A −4.98419e−6 default (45/45 steps negative) and −1.06196e−6 cap30 (110 negative out of120). Thus spatial fidelity and gauge robustness do not resolve the finite-step entropy problem; this is a concrete NO-GO for a universal physical entropy guarantee, not a phase-entropy conclusion. Independent warm mixed-zero raw residual audit finds arithmetic I residuals up to8.89e−14 kg/m², but actual physical I and I face flux identically zero; no negative independently transported ice. See independent QA for exact final tests.

## Final explicit anchor replay and cost

Final exact-source replay: 16/16 main and 12/12 acoustic records equal earlier source on **every non-CPU field**, both local adversarial guard records byte-identical. Direct actual Q49 vs Q54 high=False comparison (anchor.py / anchor.jsonl), mixed/dry/zero-wet-dry each 600s cap100, all three returned bitwise-identical q8 arrays and same six accepted steps. Independent final QA actual low_raw scatter ≤2.904e−14, σ/m/E/W exact through low phase, independent sampled low_final phase relative≤5.929e−14. No claim all conceivable floating trajectories have bitwise same baseline; these controls verify the actual path is not a substitute toy.

Final CPU with explicit actual low anchor and extra callback checks: 320 dilute full sol low3.79/high8.50s; mixed full sol low33.02/high87.96s. Final acoustic 1280 cold low .623s/high1.505s, warm low3.668s/high9.469s. Variation in shared executor load means timing comparisons approximate. The numerical fidelity and gauge/entropy caveats above are unchanged; exact final artifacts in verification.json.
