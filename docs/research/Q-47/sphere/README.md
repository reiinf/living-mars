# Q-47 · Nonlinear stable-family active horizontal atmosphere

Research only, flat sphere; no IX or world time change. This joins actual Q45 thermochemical caloric functions to the Q45/Q41 geometric entropy-compatible transport operator on its **eight-field public warm layout**. It is not a forecast or a complete mixed-phase atmospheric model.

## Domain and conserved coordinates

Public q8=(σ,σu_xyz,E,W,V,L), I=W−V−L, D=σ−W. The horizontal solver admits one *stable condensate family per run*: ice-only cold interval [max(155,Tmin),min(Tmax,273.16)] or liquid-only warm [max(Tmin,273.16),min(Tmax,310)]. All-vapour cells may coexist with that family's condensate, but every cell must be in the same temperature branch; crossing the triple point, ice and liquid both present, and mixed exact-zero gas-vapour derivative are explicit rejects. There is no metastable extension. Q45 warm-column local triple-point surface lever is separate and may freeze/melt a finite ground reservoir even if the horizontally transported atmosphere remains warm.

Within the warm liquid-only branch, L is a redundant dependent coordinate, not an independent extra species: **L=W−V**. After each Euler update / RK average, `lift_branch` checks the separately evolved redundant coordinate agrees with W−V within 16 machine eps times local water scale, rejects negative W−V or larger discrepancy, then computes L from W−V. This is equivalent to evolving the seven independent coordinates, not mass clipping. σ,W,V,E, momentum are never changed by lifting. Each actual shared liquid face flux is nevertheless audited against its stored coordinate. Input and intermediate states with mixed phases or inadmissible branch are rejected, rather than silently discarding ice or liquid. In cold branch L=0 exactly.

Q45 thermo provides h_d(T), h_v(T), h_i(T), h_l(T), their derivatives and standard entropies; Q47 adapter reads actual functions (no constant ice heat-capacity approximation). Stable cold frozen-state inversion uses exact quadratic analytic root from Q45; warm liquid-bearing inversion uses bracketed Newton with a finite strict residual tolerance, evaluating only the stable liquid curve. Saturation phase equilibrium at fixed σ,W,E,momentum uses bounded monotone solve, full gas species partial pressure p_v=gσ R_v V/(R_d D+R_v V), no imposed vapor mass. A phase solve leaving the selected stable bracket rejects. Tiny inverse arithmetic excursions within 1e−10 K of a valid endpoint are evaluated at the endpoint without changing E; this is not physical extrapolation.

## Actual shared geometric flux

Internal conservative coordinates (D,V,C,J,K,E), C=I or L according to branch, J=R c σ(u_e+ΩR c), K=σu_n. Every face of Q41 mesh uses actual shared quadrature and the Q45 geometrically compatible local frozen reference, endpoint primitive and meridional metric source. The frozen entropy variable generalized for nonlinear calorics is w_j=s_j°(T)+(KE_per_mass+ΩR c²U−h_j(T))/T−R_j(log m_j+1), w_J=−U/(R T), w_K=−V_n/T, w_E=1/T. Species mass flux is logarithmic means for D,V, arithmetic condensate mean, all times common velocity; momentum and pressure use total species mass flux. For energy, species enthalpy flux coefficient is the secant of βh_j−s_j° against β=1/T, i.e. mean of h_j over the reciprocal-temperature interval. Dry/vapour closed-form affine and ice quadratic secants exactly match Q45 planar; stable liquid uses 8-node Gauss average in β, avoiding subtraction of nearly equal large enthalpies. The EC edge geometry residual is locally corrected along the scaled entropy jump and characteristic correction bound; canonical E'=E−href(W) coordinates make this correction gauge-covariant algebraically. Meridional source cancellation and all shared fluxes come from one operator, no global entropy/state adjustment, no external pressure or water forcing. Actual public eight-flux output columns are [F,E,FW,FV,J,FD,FI,FL].

The Q45 fallback from non-dissipative reference LLF to pure EC can outflow condensate from an exactly empty cell (arithmetic mean). This was reproduced in warm sharp low mode on prior exact source `core-pre-boundary.py` (SHA dcb82ceb0c600881af1fae88f6e3de5fd3b462dd03f56046ba5e5dca7f23a394; cells14 and40 outgoing ~8.99e−4 kg/m² for failed candidate stage). Final source takes a narrower local repair only if bad LLF fallback would outflow an exactly empty condensate: retain its donor-admissible LLF condensate flux, apply entropy-deficit projection in canonical nonempty scaled coordinates (condensate correction exactly zero), bound relative correction≤0.1. Other bad LLF faces retain EC fallback. Four such events occur in the final warm sharp low run, max local correction2.34e−4 characteristic. No broad positivity theorem: unresolved geometry correction or exact-zero donor impossible sign fails closed, timestep guard rejects finite stocks or thermodynamic range violations. Mixed exact-zero vapour beside positive vapour remains explicitly out of finite-gradient domain.

Transport S_A is frozen area entropy, phase S_p is conditional base-pressure entropy. Those are different objectives. The actual older stage-projection SSPRK2 run here verifies semidiscrete face/source identity but not finite-time entropy; separate Q47 temporal guard can sequence frozen transport and phase projection with independent entropy criteria. No claim that Q47 horizontal + phase + geometric sources universally satisfy one physical entropy theorem.

## Reproduction and initial results

From this directory set OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1.
- `python test.py > results.jsonl` actual Q47 active transport, independent accepted stage eight-flux scatter (including J and L), direct entropy derivative/source bookkeeping, physically distinct warm/cold fronts, gauge and explicit domain rejections.
- `python acoustic.py > acoustic.jsonl` frozen l=1 small-amplitude wave controls, including warm liquid-bearing and actual Q43 cold all-vapour caloric overlap.
- `results-pre-boundary-partial.jsonl` captures the six completed records of the original pre-boundary run before intentional failure on warm sharp low; exact source snapshot archived, not the final result file.

Ten final active runs (low/high paired) and two gauge controls pass; three deliberately unsupported boundary cases reject. 252 independent accepted Euler stages, max common eight-flux normalized scatter 2.598e−14, actual entropy directional derivative vs pair diagnostic 5.471e−18, geometric zonal1.651e−16 and source2.381e−20. Worst normalized negative face margin −3.36e−14 within prescribed local floating-point scale tolerance. Maximum over all ten actual global residuals total/dry/water/E/V-phase/L-phase/J respectively 5.95e−16/6.40e−16/3.54e−16/4.61e−16/3.02e−16/1.42e−16/1.86e−16. Redundant warm I exactly zero after every accepted raw Euler state. No hidden reservoir sources.

| test | low variance retention | high |
|---|---:|---:|
| 80-cell active ice 7200s | 74.43% | 92.77% |
| 80-cell warm liquid 3600s | 86.90% | 97.83% |
| 80-cell positive discontinuous ice 3600s | 71.73% | 74.83% |
| 80-cell discontinuous warm liquid 1800s, includes L=0 cells | 78.99% | 83.83% |
| 320-cell warm liquid 1800s | 96.58% | 99.78% |

These are matched finite fields, not observed Mars weather. Rich warm atmospheric study: nominal 16 kPa, T285±1.5 K, W/σ .070±.012, initial saturation from actual Q45. 80 high mean suspended L157.3170→157.3199 kg/m², 320 high 157.3170→157.3175. No condensate is manufactured: phase exchanges only V/L and measured sensible/latent energy at fixed E. In these rich warm cases no claim of realistic opacity/vertical transport; pressure intentionally conditional high and under-validated trace approximation must not be used. Separate warm coupled agent addresses finite surface source and trace radiation.

Warm high 80/3600 and 320/1800 entire stage-projected trajectories have **negative area entropy** −2.31269e−4 and −1.39763e−4 J/(kg·K), despite local frozen semidiscrete margins and positive observed phase pressure-entropy increments (minimum4.16e−11 and4.93e−10). This is not a counterexample to physical phase entropy by itself; it shows one cannot add incompatible entropy objectives across stage projection and claim a theorem. Report negative values rather than tune them away. Separate temporal guard with frozen complete RK and independent post-phase check remains relevant.

Final 360-s 60s cap +7MJ/kg water reference shift: corrected-back max normalized full state difference 5.56e−11 cold, 1.87e−10 warm; temperatures 3.30e−12 and 2.05e−12 K. Not a theorem of arbitrary longer gauge trajectory exactness.

Final production core SHA f1a4ab2918d759234f5bc494843a5a45982c7f2ac0eff86bea8d35def02f1943, adapter SHA 6e37d991e25dcdba0fc04e4aafeaf47e5277bf9a2bd8ba1b295d7aaef14abf6e.

## Acoustic accuracy and real cost

Small-amplitude (1e−5) l=1 frozen adiabatic acoustic wave, rotation0, analytic linearized gamma=1+Rmix/Cmix(T0). Cold fully vapour T210 K verifies actual Q43 caloric overlap under enthalpy-reference shift; warm liquid-bearing T285 K has W/σ=.08,V/σ=.04,L/σ=.04 and nonlinear liquid C(T), all held frozen for this wave (not phase equilibrium). Three resolutions, 15 records, high vs low. High improves low over refinement but does **not** solve earlier acoustic limitation:

| 1280 cells | normalized T error | normalized wind error | measured CPU seconds |
|---|---:|---:|---:|
| Q47 cold low | .056405 | .091566 | 5.19 |
| Q47 cold high | .014872 | .027447 | 7.39 |
| Q43 cold high | .0024542 | .0062562 | 1.67 |
| Q47 warm liquid low | .056405 | .091566 | 16.15 |
| Q47 warm liquid high | .014872 | .027447 | 34.73 |

Warm high reduces its own low acoustic error ~3.79× T and 3.34× wind; cold high remains ~6.06× and4.39× worse than actual Q43, and new nonlinear inversion/quadrature raises cost. These shared-executor CPU times are not mobile/browser estimates. No general replacement recommendation.

## Independent challenges and disposition

The smooth rich gauge controls above do **not** establish near-zero-condensate high-order trajectory invariance. Independent `../entropy/gauge_diagnostic.py` found a concrete warm mixed-liquid-zero 320-cell, six frozen 100s high steps, +2312345.67 J/kg water-reference challenge: momentum-normalized maximum discrepancy 2.1842 (normalization floor1), max wind difference 0.00567 m/s, W/V difference about 0.0295 kg/m², T0.000104 K, gauge-removed E difference 90912 J/m². Low-order comparison near roundoff. Thus high-order branch/limiter/near-tie sensitivity remains a real **NO-GO for general energy-reference gauge covariance**; no assertion that canonical projection alone fixes all trajectories. Exact final core retained, not tuned to hide this independent counterexample.

Independent root direct frozen actual RHS and thermodynamic derivative review on 28 cold/warm states: positive entropy derivative, maximum finite-directional-derivative normalized discrepancy5.58e−9 and common face ledger6.67e−16. Independent temporal and mixed-zero audits in Q47/entropy provide separate physical pressure-entropy phase checks and complete frozen RK acceptance; not a universal proof or part of default core run.

**GO:** bounded nonlinear active horizontal liquid/ice-only family research, common E/J/mass flows on actual sphere, direct evidence warm liquid spatial transport preserving finite stocks. **NO-GO:** universal replacement, physically mixed ice-liquid atmosphere or crossing triple in horizontal motion, mixed exact-zero gas-vapour entropy derivative, generic high-order gauge invariance, full finite-step active entropy theorem, prior acoustic precision/performance, realistic warm geographic pressure/opacity. No IX change.
