# Q41 independent transport findings (research-only)

The fixed upwind FCT and fixed center FCT candidates use exactly the same
Q39 accepted mass-stage rates as the donor control; all three ledgers are
passive callbacks on one dry run. No dry-state alteration, tracer clipping,
global renormalization, or hidden source. The root independently verified
random multi-component partitions; the local test.py reproduces 300
random RK2 method-cases, 4 rejected invalid controls, and a real Q39
callback giving bitwise identical dry output to no callback.

## Long-lasting latitude invariant

At 320/30, dry wind RMS 3.0280e−12 m/s (stationary analytic family),
16320 accepted steps. Exact continuum concentration is independent of
longitude and must be invariant; any loss is numerical mixing.
Q39 donor baseline variance 1.169031958%; reproduced exactly by the
paired current donor (within floating-point roundoff).

| Method | Variance retained | L1 ratio error | Max ratio error | CPU callback |
|---|---:|---:|---:|---:|
| Donor | 1.1690% | 4.97247e−4 | 8.50590e−4 | 8.80 s |
| Upwind FCT | 46.5986% | 1.96179e−4 | 3.81060e−4 | 18.52 s |
| Center FCT | 43.5455% | 2.47579e−4 | 5.22241e−4 | 17.79 s |

Upwind FCT improves variance retention ~39.86× and L1 error ~2.53×;
the remaining 53.4% variance loss at 30 sols is substantial. Mass
conservation alone is NOT spatial accuracy. FCT cumulative per-component
mass residual ≤1.44e−14, partition ≤7.09e−14, no negative or global
bound violation. Average limited-face fraction 15.23%. The actual
dry run plus three callback ledgers cost 110.59 CPU seconds (not browser
performance). Both candidate variants fixed before held-out horizons;
their results reported separately, no post-hoc method selection.

## Short actual-core controls

80- and 320-cell one-sol screens include:
- invariant latitude ratio 0.001+0.0009 sin(4z);
- exact shifting smooth Lagrangian longitude mode .1+.08*x,
  analytical x(t)=cos(θ)x+sin(θ)y, θ=Ut/R;
- sharp rotating front .0002+.0016*indicator;
- uniform .25 ratio;
- separate vapor/ice/dry residual partition with total-water conservation.

At 320/1, donor → FCT: latitude L1 1.012e−4→2.303e−5; smooth L1
.002314→.0001579; front L1 .00013484→.00007895; multispecies water
L1 5.784e−6→3.948e−7. Uniform error 6.55e−15.
Sharp front oracle compares sampled cell centers, not true cell means,
so its observed order includes grid sampling uncertainty.

Additional 80/1 real zero/one front and complementary vapor/ice partition:
upwind FCT min ~6.1e−52, max 1+2.7e−15 (roundoff), no negative pools;
front L1 donor .118965→FCT .082172/center .073042. Total-water uniform
ratio .001 remains uniform (L1≤4.3e−18), water inventory residual≤5e−16.
This explicitly verifies dry/vapor/ice shared local bounds and positivity,
without implying actual phase equilibration or energy coupling.

## Provenance

Q39 final dry core SHA256
42ab800dfdcdfb8d9786068765d7fd18e4f51d605dea431e127ead36fca5f49c.
Transport algorithm fct.py SHA256
d845b7c21b5d2b141f0c90d77c30dfa1f596bff8204d358cbfd04f7d1cbf53c6.
The benchmark driver gained two extra zero-pool case definitions after
the long 320 process loaded; the preexisting lat trajectory/algorithm
was unchanged. Logs flush and fsync each completed sol, latest-state
NPZ is atomic. The checkpoints contain dry state and all extensive
inventories; they are not yet a full exact-resume audit state.
Use summarize.py for current machine-readable tables.

Research only: high-order transport of passive ratio does not validate
the Q39 general entropy issue or the moist-core phase-energy integration.
A moist prognostic transport change must also account for compatible
latent/sensible enthalpy flux and pressure work; no drop-in claim here.

## Resolution comparison at one sol

| Cells | Method | Lat L1 | Smooth shifting L1 | Sharp L1 | Water-total L1 |
|---:|---|---:|---:|---:|---:|
| 80 | donor | 1.70062e−4 | 4.54339e−3 | 1.90344e−4 | 1.13585e−5 |
| 80 | FCT | 1.03776e−4 | 7.85925e−4 | 1.31474e−4 | 1.96481e−6 |
| 80 | center | 1.08963e−4 | 1.08791e−3 | 1.16867e−4 | 2.71978e−6 |
| 320 | donor | 1.01175e−4 | 2.31374e−3 | 1.34843e−4 | 5.78436e−6 |
| 320 | FCT | 2.30262e−5 | 1.57905e−4 | 7.89482e−5 | 3.94762e−7 |
| 320 | center | 3.81800e−5 | 2.30368e−4 | 7.21463e−5 | 5.75919e−7 |
| 1280 | donor | 5.56153e−5 | 1.15108e−3 | 9.44104e−5 | 2.87769e−6 |
| 1280 | FCT | 4.79969e−6 | 3.74222e−5 | 4.54399e−5 | 9.35555e−8 |
| 1280 | center | 2.21957e−5 | 7.52506e−5 | 3.95434e−5 | 1.88127e−7 |

Observed refinement rates from log2(coarse error / fine error), equal
durations and halving approximate spacing:
- donor latitude 0.75/0.86, smooth longitude 0.97/1.01;
- upwind FCT latitude 2.17/2.26, smooth longitude 2.32/2.08;
- center latitude 1.51/0.78, smooth longitude 2.24/1.61.
Sharp discontinuity orders donor .50/.51, FCT .74/.80, center .70/.87;
not formal convergence proof due cell-center sampling and non-smoothness.
Center improves fronts most but its latitude error order degrades;
retained variance is not an adequate sole accuracy metric. At 1280/1
donor latitude variance 85.754%, FCT 99.482%, center 98.935%.
Uniform ratio max error8.91e−15. FCT lat callback2.86s vs donor1.20s
in the paired 1280 all-case run, 1096 accepted steps.

## Short compatibility with Q41 entropy dry core

Separate 80-cell 3600-s perturbed state, 11 accepted steps each in
high_order=False and True, using source SHA256
d3c2549dc4c388a29b93a0aefa5aa023ac413e94874f92046f844940c58dbdb1
at the time of this smoke. FCT passive callback left dry output bitwise
identical to no callback in both modes. Complementary vapor/ice partition's
uniform total-water ratio error1.0842e−18, partition≤1.51e−15,
per-species inventory residual≤1.76e−16; all nonnegative.
Only accepted-stage API compatibility is verified, not the new core's
general entropy stability or combined moist-energy dynamics.

## 1280-cell, 10-sol long run (completed)

10960 accepted steps, 219.20 CPU seconds incl three paired ledgers; exact
dry wind RMS4.2576e−12 m/s. Donor baseline variance 28.562240787% exactly
reproduces Q39 value within roundoff.

| Method | Variance retained | L1 ratio error | Max ratio error | CPU callback |
|---|---:|---:|---:|---:|
| Donor | 28.5622% | 2.81318e−4 | 5.49453e−4 | 14.27 s |
| Upwind FCT | 94.8787% | 1.92520e−5 | 4.95736e−5 | 34.27 s |
| Center FCT | 89.4069% | 5.15616e−5 | 1.81120e−4 | 33.52 s |

Upwind FCT retains 3.32× as much variance and reduces L1 by 14.61×;
5.12% remaining variance loss is not zero. FCT mass residual6.16e−15,
partition9.51e−14, maximum global ratio bound deviation1.11e−16,
average limited face fraction10.61%. FCT callback cost 2.40× donor
(3.127 ms vs 1.302 ms per accepted RK2 step, Python process CPU only).
Both fixed FCT variants pass the stated ≥2× variance retention and lower
L1 criteria at 320/30 and 1280/10. No mobile FPS or full physics claim.

Matched 10-sol 320→1280: donor variance 12.586→28.562%, L1
3.82610e−4→2.81318e−4; upwind FCT variance 72.238→94.879%,
L1 1.09056e−4→1.92520e−5; center 65.241→89.407%,
L1 1.55876e−4→5.15616e−5. Observed L1 refinement rates 0.44, 2.50,
1.60 respectively (two meshes; not asymptotic proof).

## Reverse-direction actual flow

Separate 320-cell, U=−8 m/s, 3 sols, 1551 accepted steps, dry RMS
7.10e−13 m/s, CPU33.01s incl all 15 ledgers. This is a different speed and
advective distance, not a pure sign-only controlled comparison to U=20.
The exact rotating-coordinate oracle uses the negative angular shift.

| Method | Lat variance | Lat L1 | Smooth L1 | Front L1 | Total water L1 |
|---|---:|---:|---:|---:|---:|
| Donor | 71.7292% | 1.09807e−4 | 2.67645e−3 | 1.48389e−4 | 6.69112e−6 |
| FCT | 95.4999% | 2.52675e−5 | 1.70833e−4 | 7.91198e−5 | 4.27083e−7 |
| Center | 94.6453% | 4.01691e−5 | 2.51005e−4 | 7.00770e−5 | 6.27513e−7 |

Water-total inventory error exactly 0 for both FCT variants at final
checkpoint within reported arithmetic, uniform ratio error1.27e−14.
Both directions improve compared with donor. Center more accurate for
sampled sharp front; upwind FCT more accurate for smooth latitude
and longitude. No claim universal optimum.

## Decision

**GO for a separate improved passive-transport research component.**
**NO-GO live IX or full moist dynamics**: Q39/Q41 atmospheric general
entropy/energy coupling constraints still require independent resolution.
No standalone tracer test proves energy-consistent multispecies
transport in a prognostic moist core. The 320-cell 30-sol invariant still
loses over half of initial ratio variance even with the improved FCT.
The 1280-cell 30-sol and actual precipitating cloud equilibria are NOT
tested here. Complete actual-core target horizons were 320/30, 1280/10.
