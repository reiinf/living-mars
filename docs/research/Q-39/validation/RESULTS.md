# Independent Q39 findings

## Core scope and decision

**GO research archive only. NO-GO live IX or a general weather simulator.**
The flat dry stationary gradient-wind deficit in Q37 has been resolved in the
Q39 well-balanced family: independently constructed exact equilibria U=20,
U=−8 and +35 m/s (including T=190 K), not a globally imposed state, preserve
the winds at roundoff. Local mass/E/J ledgers verify the actual accepted
SSPRK2 stages; source review found no global rescaling.

### Steady synthetic results

At 320 cells for 30 sols (same stand):
- Q37 default: wind RMS 6.52077 m/s; wind J −37.7082%; available −62.6959%.
- Q37 axial: wind RMS 2.30590; wind J +1.83422%; available +4.48671%, entropy
  ΔS = −8.627e14 J/K. Conserved total E does not prevent nonphysical cooling.
- Q39 balanced: wind RMS 3.0280e−12 m/s; wind J −5.08e−15; absolute
  J −1.16e−15; exergy −1.37e−14; σ relative RMS 5.88e−15; T RMS
  1.01e−12 K. E +4.11e−16, mass −8.08e−16; all stage local J ≤5.67e−16.
  CPU 74.60s. The 320/30 exact-equilibrium gate passes.

1280/3 independent earlier run: RMS 2.97e−12, wind J +1.65e−15,
exergy +1.39e−15 (roundoff), local J ≤5.62e−16, CPU 54.46s.
Longer 1280/10 run independently repeated genesis and stored accepted
state/tracer/audit each sol: 10960 accepted steps, CPU 167.48s; wind RMS
4.258e−12 m/s, wind J +1.003e−14, absolute J +5.81e−16, independent J
closure 4.13e−16, exergy +1.116e−14 (roundoff), σ RMS4.46e−15, T RMS
9.34e−13 K, energy residual1.37e−16, mass residual0, stage-local J max
5.99e−16, tracer inventory3.07e−15, constant tracer2.76e−14. Max gross
donor fraction .008498. The short 3-sol run had logs only, not a state
checkpoint, and therefore could not be resumed; new exact checkpoint at
sol10 is available. **1280/30 gate remains untested**, not claimed passed.
The stationary 320/30 + 1280/10 results corroborate exact well-balancing,
not general grid convergence or entropy stability.

**Separate passive tracer weakness:** physical latitudinal initial
concentration field is invariant in exact zonal flow; donor numerical
mixing leaves only the following variance percentages (ideal 100%):

| Scheme | cells | 1 sol | 3 sols | 10 sols | 30 sols |
|---|---:|---:|---:|---:|---:|
| Q37 default | 320 | 75.02 | 46.74 | — | — |
| Q37 axial | 320 | 74.86 | 45.63 | 10.59 | 0.851 |
| Q39 balanced | 320 | 75.11 | 46.36 | 12.59 | 1.169 |
| Q39 balanced | 1280 | 85.75 | 64.95 | 28.562 | — |

Q39 1280/10 still loses 71.44% of initial scalar variance; max concentration
drift 0.00054945. Q39 320/30 tracer mass residual 6.16e−15 and maximum concentration drift
0.00085059 on input amplitude 0.0009. Exact flow and conserved tracer mass
therefore do not establish accurate transport of water chemistry.

### Nonstationary tests

- Q39 320 3 sols localized +20 K thermal perturbation: wind response RMS
  0.514 m/s, available −2.755%, energy residual −2.74e−16, entropy grows.
- Q39 320 3sol explicit diurnal heat: wind RMS 0.817 m/s, energy residual
  −1.29e−16, independent net heat residual 3.62e−18 E0. No closed-system
  entropy gate is applied to forced heat.
- Q39 1280 acoustic late phase: density L1 0.7541%, velocity L1 2.1057%;
  passes ≤10% but worse than Q37 default 0.16235%/0.50451%.
- Q39 nonflat hydrostatic-rest test uses explicit Q37 terrain fallback,
  80-cell max speed 3.63e−13 m/s, no claim of new terrain operator.
- Independent 80 mixed-phase sibling test (.25 sol, 62 steps): local
  accepted stage mass/E/water/vapor errors ≤2.21e−16; water residual
  4.54e−16, total E 2.23e−16, vapor source ledger −1.95e−17.
  Active saturation excess ≤1.09e−13 vs inactive 12.96, active mean T
  196.109 K vs inactive 195.029 K. Finite phase feedback, not integration
  of moisture into Q39 well-balanced dynamics.

### Concrete general entropy failure (not hidden by conservation)

At 1280, pressure perturbation σ×(1+.01x), 3600s, ΔS/M =
−1.15568e−7 J/(kg K), exergy growth / E0 +1.57098e−10. A rotated
longitudinal y case is worse: ΔS/M −3.96643e−7, exergy/E0
+5.39177e−10. Both exceed predeclared 1e−10 total-energy-scaled tolerance.
At 320 the same pressure cases increase entropy. 24 seeded smooth
initial-rate tests at each resolution showed nonnegative initial entropy
derivatives; that is demonstrably insufficient to guarantee finite-step
entropy stability. β=.1 on the x-case changed ΔS/M to +1.47497e−5
and β=.5 to +7.20888e−5; illustrative added numerical dissipation,
not proof of global entropy stability, not default and not a release fix.

### Provenance and exact resume

320/30 earlier J-callback balanced path preceded optional entropy-viscosity
branch, recovered exactly as `../core/balanced_pre_viscosity.py` SHA256
be707d0d9f3cab17d3c02703d65a69fb48559a42b1aaffb85c4a5f52dce5fd8d. 1280 long runs use pre-guard source c8a340a6adc221c15937dedca99e528812e0270a42094745f7a7543e2d98e460
(default entropy_viscosity=0) recovered exactly as
`../core/balanced_pre_guard.py`. Final guard source SHA256
42ab800dfdcdfb8d9786068765d7fd18e4f51d605dea431e127ead36fca5f49c adds donor
fraction cutoff close to 1 and diagnostics; long runs had max donor
fraction <0.01 and zero retries. Independent 80/1sol comparison: all
32 state/ledger result keys exactly equal except runtime/hash/new diagnostic
fields. Source hashes are not interchangeable for exact resume.

`resume-verification.json` confirms 80/2sol uninterrupted and 1→2 resumed
all 34 result keys except CPU identical. To continue the 1280 run later,
use exact saved pre-guard source and the actual latest state:
```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python harness.py ../core/balanced_pre_guard.py 3 30 steady \
  --resume q39-1280-latest.npz --checkpoint q39-1280-latest.npz \
  > q39-steady-1280-resumed.jsonl
```
Only do so after verifying the checkpoint metadata sol and exact source SHA;
configuration and mesh mismatch are rejected, not silently overridden.
