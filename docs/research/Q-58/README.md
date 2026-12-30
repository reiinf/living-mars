# Q58 — accelerate the resolved raster, not an instant lake

**GO** conditional detailed numerical implementation, compiled face kernel and exact Q52 pruning; **NO-GO** adaptive controller as tested, physical channel timing, regional extrapolation, live IX. Q52 showed that perfect reservoir equalization doubles the Valles spilled quantity even with a fine timestep: replacing long paths with one lumped stage is not acceptable. Q58 retains every physically eligible cardinal face, the Q48 friction law and the finite volume and hydrostatic-head ledger. No new water source, basin average, diagonal shortcut or actual Mars discharge inferred. No actual terrain downloaded anew: the two pinned Q52 reference NPZ archives contain the exact cropped real MESA-derived cells, areas, spacings, basin mask and initial/final detailed states. Their SHA-256 values are validated before the run. Q52's deliberately finite 1.01-capacity test stocks (23.762 million m³ Valles, 3.918 million m³ Hellas) are NOT actual IX water distributions.

## Method and fidelity

Native C++17 executes the identical four-color alternating paired backward-Euler face sweep from Q48. For uphill bed transfer, the upstream free head must exceed the actual receiving bed; signed hydraulic head determines flow, no overturn. For source depth over the higher bank h and positive head difference D, solve x=dt B(h−x/A_s)u(h−x/A_s,(D−x(1/A_s+1/A_d))/L) by exactly 37 bracket bisections. The bracket is min(source finite stock, equal-head allowance, overtopping depletion, explicit initial flux times dt). u is the existing Q48 stable positive viscous/Manning additive-drag root, unchanged ν, n and Mars g. Debit rounded toward zero at a common endpoint quantum; reconstructed debit determines credit, not a numerically impossible exact difference test. Hydrostatic pair dissipation D x−x²(1/A_s+1/A_d)/2 is nonnegative, accumulated in the diagnostic PE budget. No kinetic/phase total energy claim. Inactive and already-disconnected faces remain inactive. Q52 exact maximum-head pruning remains applicable only in this closed, no-source boundary. No sink, evaporation, infiltration or phase conversion is included in this benchmark; explicitly immobile stock stays fixed. The detailed pressure-gradient closure is diffusive/quasi-steady, not a hyperbolic wave-speed model; pairing limits transport to actual neighboring cells per sub-sweep but does not guarantee true finite continuum propagation speed.

No unbounded compiler fast-math shortcuts; compile with -O3 -ffp-contract=off, shared temporary library loaded via ctypes, then discarded. No binary committed. Native scans the ordered pruned face list and skips inactive faces, rather than performing repeated Python/NumPy temporary-array construction. The compiled face kernel can in principle be ported to WebAssembly, but this test uses desktop/cloud g++, not a browser or mobile benchmark. Peak core state for Valles 15,931 cells and 765 retained faces: 3 float64 arrays (z, A, v) ≈382 kB plus ordered face data 24.5 kB; Hellas 2,640 cells/569 faces ≈63.4+18.2 kB, excluding Python/grid metadata, temporary setup, geometry, masks and outputs. No browser FPS claim.

## Error controller experiment

For attempted interval h, compare one ordered sweep to two half sweeps with alternating order. Error estimator = L1(coarse−fine)/max(10⁻⁹ m³,L1(fine−initial step)). This uses local state change not a giant static reservoir denominator; thus it can be severe near local equilibrium, and the difference includes sweep-order splitting. Rejected trial does not alter accepted water/energy ledger; fine state accepted and h doubled for error<tol/4, capped at 60s. At h≤0.46875s the fallback accepts the fine pair but explicitly increments floor_exceeded if above tolerance. Therefore a result with floor_exceeded>0 is **not** tolerance-controlled. No extrapolation to physical wave fronts. Tolerances .025/.01 tested against archived Q52 fine .46875s solution, not tuned to final discharge. The native fixed-step implementation (same dt as reference) is the defensible speed improvement even if adaptive method fails. Error metric includes whole-field absolute L1 and L∞ and L1 divided by the reference's actual field change; external transfer is separately tested, not normalized by huge stock.

## Reproduction

```sh
cd docs/research/Q-58
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python run.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python verify.py
```

run.py verifies Q52 archive byte hashes, compares native fixed and both adaptive tolerances, then reruns the same pruned Python Q48 fine method on the same initial state (one thread) for same-machine timing and checkpoint equality. Timings exclude compilation, setup and I/O; no claim mobile or browser speed. Verification independently brackets random unequal-area two-cell transfers with scipy Brent and independently tests mirrored flow, rest, dry/exact sill, inaccessible perched receiving compartment, two-sill cascade, diagonal disconnected topology, immobile phase and malformed inputs, including C ABI length, type, finite state, index and noncardinal checks. 1574 assertions, 300 random pairs, maximum normalized transfer difference 5.61e−12, synthetic maximum volume residual 0 m³ and energy residual 1.05e−10 J. All raw Q52 files are unchanged.

## Actual results (1 h same conditional initial inventory)

| Site | Python fine (s) | Native fine (s) | Speedup | Outside basin (m³) | Field L1 (m³) | Max stock residual (m³) | Max PE residual (J) |
|---|---:|---:|---:|---:|---:|---:|---:|
| valles | 65.725 | 12.753 | 5.154× | 3753.263173 | 0 | 3.73e-09 | 0.000221 |
| hellas | 53.512 | 7.848 | 6.819× | 135.886765 | 0 | 9.31e-10 | 1.38e-05 |

Both native and same-machine Python rerun equal every float64 cell of the archived fine reference bitwise. Valles numerical convergence error at .46875s relative to still-finer time is not eliminated by native port; this is fidelity to the existing reference, not exact continuum timing. Hellas outside stock reaches the closed crop edge; no downstream terrain modeled.

| Site/tol | Native adaptive (s) | Outside relative error | Field L1 (m³) | L1/reference field change | Floor violations |
|---|---:|---:|---:|---:|---:|
| valles .025 | 31.644 | +0.41052872% | 71.879894 | 0.957565% | 7677 |
| valles .01 | 40.412 | +0.41068563% | 71.887733 | 0.957670% | 7680 |
| hellas .025 | 25.153 | +0.00000577% | 0.001592 | 0.000586% | 7680 |
| hellas .01 | 28.817 | +0.00000577% | 0.001592 | 0.000586% | 7680 |

Adaptive experiment numerically close to fine archive but fails its local tolerance and is slower; no adaptive savings. At Valles .025, 7677 fallback intervals exceed tolerance; .01 all 7680 exceed. Hellas both all 7680. Tiny net local field change and sweep-order differences make this estimator unsuitable; cannot advertise the chosen tolerance as guaranteed. GO exact resolved fixed/native method for conditional benchmark; no instantaneous pool, adaptive timing claim, or IX transfer.

## Independent review and final source guard

[Independent QA](peer-review/README.md): 1533 additional assertions, 250 unequal-area direct Brent-root controls, exact mirror and archive state hash comparisons. Reviewer found original public wrapper could present malformed arrays to native ABI. Fixed validation of geometry/cardinal/disjoint indices and state type/length/head/time, private internal native path, then reran final fixed Valles/Hellas on actual archive: both still identical bitwise. Independent malformed inputs rejected before native calls. This only certifies the supported Python wrapper, not arbitrary external calls to an unsafe native function with a fabricated pointer. Adaptive impossible-tolerance heldout correctly records 4 floor exceeds, max .31734; no tolerance claim. Native timing above measured same arithmetic before final input-wrapper guard, final guarded exact raster reruns 10.68 / 10.97s on a loaded cloud CPU, not a second controlled timing ratio. No browser/mobile/WASM release.
