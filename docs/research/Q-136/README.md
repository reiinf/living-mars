# Q-136 — exact accelerated Q126 moist 320-cell sphere

Research only. The existing Q126 coupled experiment is retained: two-level atmosphere, sedimentation, finite ground water and enthalpy, MOLA, rotation/horizontal dynamics, cloud and clear radiative sources. Q130 batched optical rows are used directly for cloudy cells, with the original Q126 source accounting; the actual Q101 clear wet-row solver is vectorized separately, not replaced with the Q125 clear comparator. The dry Q95 branch and Q124 baseline remain unchanged. A contiguous group reduction and the original Python float surface fourth-power expression are essential to exact parity. The initial finite water bank, forcings, step order, acoustic/physical guards and all source terms are unchanged. No variable species, radiation calibration, IX or live code changes.

## Measurement on actual archived 320-cell full stages

Five selected stored stages per scenario, three rotated paired repetitions, process CPU seconds (including scope); one separate full-step `tracemalloc` measurement. Baseline is actual Q126 + Q124, not an intentionally slow prior solver. Data and original file SHA256s are in `benchmark.json`, which also records raw call profiles. Inclusive profile times overlap. Host shared-load measurements are not mobile/browser estimates.

| Stage family | Baseline CPU s | Batch CPU s | Batch+geometry CPU s | Batch / baseline | Baseline peak B | Batch peak B |
|---|---:|---:|---:|---:|---:|---:|
| Cloudy cold seed | 5.285 | 2.048 | 2.067 | 0.387 | 2,019,903 | 11,147,520 |
| Clear cold seed | 2.548 | 2.213 | 3.561 | 0.869 | 1,998,163 | 11,123,516 |

All recorded state, full ledger and diagnostic arrays exactly match the scalar baseline at each sampled stage. The last cloudy stage profile shows the existing ground exchange remains dominant (320 finite exchanges, 1,280 equilibria; inclusive ~1.195 s under profiling in both modes), while spectral calls go 320→1 and cloud-heater inclusive ~0.254→0.118 profiled seconds. Further safe ground speedup was not demonstrated here; existing finite equilibrium/phase guards are retained. Optional exact geometry memo (bounded 16 entries, maximum 2,170,880 raw key/array bytes, 55 hits per five-step batch) has no incremental speedup and is slower on clear cases; NO-GO for adoption. Optics-only full batch is selected for trajectory runs. `chunk.json` measures optional 64-row clear-wet spectral blocks separately: same exact full-state/ledger/diagnostic SHA for all 10 actual stages, cloudy peak 11,144,824 → 2,992,808 bytes, clear 11,121,256 → 2,966,776 bytes. CPU median ratios against full batch 0.977 cloudy/0.602 clear on a separate shared host run; this is a useful memory option, not a full-trajectory or mobile claim. Peak Python/NumPy traced allocations exclude imported tables and process resident overhead.

## Whole trajectories (actual Q126 day/physics progression)

| Paired case | Accepted time | Accepted stages per solver | Exact states, complete ledger, all diagnostics and book hashes | Candidate CPU s | Baseline CPU s |
|---|---:|---:|---|---:|---:|
| Q126 cloudy seeded | 10,800s | 108 | yes | 65.606 | 89.826 |
| Q120 clear seeded | 10,800s | 108 | yes | 55.988 | 82.300 |

Every historical accepted q/s SHA, every upstream cumulative field and every field of the five stored historical samples also match exactly. The baseline was freshly rerun with the original optical dispatch, rather than relying merely on archived state hashes; all intermediate full digest fields agree at each of the 216 matched accepted stages. Full runs give 26.96% and 31.97% process CPU savings respectively (one matched run per family; the earlier five-stage experiments are the three repetitions).

The new cloud-seeded duration extension reaches one sol, **88,775s (444 accepted steps, dt 200s and final 175s)**, no failed adaptive retries or earlier stops, CPU 281.052s (step wall 282.096s). No full scalar baseline sol was run; first and last actual full stages replay independently against the baseline. Cloud-layer cell count starts 14, peaks 15, ends 12; finite seeded water remains conserved: final surface 5.11455e12 kg, vapor lower/upper 6.05217e12/4.33191e12 kg, upper ice 2.77448e12 kg. No liquid or settled surface ice; finite fall 3.75426e10 kg, but this is an internal atmospheric layer transfer, not established snowfall. Final atmospheric T 216.09–259.75 K and lower/upper wind RMS 1.568/2.744 m/s; peak represented optical depth 1400.30 (conditional very thick cloud, not empirically calibrated). Maximum whole-sphere relative water residual 2.11e−16; rotating/inertial energy 6.41e−15 / 5.40e−15. This is a numerical duration result, not a physical forecast or proof of time-step convergence, climate or mobile usability.

## Reproduction

Run in the existing research tree (dependencies checked by SHA at import):

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python run.py all    # sample benchmark, full paired three-hour cases, one-sol candidate
python chunk.py      # optional reduced scratch experiment
python verify.py     # independent archive/replay, budgets, atomic guard tests
# python verify.py --full  # additionally replay every accepted stage of historical cases
```

Each NPZ is under 800,000 bytes; arrays are independently hashed. Full every-step state, ledger, diagnostic and cumulative-book SHA256s are in `results.json`; original five raw historical sample archives remain in Q126/Q120 and are checked without copying; Q136 stores first and last new raw sample. `sol_runner.py` allows independent concurrent duration run, producing a separate JSON to merge after the paired runs. All physical conclusions are conditional on inherited trace-water and optical validity; no public Mars weather prediction or IX integration recommendation follows from speed or exactness.

Independent final verification: **4,073 checks passed**, including both original archive families and exact full stage sampled replay of the extended sol, independent air+ground rotating and inertial balances (max relative 6.413e−15 / 5.403e−15), local finite source and shared-face accounting, held-out 211s/79s seeded cold_surface case at opposite rotation and changed datum/elevation, atomic 300s acoustic rejection, malformed temperature/pressure/trace parity, cache mutation isolation, and all 64-row mode sampled hashes. The 0.01171875 kg maximum floating-point whole-bank sum difference is relative ~6.4e−16 of the finite 1.82731e13 kg bank. Maximum file size 480,867 B; no partial/checkpoint artifacts in final package. GO for exact research acceleration on tested scope; NO-GO for current geometry memo, universal precision/physical calibration or integration into IX without separate evidence and authorization.
