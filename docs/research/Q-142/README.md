# Q-142 — portable actual Q130/Q136 optical-source worker

Research only, not IX, not a whole solver. The port executes the existing 232 ranked gas-node and 239 full cloud-group spectral optics, Q125 delta scaling, two-stream thermal R/T/E and adding stack, direct solar source with stable slab doubling, exact Q136 clear wet/dry dispatch, cloud subset, sensible/conductive source split and TOA source account. Q89 log-cross-section tensor, native Planck integer-K fractions, group map/weights and Q125 cloud coefficients are frozen binary64 tables with original Python file hashes. No invented optical coefficients or extrapolation. Geometry/finite phase projection, mass/momentum/ground update, settlement and the coupled time-integrator remain Python dependencies, not ported. Inputs are already projected physical columns. The implementation uses native JS arithmetic, not promised bitwise equality with NumPy/SciPy.

The thin 3×3 shortwave exponential uses 18 Taylor terms instead of SciPy expm, on the **same** depth-halved matrix; max row norm ≤0.375, mathematical truncation bound exp(0.375)·0.375^19/19! < 1e−25 (not a floating-point global bound). Every slab retains the original independent analytical R/T (5e−10) and packet positivity checks; all accepted full spectra compared directly to original Q130 arrays. No heuristic cloud approximation.

## Actual data and checks

16 archived case/mode pairs, 3,928 columns: Q130's 22 thin/thick columns in all four modes; full 320-cell mixed seed all modes, cold-surface and all-dry; Q136 320-cell first/last cloudy and matched clear three-hour samples plus seeded-sol first/last samples. Q136 radiation inputs reproduced through actual Q114 book/mix/fall with Q124; independent Python heat replay differs from archived source fields by <1e−8 J/m² before JS comparison (frozen archive is the comparison target, not a regenerated replacement). Original Q130 archived flux/group arrays are byte-cloned; Q136 archived ledger fields unchanged. All case SHA and original source SHA persisted.

Final independent verifier passes **939,656 numeric/structural checks** (includes element-level field checks, not 939,656 independent experiments). Maximum JS error versus frozen reference:

| quantity | max absolute error |
|---|---:|
| Q130 flux vector / physical source W/m² | 2.93e−12 |
| Q136 integrated source J/m² | 5.39e−10 |
| sampled individual spectral group quantities incl large optical depths | 1.40e−9 |
| independent per-column TOA balance W/m² | 7.90e−13 |
| independent SW/LW conservation W/m² | 1.71e−13 / 3.70e−13 |
| spectral midpoint pressure and total ice optical depth recalculation | 0 |
| independent R+T+E | 1.12e−16 |

Acceptance: per-field |error| ≤ 2e−10 (Q130 / spectral groups) + 2e−12·|reference|; Q136 integrated abs floor multiplied by dt, stricter practical observed errors above. No nonfinite or invalid accepted arrays. 10 invalid requests refused atomically (nonfinite, liquid, trace, T, Ts, out-of-table pressure, sun angle, negative stock, huge slant and chunk guard); valid retry succeeds, no partial result emitted. Chunk 1/64 produces bitwise identical JS outputs. Float64 error bound is measured over this actual domain, not universal.

## Worker / measured host

Worker initializes once with 250,120 B table payload split by manifest offsets; transferred buffers detach on sender. Production-style snapshot: 16 binary64 entries per row (sigma/W/V/L each layer, T lower and upper, Ts/Td, S, mu, albedo, dt); ≤320 rows, bounded chunk ≤64, single reusable row of largest typed-array optical intermediates = 40,152 B (not total V8 heap). Return 19 binary64 fields per row. 320-row snapshot 40,960 B and ordinary flux result 48,640 B; diagnostic-heavy Q130 verification optionally returns sampled 239-group arrays (up to 322,496 B extra), not needed for production Q136 source dispatch. Immutable table transfer once; only input/output buffers transferred on each job, no giant main-thread JSON arrays. Main thread can do other work during worker compute, but web UI responsiveness not measured.

Node v24.24.0 on host, process and actual worker-thread CPU via threadCpuUsage, three warm measured repeats per case, same Python archived inputs (Python measures only native optical operator, Q130 returns all group diagnostics; JS only specified sample diagnostics, different diagnostic cost). Separate runtimes/host load runs, not controlled cross-process performance experiment. Representative final medians in ms:

| test | native Python CPU | worker thread CPU | transfer-inclusive wall |
|---|---:|---:|---:|
| Q130 thin/thick22 both | 3.48 | 4.61 | 6.21 |
| Q130 mixed320 both | 31.03 | 37.50 | 40.16 |
| Q130 mixed320 clear | 27.60 | 42.78 | 44.31 |
| Q136 cloudy first | 13.96 | 8.73 | 12.00 |
| Q136 cloudy last | 14.69 | 8.76 | 11.47 |
| Q136 clear first | 10.37 | 8.98 | 10.80 |
| Q136 clear last | 11.19 | 8.07 | 10.78 |
| Q136 sol first | 13.88 | 10.07 | 13.14 |
| Q136 sol last | 14.40 | 11.85 | 13.19 |

Q130 diagnostic-heavy path does not show speed improvement, and Q136 savings are optical-only host evidence; NO-GO universal throughput/device claims. Transfer-inclusive wall includes worker queue and JS result delivery; fixture decompression/file I/O excluded from timings. Worker initialization ~140ms (cold startup, table transfer included). Actual worker memory sampled at 64-row boundaries in separate runs: Q136 arrayBuffers maxima 1.39–1.77 MB (includes tables, input/output and V8 live/GC allocation), heap-used 20.84–22.91 MB; whole Node process maxRSS 138,832 KiB, not a worker-only or device heap/peak measurement. Pre-reuse scratch experimental run records allocation/gc variability in pre-reuse-results.json; no claim that the tiny row scratch equals peak resident memory.

Actual local Chromium checked: bundled browser not present, /usr/bin/chromium wrapper fails (exit127), Playwright expected cache executable absent. No installation/download attempted. browser-test.html and actual Chromium launcher remain reproducible, but browser test unavailable here; no mobile claims. This is a practical worker protocol, not a deployed browser product.

## Run

In existing research tree:
```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
node node-test.mjs     # reads packed fixtures, runs actual Worker and writes raw JS outputs
python pack.py         # deterministic gzip packs new outputs; max original pack 250,120 B
python verify.py       # independently validate original Q130/Q136 and portable results
python browser-test.py # launches a valid installed local Chromium, else records unavailable
```
For re-export from original archive, run python export.py before node-test.mjs and pack.py. Manifest includes per-array byte size and SHA, lossless compressed fixtures, worker-packs separate measured JS output arrays. Q136 result only contains flux ledger; no advanced dynamics, gas composition calibration, physics validation or phone performance claims.

GO bounded portable optical research; NO-GO universal bitwise parity, browser/phone performance, Q130 full-route speed, whole sphere JS or IX adoption.
