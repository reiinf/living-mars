# Q184 — worker-compatible actual multi-cohort bounded optical selector

Research only, IX unchanged. This is a **selection/interpolation/partial aggregation kernel**, not JS Mie, not full weather, not browser/phone performance certification. Actual immutable 1808 positive preheat cohort rows from Q178 t21600, 155 columns, and 1828 rows from independently exact Q174 t21800, 156 columns. Includes significant extended radii (>100 µm) and extremely small positive area traces. No new interpolation domain, fit, source/physics change or extrapolation. Q172 and Q178 finite-only and opt-in hybrid policies packaged separately. Explicit numerical comparison to original Python policies, not a fictional random batch.

## Derived compact kernel
The 295272-byte binary contains existing Q172 derived 37×3 moment table plus **only derived quadrature coefficients**, no IY11 refractive-index table or Clapp raw source. Under the Q178 conditional finite-wave bound, expand
`4(1+6x^(-2/3)+11/x)(1+6x^(-2/3)+13/x) = 4[1+12x^(-2/3)+24x^(-1)+36x^(-4/3)+144x^(-5/3)+143x^(-2)]`.
For native constant-weight thermal bands use six weighted coefficient means; if x=.001 Rayleigh threshold crosses a band, binary search cut and use prefix two Rayleigh powers plus suffix six wave powers. Exact original normalized quadrature, no reduced spectral domain. Solar minimum-x unchanged. Planck-weighted tail has derived quadrature coefficients; evaluate exact T weights and cache exact T only within stage, bounded 640 entries. Equivalent algebra and 2e−13 extra slack on quadrature charge for summation order (not IEEE interval proof). Inherited 2e−5 shared column budget and finite-wave passivity conditional interpretation, not a theorem for infinite series, nonlinear full flux or empirical fit off tested cell. Q178 >150–250 exact regardless of trace, Q172 outside exact. Exact/empirical fallback markers preserved. Q178 constant passive representative outside table is admissible only under finite proof, not empirical extrapolation.

Inputs fixed 6 Float64 values per positive row (column ordinal, T, radius, area, layer, bin); strictly ordered, distinct, positive, finite, original optical domain and bounded at 3840 rows/320 columns. Output typed arrays of decisions/charges, budget remainder, unresolved count, **partial accepted-only** additive moments. Full applied moment workspace ~1.62MB on actual 1828 (max bounded 3.41MB), input87.7kB, result ~309kB, 289KiB derived binary once. No queue, one inflight request per client, generation-based cancellation, transferable buffers, no unresolved job can be called complete. Optional finish requires exact fallback row IDs in order and finite passive 37×3 values from an external correct direct solver; validates identity/passivity but does not calculate or prove those supplied moments. Re-add in original row order. No fake complete state, no dropped bin, no masked direct cost. Fixture gzip only, hash compressed and raw arrays checked. 
Additional 12 explicit boundary/invalid guard checks include >150–250 µm even for trace, cold outside support and duplicate rows. No raw source table copied; Q144 pinned source cache used only for offline export/verification. Production selector and Node worker operate without Python or raw RI.

## Numerical & performance findings
All eight 1808/1828×Q172/Q178×finite/hybrid cases match Python decisions exactly. Independent fresh Python compared **1,950,749 scalar checks** including every applied row moment, aggregate, charge, budget, fallback, actual archived Q174 accepted moment hashes and raw actual input rows. Maximum row moment abs error2.665e−15; max partial aggregate absolute error4.236e−22; numeric tolerances explicitly tested (charge abs 1e−24 + 3e−13 relative; moments 2e−15 + 2e−14 relative); no claim bitwise for all floating JS math. Every unresolved moment stays zero in partial *and explicitly marked*, not a final optical estimate. Counts:
| stage | Q172 finite exact fallback | Q172 hybrid | Q178 finite | Q178 hybrid |
|--|--:|--:|--:|--:|
| actual1808 | 375 | 115 | 264 | 82 |
| actual1828 | 384 | 123 | 273 | 84 |
Fresh Node v24.24.0 median of five blocks ×10 runs, and original Python reference equivalent outputs median of three repeats (separate processes on shared host, not paired full weather). Q178 CPU ms:
| stage/mode | Python | Node |
|--|--:|--:|
| 1808 finite | 231.86 | 9.21 |
| 1808 hybrid | 296.52 | 8.78 |
| 1828 finite | 280.38 | 8.74 |
| 1828 hybrid | 265.49 | 9.06 |
Node RSS sampled per block ~131–143MB on Q178, includes runtime/fixtures and allocation/GC; Python ~170–173MB, not worker isolate/device RSS. Report contains separate Q172 timing. Shared-host concurrent jobs, CPU more meaningful than wall; comparisons **exclude exact fallback Mie**. Q174 direct full stage historically CPU747s and Q178 67–122s including fallback, showing the remaining actual compute bottleneck is direct optical evaluation. Do not convert selector speedup to a full stage speedup or claim phone-ready.

Actual Node worker lifecycle: transferable input detached, explicit partial output, stale/wrong ID, busy, pending job, invalid data, abort and restart all tested. Exact fallback fixture from immutable actual Q178 archive injected for actual1808 both modes: complete aggregate max abs5.05e−29 finite and6.62e−24 hybrid; entirely archived direct values, no new Mie. Separate measured worker selection and transfer/finish timings in node-lifecycle.json. 
Actual Node event-loop responsiveness, 16ms timer, three worker/main/idle windows of 48 same actual selections (cooperative main yields between each): worker 224 gaps, max33.28ms, 1>32ms, 0>50ms; main 162 gaps, max57.58ms, 16>32ms, 3>50ms; idle 226 gaps, max36.52ms, 1>32ms, 0>50ms. Shared-host noise, only timer gaps, not browser frames. Worker preserves interactivity better on this partial selector. 
Local Chromium actual test attempted; Playwright executable absent, /usr/bin/chromium wrapper missing binary, so **no browser measurements**. Browser worker harness included for separate public Pages/browser run after publication (no actual public live changes here). No mobile viewport/hardware result.

## Reproduce
From Q184, pinned Q144 cache if regenerating offline/verification only:
```
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B export.py
python -B fallback_fixture.py
python -B compress.py
mkdir -p /tmp/q184-out
Q184_OUT=/tmp/q184-out node node-test.mjs
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B verify.py /tmp/q184-out
node node-lifecycle.mjs
node guard-test.mjs
node responsiveness.mjs
python -B browser_test.py
```
Already packaged fixture binaries compressed and SHA pinned, so first three commands optional. Browser test requires installed Chromium, or serve this isolated directory and run browser-test.html. Only derived coefficients, actual archived fixture/reference arrays; no raw optical data. All files individually <800k. Prefer finite-only and strict unresolved markers; empirical mode exploratory. Next practical work: port/validate true direct Mie fallback or bounded GPU/WASM alternative and measure complete pipeline on actual device, not yet done.
