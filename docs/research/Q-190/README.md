# Q190 — live Chrome selector, authentic direct Mie fallback in a bounded JS worker

Research only, IX unchanged. Two distinct results: (1) actual published Q184 isolated browser selector benchmark, **not direct Mie**; (2) actual computed full 84 optical fallback rows from Q174 1828-cohort opening, in a Node worker with authentic Q14/Q167 finite partial-wave equations and private pinned quadrature inputs, **not browser/device direct performance or full weather**.

## Published browser
Actual public URL https://reiinf.github.io/living-mars/docs/research/Q-184/browser-test.html was opened in cloud Chrome 156.0.0.0 Linux x86_64; DOM visible, CSS viewport1363×936. Run completed with final visible JSON; eight deployed HTML/JS/manifest files independently retrieved HTTP200 and SHA256 all identical to local Q184. Harness compressed and raw fixture hashes checked internally. The page's literal scope uses an outdated local-headless label; this was observed **on public Pages**, no claim of actual browser machine hardware or headless detection. 
All four Q178 reference comparisons pass (actual1808 finite/hybrid respectively 264/82 exact fallbacks; actual1828 273/84). Invalid input rejected, termination no stale result, restart correct. 3×32 identical mixed real selections per worker/main, idle window matched worker elapsed:
| metric | worker | main | idle |
|--|--:|--:|--:|
| observed frame gaps |95|110|95|
| max frame gap ms |16.7|33.3|16.8|
| >32ms gaps |0|1|0|
| >50ms gaps |0|0|0|
| long tasks |0|0|0|
| max timer delay ms |1.9|43.5|2.1|
Worker kernel median per probe7.6–12.1ms, end-to-end wall per stage median8.4–12.7ms; main cooperative yields between stages median8–12.4ms computation. One observed missed animation frame on main, none worker; small benchmark, not a promise of zero dropped frames. Main and worker use slightly different parity helper implementation; same underlying selector/input schedule. Main document heap API ~49.9MB used (not worker RSS). No physical mobile device, no complete climate model. Browser source evidence and observed report metrics in public-source.json/browser-audit.json/live-browser.json.

## Direct fallback kernel
For actual Q174 exact opening at t21800, 1828 finite positive cohorts/156 cloudy columns, Q178 hybrid selection requires **all 84 remaining exact rows**. This experiment really computes them, including significant cell242/lower r100.8853815µm, with original Q144 <=100 / Q167 >100 spectral quadrature and original finite optical source. There are no fabricated exact rows, radius clipping, change of source, omission or extrapolation. Q190 scalar JS ports Q14/Q167 inward D recursion and real-argument Riccati-Bessel recurrence with same original truncations N,K, coherent extinction/scattering/cross/adj sums, tiny x<.001 Rayleigh branch and same passivity guards. Explicit scalar complex calculations with scratch reuse reduce allocation overhead; floating differences tested, not bitwise direct equivalence. Q160 original native <=100 and Q167 extended native >100 used as oracle; original archived Q174 moment SHA256 reproduced on **all 84 direct native rows**. 
Inputs from original compiled RI and actual native solar/LW quadrature prepared offline with pinned Q144 cache; local temp x,n,k,w spectral packets (SHA pinned) are not included or redistributed. Only derived broadband moment outputs and metadata archived; no raw publisher refractive-index table. Browser-compatible direct worker/client implement one bounded packet in flight, transfer, strict invalid check, busy, cancellation generation, scratch cap100000 complex entries and spectral point cap200000 (actual max scratch260480 bytes). Browser direct kernel itself **not run on Pages** because raw optical inputs not published; verified Node worker only, so no browser or phone direct performance claim. Native clang/emcc/wasm-ld absent; JS scalar worker is working alternative (Go compiler available but native Wasm path not evaluated).
 
Actual full remaining 84-row run: 1,826,598 direct spectral/broadband comparisons; max point abs3.03766e−11, band moment abs1.15463e−14, area-weighted1.04055e−14. Original Q184 hybrid accepted subset untouched. Native oracle process CPU59.089s, private compiled-RI/quad prep CPU0.628s (external to JS); Node direct worker CPU30.234s, worker elapsed65.0s, parent per-row wall summed65.894s. Non-isolated shared-host run, CPU less noisy; not a whole solver speedup. Node actual maximum process RSS93.14MB including runtime/fixtures, max scratch260480B, median worker row latency575ms, largest sample row ~2.77s under simultaneous workloads. QA transfers full spectra for validation; production browser worker returns only 111 broadband moments. Direct dominates Q184 selector (milliseconds versus seconds).
Three paired runs same actual large r100.885, medium43.03, small2.18 rows, full spectral recurrence+integration, no prep/startup in per-row time. Median native CPU2648.85→JS1406.29ms (46.91% lower CPU); median native wall1512.61→JS1479.83ms, essentially similar wall (native extended uses OpenMP4 threads vs scalar JS). Report process launch separately and concurrent host caveat. No phone performance prediction. 
Bounded direct worker 123 invalid/abort/restart checks, including positive domain, scratch bound, weights and band partitions; restart actual small row max abs4.22e−15. Exact RI provider input remains independently responsible for physical provenance; numerical worker does not recreate source table.

## Actual complete optical moment path
Q184 selector computed the accepted 1744 finite/hybrid rows; Q190 direct JS calculated actual remaining 84. Inject exact-by-computation fallback values in identity-matched order via Q184 finish, unresolved84→0, strict one contribution for each 1828 rows. Independent Python reaggregation using original Q178 policy and original native direct values 212232 scalar checks; JS finish 34632 checks, complete aggregate max abs8.88178e−15 relative to max1.94819e−15. 
Further independent actual Q174 preheat reconstruction on all 156 active columns uses original Q167/Q125 passive SW/LW adding. The complete JS hybrid aggregate and Python hybrid differ max **6.0112e−12 W/m²**; compared to archived original direct Q174 flux max9.74533e−6 W/m² (mainly existing Q178 surrogate), SW depth differences5.77316e−15 and5.45330e−8 respectively; SW/LW closure2.27374e−13 W/m² (3744 checks). These are actual frozen optical columns, not a new updated dynamical stage. No claim of full weather forecast, guaranteed interpolation error on untested states, phone or production deployment.
 
## Reproduce
From Q190, original Q144 pinned cache per Q144/Q174/Q178 (IY11 and Clapp SHA in native-results.json). Raw packet reproduction temporary only, remove after work if desired.
```
python -B capture.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B direct_export.py
node test-direct.mjs
node direct-guards.mjs
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B complete.py
node complete.mjs
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B flux_qa.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B pair.py
```
Optional sample only: direct_export.py --sample then test-direct.mjs (initial eight actual varied rows); complete path requires all 84. Native-results and direct-results hold complete actual stage fallback set, sample-results separate initial subset. Original Q174 exact archive, Q184 selector and Q178 policy untouched. Public browser test can be rerun at linked Q184 URL. Next production engineering: trusted RI/quad provision without raw redistribution, direct browser-device measurement, bounded worker pool and full coupled time stepping. Do not select browser engine solely on partial selector benchmark.
