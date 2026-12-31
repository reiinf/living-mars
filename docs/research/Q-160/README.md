# Q-160 — exact batched Q144 optical calculation on actual Q150/Q145 stages

**Research only.** An exact execution acceleration, **not** an interpolated size/temperature fit. Mie oscillations/resonances and mixture of broadband quadrature and nonlinear transfer mean that a finite grid plus a few held-out samples cannot rigorously establish error bounds between knots. A guessed interpolation would be unsafe. We therefore batch unchanged Q144 compiled-source quadrature and RI/Mie calls, keep the same per-band dot products and adding/energy book, and optionally reuse exact C++ recurrence scratch. No rounded T/r, fallback to guessed data, drag domain enlargement, spectral approximation, phase/biology/IX change or phone performance claim.

Q144 source caches restored from the exact published supplementary Iwabuchi & Yang and Clapp direct files, verified against original raw and prepared-cache hashes (the Q144 documented prepared hashes match). Q144 compiled-source mode is a conditional optical compilation, not a fully direct laboratory-measured broadband model. Strict measured-mode broadband rejection, source coverage, all legacy passive guards remain. Raw publisher/ARIA data stay in /tmp cache; **no source dataset is re-published**. Only derived moments at actual archived states and corresponding fields, source SHA and QA are included.

## Execution

`exact.py` imports the exact SHA-pinned Q144/Q150 modules. It caches the radius-independent native35+tail LW wavelength grids/weights, keeps the original radius-dependent SW subdivisions and quadrature, concatenates wavelength points for one unchanged Q144 RI interpolation and one native Mie call per actual particle state, and performs each original weighted moment average in the same order. No change to 37×3 additive moments (solar, 35 native LW bands, thermal tail, extinction/scattering/scattering×asymmetry). This is the preferred method `batch_original` / `scoped('batch')`, with original Q144 C++ recurrence unchanged and same exact cache keyed on T,r,source,refine (128 entries).

Optional `reuse.cpp` uses identical original Q14 recurrence expressions, term/summation order and physical guard, replacing full A/B history arrays by previous/current values and reusing D scratch between independent wavelength calculations. No fast-math, numerical precision change or multithread timing. It is an independently tested exact alternative (`candidate` / `scoped('reuse')`); no clear additional CPU win versus batch-only in paired repetitions. Both preserve tiny-x Rayleigh branch. Unsupported source/quadrature mode falls back to original direct Q144 evaluation and its strict guards; no approximate lookup at any T/r. Validated compiled source T domain 160–270 K, standalone radius .8–100µm; Q150 coupled drag radius remains ≤35µm. Refine modes 1 and 2 tested; other refine modes forwarded to original. All actual stage operations outside selected optical source remain unchanged.

## Actual archive evidence

Largest real archived Q150 heldslow-last radiative stage, **320 cells, 23 cloudy cells, 46 active cloud layers**, T193.462–208.907 K, r0.898240–32.885370µm. Exact pre-radiation q8/s4/N reconstructed through the actual Q145 source-derived Q150 step, including frozen mix/fall, then intercepted without advancing ground/dynamics. Direct, batched and optional C++ reuse produce **bitwise-identical full radiation state and every ledger and diagnostic field**, plus every 37×3 optical moment. All Q150 original archived optical/thermal source ledger fields match exactly (max native archive delta zero), not simply candidate vs newly generated baseline.

Six held-out actual stages independent of timing case:

| Actual archived stage | cloud layers | range radius µm |
|---|---:|---|
| Q150 heldfast-step0 | 2 | 9.7685–9.7685 |
| Q150 heldfast-last | 6 | 1.3850–32.4417 |
| Q150 perislow-last | 24 | 1.1218–32.1514 |
| Q145 heldslow-step8 | 6 | 1.0378–3.3385 |
| Q145 perifast-step8 | 6 | 1.1495–19.8811 |
| Q145 perislow-step17 | 12 | 1.4908–17.8819 |

Seven full 320-cell source-stage inputs, 102 active layers total; all direct/batch/reuse states, complete ledger and moments exactly agree. Q145 stand used same actual pre-radiation state, not pretending original Q145 transparent-water case already used Q144 optics. Full coupled source TOA residual ≤2.547e−13 W/m², independent SW ≤1.706e−13 and LW ≤7.276e−14 W/m²; water and mass/momentum unaffected. Native cloud radius formula independent max error3.553e−15µm; computed τ from extensive moments and actual finite counts matches ≤4.164e−17. No cloudy source on clear cells. No claim about subsequent full coupled trajectory speed or physical climate/calibration.

Additional standalone Q143 actual terminal T/r cases 208.123K/5.405µm, 200.417/7.986, 200.007/15.603, 200.075/33.867, **195.387/56.874, 213.065/39.197**; exact actual compiled-source moment parity including the two >35µm homogeneous-sphere cases. Last two are only mathematical optical diagnostics, not allowed coupling; inherited coupled >35 refusal confirmed. Native E/A/g at **36,248 actual spectral wavelength nodes** exact original-vs-reused recurrence, including large size cases, not only averaged output. Four independent actual cases refine=2 exact, tested invalid radius/T/source rejection and refine=3 exact fallback.

## Measured CPU and memory

Same actual 320-cell mixed optical source, 3 rotated paired repetitions, one native CPU thread, cold coordinate caches reset at each call (reusable fixed quadrature setup warmed once), timing includes full Q150 radiation stage, not all dynamics. All fields match direct original at each timing. CPU medians:

| Method | full optical stage s | ratio to original | actual per-layer properties only s | trace stage peak bytes |
|---|---:|---:|---:|---:|
| Original direct | 2.627573 | 1.0000 | 2.434442 | 946,926 |
| Exact batch original native Mie | 1.952265 | .74299 | 1.555425 | 990,132 |
| Exact batch+native reuse | 2.000969 | .76153 | 1.597015 | 986,012 |

Batch-only reduces complete optical CPU by **25.70%**, cold per-layer properties CPU by **36.11%**, selected as default. Reuse has no incremental speedup (stage CPU +2.5% vs batch); retain as optional exact experiment. Traced Python/NumPy peak grows by 43,206 B (+4.56%) batch; all returned stage arrays 215,040 B. Tracemalloc excludes native heap. Fresh independent processes each reproduce same full field hashes, whole-process peak resident Linux maxRSS original182,256 KiB, batch182,260 KiB, reuse182,128 KiB; all increased 768 KiB from pre-stage high-water. Whole process includes imported Python/native modules and canonical source caches; these are not device/runtime memory guarantees or isolated exact allocation peaks. Native dimensional maximum in actual mix 6,378 wavelength points per row, N=2,119, K=2,994: original max concurrent D+A+B arrays 115,760 B, reused D required at least47,920 B (vector capacity/allocator overhead not directly measured). Larger radii remain expensive (single 57µm pilot ~0.7s), no universal speedup.

`memory_probe.py` measures actual fresh-process maxRSS and native dimensions, not a guessed mobile heap. `results.json` contains all repetitions and field hashes; `resident-memory.json` independent memory replay. Cold optical speed gains do not mean proportional whole simulation speed, worker/browser/phone performance or valid calibration.

## Reproduction and QA

First restore canonical Q144 local data cache via the exact official URLs / SHA verification described in Q144 README, *not* substitute any optical dataset. Then:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python run.py
python memory_probe.py
python verify.py
python verify_memory.py
```

Independent `verify.py` **594,943 numeric/structural checks passed**, includes seven actual stage input replays, native old-vs-new full state/ledger/hash/arrays, direct per-layer moments, standalone above-drag optical-only, raw native E/A/g per-point parity, finite radius/tau and SW/LW/TOA conservation, actual no-mass/phase movement, refine and malformed support guards, parent scope restored. Original Q144 invalid-NaN request can emit its inherited NumPy cast warning before rejecting; candidate refuses before computation. `verify_memory.py` 24 additional resident-memory bookkeeping checks passed. All files compact, no complete publisher tables, no changes to older research or IX.

**GO:** exact batched compiled optical execution for tested Q150 scope. **NO-GO:** arbitrary off-grid interpolation or unverified lookup error bounds, measured calibration claims, dragging r>35µm, general or mobile throughput, and live IX changes. A future browser/WASM port may reuse the fixed quadrature and native recurrence after separate numeric, memory and runtime verification; actual-state derived moments are archived, not a universal LUT.
