# Q-154 — actual published Q148 foreground-browser proof

**Research only.** No IX, deployment, full-weather or phone performance claims.

Opened exactly https://reiinf.github.io/living-mars/docs/research/Q-148/browser-benchmark.html in a fresh cloud Chrome 156.0.0.0 tab (Linux x86_64), initial title "Q148 isolated Mars optical worker lifecycle and frame test," script `./browser-benchmark.mjs`, CSS viewport 1348×936. Clicked "Run isolated benchmark", observed probe progress, then read the complete actual JSON result with `complete:true`. No login or site changes. The selected browser did not expose a documented mobile viewport/emulation transition; this is a desktop cloud browser run, not measured on a phone. Viewport size is CSS, not hardware.

## Source and controls

Eight current GitHub main source/manifest blob hashes independently fetched and matched exactly to the local Q148/Q142 dependencies, including HTML, benchmark module, client, optical module, workers, check and manifest. Browser displayed the expected script and scope. Executed Q148 harness verifies each referenced compressed fixture pack and raw array SHA before computation, and checks each result; it successfully completed all six source stages, all 144 measured main/worker jobs, and all lifecycle actions. Main repo/source identity + served behavior + actual fixture digest gates observed; precise HTTP-served JS byte digests not independently exported. We do not claim cryptographic byte identity of the Pages script from browser DOM alone. `github-source.json` holds the exact repo Git blob hashes.

Study controls verified against the actual matched source in the independent verifier: 3 rounds of 24 same six historical Q136 optical snapshots, four visits per snapshot each mode; alternating worker/main order (W–M, M–W, W–M) and idle window after each pair. The same Q142 arithmetic and strict frozen-archive reference checks are used; main path deliberately yields via setTimeout(0) between jobs, worker asynchronous single in-flight jobs. Shared rAF CSS-animation probe and timer every 16ms; longtask observer supported; idle timed to worker elapsed (actual difference +6.0, +8.3, +0.3ms). Visibility changes abort. Three rounds completed; 912,000 field-level reference comparisons in the six preflight plus 144 measured jobs. Preflight matches earlier observed Chrome report, worst 5.385e−10 J/m², max normalized error 0.007801 of allowed tolerance.

## Complete observed foreground results

Frame gaps are requestAnimationFrame callback intervals, not guaranteed displayed GPU frames. Each probe reports median/p95/max itself, and counts of >32ms and >50ms. All durations in milliseconds.

| Round | Mode | Window | Gap count | Gap median | Gap p95 | Gap max | >32 | >50 | Long tasks | Max long task | Timer median / p95 / max |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | worker | 754.5 | 44 | 16.7 | 16.7 | 16.8 | 0 | 0 | 0 | — | 0.2 / 0.7 / 4.9 |
| 1 | main | 1130.6 | 48 | 16.7 | 50.0 | 116.7 | 8 | 3 | 4 | 66 | 16.3 / 52.9 / 110.0 |
| 1 | idle | 760.5 | 45 | 16.7 | 16.7 | 16.8 | 0 | 0 | 0 | — | 0.2 / 0.9 / 9.7 |
| 2 | main | 982.3 | 56 | 16.7 | 16.8 | 33.3 | 2 | 0 | 0 | — | 15.6 / 28.6 / 31.2 |
| 2 | worker | 850.2 | 50 | 16.7 | 16.7 | 16.7 | 0 | 0 | 0 | — | 0.2 / 3.1 / 7.3 |
| 2 | idle | 858.5 | 50 | 16.7 | 16.7 | 16.8 | 0 | 0 | 0 | — | 0.2 / 0.3 / 1.3 |
| 3 | worker | 668.7 | 40 | 16.7 | 16.8 | 16.8 | 0 | 0 | 0 | — | 0.2 / 0.6 / 3.3 |
| 3 | main | 790.9 | 44 | 16.7 | 16.7 | 50.0 | 1 | 0 | 1 | 65 | 8.0 / 21.3 / 57.4 |
| 3 | idle | 669.0 | 39 | 16.7 | 16.7 | 16.7 | 0 | 0 | 0 | — | 0.2 / 0.5 / 0.8 |

Pooled counts: worker **0/134** gaps >32ms; main **11/148 (7.43%)** gaps >32ms, **3/148 (2.03%)** >50ms; idle **0/134** >32ms. Worker and idle zero reported long tasks; main five, largest 66ms. Note threshold is strictly greater than, so exact 50.0ms in main round 3 is not counted >50ms. No pooled p95 calculated from per-window summaries (raw frame arrays not returned). Individual job timings were exposed; across 72 each, actual median worker compute elapsed 23.8ms, transfer-inclusive median 24.55ms; main synchronous calculate+check median 27.8ms. Worker still takes longer than one 16.7ms frame, but does not occupy main thread for that period in this controlled test. This is the meaningful distinction.

## Real browser lifecycle

Actual six source checks, busy rejection leaves caller's unposted buffer intact, invalid worker request refuses and valid retry succeeds, immediate terminate/restart leaves canceled job unaccepted. Browser actual controller recorded 2 starts, 85 posts, 81 accepted results, 1 worker refusal, 1 aborted job, 0 fatal, 0 pending, max pending 1, 0 stale replies observed. Explicit accepted-counter gate confirms canceled job not committed; *there was no stale delivered response in this browser run*, so synthetic old-generation/wrong-ID rejection remains evidenced by prior Q148 actual Node lifecycle tests, not falsely claimed as new browser occurrence. Worker and main probes together perform 144 archive checks; 72 worker commits plus preflight/lifecycle 9 = 81. 3,899,920 total input/table bytes and 3,939,840 result bytes independently reconcile exactly. One 320-row input 40,960 B, result 48,640 B, table 250,120 B each start. No code change.

Browser main-only `performance.memory` after completion: usedJSHeapSize 15,650,342 B, totalJSHeapSize 20,376,062 B, limit 4,395,630,592 B. Not worker heap/RSS, peak or phone memory. Q148 controller one-worker/single-row typed-array bounds remain source/code evidence, not actual browser resident memory. Worker teardown occurs after captured state (state ready, pending zero); browser report then completes. No production terrain/WebGL workload attached.

## Independent QA and interpretation

`verify.py` passes **200 checks**: current eight GitHub source identities, twelve methodology source controls, independent archived fixture identity, six preflight stage metric comparisons against prior browser report, all nine foreground windows, equal job counts, threshold/summaries consistency, distinct worker/main/idle aggregates, and real worker posting/transfer accounting. Result data are transcribed directly from observed complete browser DOM with times rounded to its meaningful 0.1ms; no synthetic missing frame gaps.

Limits: short single-machine foreground experiment; order partly counterbalanced (2 worker-first, 1 main-first), JIT, GC and background load can explain variation (e.g. main round 2 no long tasks vs 4 in round 1). Main yields each job, unlike worker continuous async scheduling; per-job wall times exclude main inter-job pause but window duration includes it, so do not equate aggregate throughput ratios with pure compute. 50/100ms pre/post animation windows reduce exposure and both use same probes. Idle windows match worker not the longer main duration; counts and denominators stated, not directly infer equal-window hazard rates. Browser frame callbacks don't prove raster presentation, touch input latency or 3D terrain FPS. A future benchmark should gather raw frame intervals, foreground elapsed timestamps and longer randomized repeated sessions; include actual WebGL map and representative phone hardware, thermal throttling and explicit navigation stress.

## Safe recommended integration policy

- Keep optical source computation in a **single reusable worker**; never put the expensive source solver on the rendering/main-thread critical path. Send one finite snapshot when previous accepted step has completed, with generation+sequence gating and bounded chunk/table sizes. Main animation may continue at rAF using the last **verified completed** visualization.
- Dispatch and render cadence are independent: do not require a physics job every display frame or queue one per rAF. At most one outstanding compute, no unbounded backlog; commit complete current-generation results only. On world change or navigation cancel/restart and reject old replies; wait for worker retirement. On errors keep previous verified state, show pending/error status, pause physics rather than silently compute on main or invent the new state. Avoid cancellation on every frame.
- Foreground render rate and worker cadence can be adapted independently based on actual measured device pressure; optional spectral diagnostics off during normal display. Background visibility can pause UI/dispatch as policy, preserving physical time semantics rather than skipping solver steps. No physics approximation or IX switch endorsed here.

**GO:** isolated Q142 optical worker is genuinely functional in this one desktop cloud Chrome foreground test; worker-based scheduling showed zero >32ms gaps under its tested load versus visible main-thread stalls. **NO-GO:** universal smoothness, phone or full solver performance, any claim of zero future jank, physical/IX adoption.

Reproduction: after publication of Q148 navigate to Q148/browser-benchmark.html, click Run and keep foreground. Local evidence audit: `python capture.py && python verify.py`. No modifications of Q148 or any other research block, BACKLOG, IX or live app.
