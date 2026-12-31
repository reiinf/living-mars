# Q-148 — live browser evidence and bounded worker lifecycle

**Research only.** No IX, deployment, full-weather or phone performance claim. The actual existing Q142 numerical worker is unchanged.

## 1. Existing published browser harness — actually run

Opened exactly https://reiinf.github.io/living-mars/docs/research/Q-142/browser-test.html in a fresh cloud Chrome tab; actual title "Q142 local worker verification", no login. Chrome 156.0.0.0, Linux x86_64. The page initially rendered "running", then completed its full JSON report. All 16 expected archived case names, each expected field count and all 3 measured repetitions passed. The working modules, fixture loading/decompression, worker initialization, 3-repetition flux/group checks and malformed-request handling were demonstrated by the rendered report. The harness explicitly checks sender-side transfer detachment; a failed check would have produced an error rather than this complete report. Browser did not provide raw output arrays or a per-file HTTP digest from this report; exact served bytes not independently hashed. Q148's new verifier/harness adds SHA checks for a future execution. Local Q142 dependency/fixture SHA independently checked.

Recorded browser metrics (dom result transcription in `published-browser.json`, timings rounded to displayed 0.1 ms):
- 74,632 flux entries and 342,652 sampled spectral diagnostics per complete 16-case pass, **1,251,852 scalar comparisons across three repeats**. Identical reported parity metrics between repeats, not a byte-identical cross-browser promise.
- 55,826 flux and 322,259 diagnostic entries exactly equal to native archive per pass; maximum Q130 flux error 2.93e−12 W/m², Q136 integrated source error 5.385e−10 J/m², sampled groups 9.314e−10; max observed normalized error 0.007801 of allowed acceptance.
- All nine Q142 browser malformed optical guards returned the same error text as Node. Browser startup + table transfer 300.3 ms.
- The published harness counted **366 requestAnimationFrame callbacks** during fixture loading and computation. This confirms callbacks ran during the asynchronous harness, not frame rate, latency or absence of dropped frames; elapsed foreground interval, long tasks and frame-gap distribution were not collected. Do not infer phone smoothness.

Representative independently observed medians (ms, actual 3 repeats on each case):

| Snapshot | Browser worker elapsed | Browser transfer-inclusive elapsed | prior Q142 Node worker thread CPU | prior Node transfer-inclusive elapsed |
|---|---:|---:|---:|---:|
| Q130 archive22 both | 6.0 | 6.7 | 4.61 | 6.21 |
| Q130 mixed320 both | 50.6 | 51.3 | 37.50 | 40.16 |
| Q136 cloudy first | 22.1 | 22.6 | 8.73 | 12.00 |
| Q136 cloudy last | 20.3 | 20.8 | 8.76 | 11.47 |
| Q136 clear first | 19.8 | 20.2 | 8.98 | 10.80 |
| Q136 clear last | 17.9 | 18.5 | 8.07 | 10.78 |
| Q136 sol first | 21.6 | 22.1 | 10.07 | 13.14 |
| Q136 sol last | 23.6 | 23.8 | 11.85 | 13.19 |

Different machines/runtimes and browser elapsed vs Node thread CPU, not controlled cross-platform speed comparison. Browser wall prevents presenting Node's 8–12 ms as browser timing. Full coupled Python weather not ported. Each real browser source case still executed in ~18–24 ms median worker elapsed, not main-thread compute.

## 2. Actual Node lifecycle tests, reusable browser-compatible controller

`client.mjs` wraps the unchanged Q142 worker with a finite state machine: explicit init, ready/busy, failure, abort, restart and close. A monotonically increasing request ID and worker-generation guard reject stale responses. One in-flight request; excess/unowned/oversize controls reject before transferring input; actual malformed content sent to worker fails atomically and allows valid retry. Fatal protocol/worker error and timeouts terminate; retirement awaited before fresh worker allocation (hung retirement is fail-closed, not a license to accumulate isolates). Actual data buffers are transferred/detached, not cloned after acceptance. No diagnostics payload on the Q136 production-style path. Browser adapter uses real module Worker, Node adapter real worker_threads.

`node-lifecycle.mjs`: 230 runtime checks, six actual Q136 source fixtures (all three runs + chunk1 byte-identical against Q142 archived Node outputs); 42 accepted production-style jobs, 13 aborts, 1 finite worker refusal, 2 fatal failures, 16 real starts, 74 total posts, 2 intentionally injected stale responses ignored. Real worker explicitly terminated while busy and restarted; real unexpected exit while busy failed closed and recovered. Separate synthetic tests replay response from old generation and wrong request ID, inject malformed current-ID output, simulate a silent transport timeout and stalled retirement. These are labeled as synthetic, not alleged browser incidents. All checks passed. Maximum concurrent actual live worker **1**, final live **0**, max pending **1**. 6,377,600 B transferred total across tests; only 2,042,880 B accepted result bytes counted.

12 repeated real abort/restart/recover cycles with one worker, pending zero after success; process memory sampling after forced GC: RSS 99.69–100.41 MB, host main heap 7.780–7.940 MB, host main arrayBuffers 1.960 MB unchanged. Process maxRSS 98,056 KiB. Sampled values are not true continuous peak nor browser memory, and retained fixtures/results or caller-owned buffers count against the process. Numeric raw bound for controller-owned master + worker table 500,240 B, one input 40,960 B, result 48,640 B, Q142 single-row scratch 40,152 B (total 629,992 B **raw numeric working payload**, excludes runtime/GC, metadata, temporary init table buffer and caller references). With one worker and bounded in-flight queue, repeated aborts do not accumulate live worker isolates.

## 3. Improved isolated browser foreground and lifecycle harness — prepared, **not run live**

`browser-benchmark.html` / `browser-benchmark.mjs` uses published Q142 table/fixtures, SHA-verifies each compressed pack and each raw array before use, six archived Q136 stages and exact Q142 worker. It tests worker transfer ownership, busy refusal, invalid request/retry and immediately canceled job/restart without stale acceptance. It runs three 24-job worker versus equal-job main-thread synchronous controls in alternating order plus matched idle windows, records foreground frame gaps (median/p95/max, >32/50 ms), timer drift, longtask entries and optional nonstandard main-memory API; refuses hidden/background measurements. The worker control is portable, tested locally as above; this new **browser** harness was not publicly served or executed in this task. Q142's already-published page was the only live browser test. No browser memory or improved frame-gap result claimed. Future run: after Q148 publication open public `docs/research/Q-148/browser-benchmark.html`, click Run, keep foreground, inspect full report. Never open in production IX page.

## Reproduction and QA

```sh
node --check client.mjs
node --check browser-benchmark.mjs
node --expose-gc node-lifecycle.mjs
python verify.py
```

Independent `verify.py` passes **285 checks** verifying archived dependency SHA, original packed reference/output identity, browser counts/residuals/3-repetition timing metrics, real Node worker result hashes, input/output accounting, finite/restart outcomes and sampled memory bounds. Browser report evidence is a transcription from observed DOM, not a raw array export or browser substitute. No changes to Q142 dependencies, BACKLOG, IX or live app. GO for verified optical browser capability in this one real cloud Chrome + bounded local lifecycle; NO-GO for whole solver, general smoothness, phone or newly prepared browser lifecycle claims before running that harness.
