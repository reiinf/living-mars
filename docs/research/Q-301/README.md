# Q301 — переход между изданиями с одной картой

**GO исследовательский кандидат, NO-GO основная публикация.** Здесь не изменены основной сайт, Q286, действующий workflow или модель IX. Исходный HEAD `35583333c247d31c7b0909171360e4e0fe91cc23`. Q295 создаёт скрытый второй полноценный интерфейс до принятия нового издания. Это избыточно, когда меняются только совместимые проверенные данные. Q301 оставляет единственный исходный DOM, карту, контролы, сравнение A/B, раскрытые панели и их JS состояния. Временно живут **два workers данных**, но не две карты. `globe.js` в действительности использует Canvas2D, не WebGL; тестовые счётчики WebGL равны нулю в обеих версиях. Не выдаём сохранение Canvas2D за измерение WebGL/GPU VRAM.

Восстановление после сброса VM: исходные скрипты воспроизведены из предыдущих точных команд, исходные данные заново сгенерированы тем же pipeline и проверены. Здесь **повторный измерительный прогон**, не старый утраченный файл доказательств. Старые измерения не имитируются.

## Реальные данные и способ перехода
Собраны две полные Q196 серии с locked Chromium 151.0.7922.34 (archive SHA256 `3cfc2bd00d1bafcf8a68dc74c9c92bb7150ddc8d26ade948a776316e1cec4f14`), Node24.24.0, Playwright1.62.1, esbuild0.25.12. A выпущена 02.01 04:37 UTC (3503 записи), B — 03.01 04:37 UTC (3533), покрытие 04.01 10:37 UTC. Warm Q196 A→B: взято 2063 прежних записей/84 неизменных файлов chunks, рассчитаны 1470 новых, checkpoint seed day261→tip291. Q204 новой серии 590284 проверок. Использован точный публичный Q286 для presentation A (изначально f9715392) и вновь рассчитанный B на новом HEAD. Q295 нормализация подтверждает 2063 полных совпадающих строк, включая 262 суточных; 1470 новых, из окна ушли1440 старых минут, суточные не потеряны. 38 одинаковых групп+2 daily, 2197934 B. Физическая identity одинакова `ab0c8f7dfcaee9c07b9dc29eefc010efd1df2aea5eaefbb2a2a3498e92491212`.

Q301 current renderer uses stable facade over mutable verified data source. Candidate worker reads immutable Q295 pool (same-origin, lengths/hash, verified CacheStorage), starts its newest→oldest buffer privately, does not update visible archive extent. Compatible identity, descriptor, same world/clock, CSS and complete selected exact row (modelMs/UTC/s/interval/windows) checked. Captured A/B states revalidated at exact respective coordinates. User navigation during prep invalidates attempt; unchanged existing DOM/camera/details do not need serializing and reapplying. Check final active pointer before selecting candidate current, then compare latest cutoff/current visible cursor. After all checks, source and timeline coverage switch and `paintVerified` runs in a single synchronous JS turn. If that throws, old reader/coverage/journal and verified old frame are restored and repainted synchronously; if restoration itself fails hide unsafe display and show readable recovery shell. Candidate terminated on refusal; old worker terminated only after successful paint. Only then public progress and resident debug API change. Old fine minute out of new grid keeps previous edition visible instead of silently choosing a neighbor. Auto-check every 60s in visible tab, no packet fetch if pointer unchanged, 8s bound pointer/descriptor HTTP and bounded candidate readiness/exact wait, explicit status and retry. Existing Q295 same-origin immutable publication trust boundary remains; no defense claimed against malicious same-origin executing code.

## Реальный Chromium
**92 browser checks повторно PASS** (72 core + 20 race/rollback/clock).
- 1360 archive day100 and two A/B captures: full exact row hash `546f89be62389815497e6c92abd7bee8bc908f7bcf0b7587d71225d8bb3f0ced` both sides. During delayed new bootstrap old values remain, same actual canvas object before/during/after, no iframe. On no-store HTTP server, candidate 43 logical fetches, 37 CacheStorage hits/1998781B, 6 actual HTTP/108211B, 39 packet decodes; zero repeated HTTP for shared loaded packets. Duplicate pointer does not fetch any packet.
- 390 old archived minute modelMs1814992556595 / UTC1798778220000 missing from B: refuse, exact prior data remain, user chooses day100 and successful retry.
- 320 expired live old at UTC1798972620000: corrupt B bootstrap refuses; old data remain; actual timer callback (60s accelerated to1s only in test) retries and switches to UTC1798976220000 exact B row hash `241bc760b2f44b05c111ebcbbc2716917100f3b2b8ba9696dd3ab7e0a4f4127f`; stays live.
- 390 held candidate, user changes day100→day120; refusal leaves selected day120. Injected one-shot actual DOM setter paint error rolls back, 9 MutationObserver observations all exact old selected date/pressure, successful retry same full row hash `78b3810546d25343d91d7706bcf6de52402d50ade0901d6b6a9289e1c2bb0fdc`. During held final pointer wall clock advanced two minutes; current selected after verification UTC1798976340000 exact expected hash `d58b71593e90483e85ac6c790dcc586ff6a7011f02074d7d18429f6fa9669a22`.
- CSS bytes exactly Q293 SHA `3df578deb9ad6a6e84baa09515d2a1df8a866a3aa98933bbd29dd48741eaecb1`; recovered application bundle SHA `48a0a8b9a67852137f6053b56ee393094165bceb61e9e4ebb7b2a8308e5d1f16` **exactly matches previous run**; solver module HTTP requests zero. Tests real local Chromium desktop/mobile-size viewports, not real phones or public Pages.

## Парный resource measurement
Each case separate Chromium process/context, equal width and fixture, fixed current wall time; old A full available history, day100 selected. Hold **same** new-only historical packet `group-630a89c074080a6db3065f4a9c1dccd05fb5b21145485011506f7246d7e20762.bin` after candidate current initialized. In Q295 wait for actual second map ready; in Q301 wait for candidate worker. CDP SystemInfo process IDs, Linux `/proc/<pid>/status` VmRSS summed across reported Chromium processes (renderer/browser/GPU/etc); 5 baseline, 8 held samples about120ms apart, 5 after commit. This aggregate RSS double-counts shared mapped pages, is not PSS, VRAM, total true system RAM, whole-process instantaneous maximum, or a real device benchmark. `Memory.getDOMCounters` includes detached nodes/documents until GC; actual canvases counted in live pages/frames. One paired run/width, no claim of statistical distribution. Memory measurement ran sequentially rather than concurrent with correctness tests; other VM work can influence absolute memory.

| width | Q295 peak sampled hold MiB | Q301 | difference | Q295→Q301 maximum held DOM nodes | live canvases |
|---:|---:|---:|---:|---:|---:|
|320|524.72|473.45|−51.27 (−9.8%)|8139→4379|8→4|
|390|524.24|476.22|−48.02 (−9.2%)|8133→4380|8→4|
|1360|571.18|511.99|−59.19 (−10.4%)|8127→4378|8→4|


In Q301 the second worker still holds some overlapping verified data before commit; cache hits avoid network but do not avoid decoding. No claim unlimited large archives/low RAM. Raw process by-type samples, actual measured document/node/canvas counts and full browser outcomes retained in `results.json.gz`.

## Remaining promotion gates
- This is a fixed initial A research fixture with tested rollover to B; on fresh entry it still starts with pinned A and then checks active pointer, not a fully generic first-load active release mechanism. Integrate and verify current pointer at first open, with accessible loading shell and failed-manifest behavior, before deployment. No public page changes now.
- Same-origin trusted immutable publication, renderer source compatibility and actual published artifact bytes must be verified; Q295 trust caveat remains. New renderer source changes themselves require deliberate reload/versioning. Archive minute retention policy remains open.
- Device clock rollback is already handled by base reader; this cycle's rollover clock test advances two minutes, not a new whole-device rollback campaign. Failure during synchronous render explicitly tested once; repeated rollback failure uses hidden unsafe display and recovery message, not claim of universal recovery.
- Test real public HTTPS, slow network, cache eviction, low-RAM actual mobile device, longer archive and first-open dynamic pointer before promotion. Source-only reproduction, no public demo or VM-specific backup.

## Reproduction
Use Q295 README pipeline with exact versions and HEAD above; run Q196 first at A=2027-01-02T04:37:00.000Z then warm B=2027-01-03T04:37:00.000Z in same cache; stage both before replacing manifest. Q204/Q274/Q281/Q286 next B, normalize actual Q286 A and newly generated B, prepare Q295 releases and setup view (root assets symlink only local). Then:

    R=$PWD; A=/tmp/mars301/fixtures; P=$R/docs/research/Q-301
    node "$P/prepare.mjs" "$R" "$A/site" "$A/old" "$ES"
    node "$P/verify.cjs" "$A/site" "$A/old" "$A/new" "$A/overlap.json" /tmp/verify.json "$BROWSER_EXECUTABLE"
    node "$P/measure.cjs" "$A/site" "$A/old" "$A/new" "$A/overlap.json" /tmp/measure.json "$BROWSER_EXECUTABLE"
    node "$P/verify-races.cjs" "$A/site" "$A/old" "$A/new" /tmp/races.json "$BROWSER_EXECUTABLE"

Only research code + compact reproducible proof included. Q295 and Q286 remain intact.
