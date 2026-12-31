# Q196 — LM09 exact precomputed snapshot producer (IX research prototype)

No change to IX physics, source, clock, existing Actions YAML, published site, history or deployment; no paid runners. A future serverless static playback model is prototyped separately. Producer calls **actual world.sample(modelMs)** for every record, complete unrounded returned s including global/region fields, phase stocks, daily causes, chemistry, escape, geology and notes. No forecast generator, scripted future, or resource additions. Only fixed calculated frames can be shown; physical between-frame values are not interpolated by the producer. No new UI integration here (Q197 consumer separate).

## Exact runtime compatibility

Existing published Q21 checkpoint metadata uses **Chrome for Testing 151.0.7922.34**. Node 24.24.0 math fingerprint differs (0bcee… vs published 79bc…); producer correctly rejects that checkpoint in Node, computes a separate exact same-IX Node identity by canonical genesis checkpoint and restore. Node fixture is only research, **not a replacement for published math**.

A second production-compatible path has been implemented and **actually executed locally** with existing .github/checkpoints/install-runtime.sh, locked SHA-256 Chrome archive, Node24.24.0, Playwright1.62.1. No changes to lock or existing source. It loads only public immutable engine files in isolated loopback browser, computes same exact published math fingerprint 79bcbe99fa9e999c09a43b8e86420bc7906b578f99d20cb502a2e4de7a004b7d, accepts compatible published checkpoint and validates all seeds in Chrome, no Node reinterpretation. Chrome batch calls of 16 frames bounded. Locked runtime locally installed with temporary npm cache (first default cache denied, second succeeded). No actual GitHub runner job or Pages deploy executed. Future workflow should use this same locked browser, not switch arithmetic. Additionally actual public Pages Q21 index fetched read-only: generated 2026-12-31T07:05:39.648Z, exact tip day167 and 3 shards; same runtime/revision, all shard hashes checked. Locked Chromium exact tip matched fresh genesis, then 91 actual future samples through 2027-01-01T10:37:00Z matched fresh calculation in full JSON from public tip. This verifies continuity of the live published history, not just repository day0 seed. Optional producer publishedCheckpointDir accepts a restored local verified public Q21 cache.

## Frame format and coverage

Manifest schema living-mars-snapshots-v1, identity explicit world/revision/epoch/clock and engine/world/clock/runtime math hashes; identitySha256 hashes exact JSON serialization including key order. Producer runtime, engine file hashes and original clock policy included. Coverage endpoints are inclusive integer model timestamp and UTC milliseconds; generated UTC fixed in evidence. utcMs=clock.firstUtc(modelMs) including exact model-day boundaries even if inverse falls between integer UTC milliseconds.

Two tiers:
* archive: exact daily model boundaries since genesis + terminal partial endpoint; daily stride independent of observation tempo.
* recent: rolling 24 real hours history plus future through next existing 04:37 UTC scheduled job plus six real hours reserve. Regular UTC time-grid anchored to UNIX and explicit start/end, exact model day boundaries and clock-policy changes inserted. At current ×30, one real day=30 model days; at fixed as-of 2026-12-31 07:00 UTC next run 2027-01-01 04:37, reserve ends 10:37; current coverage extends 27h37m real future (~34.52 model days), not a claim scheduled job will actually execute.

Gzipped content-addressed chunks/<sha>.json.gz schema living-mars-snapshot-chunk-v1, identitySha256, tier, records=[{modelMs,utcMs,s:full actual sample}]. Descriptor includes compressed SHA/bytes and raw SHA/bytes, count and exact range, max32 records and 768KiB raw/compressed hard cap per chunk. Adjacent chunks share identical endpoint. Cross-tier duplicates verified equal. Chunk partition by fixed UTC buckets or anchored model-day groups; adjacent groups overlap one endpoint; stable full chunk addresses for reuse. Overlapping common coordinates must match exact, but prior off-grid terminal partial points and fine records outside rolling retention can age out; permanent daily boundaries remain. Coverage end caps at canonical model horizon; no invented later snapshots.

Cache previous manifest and checkpoint tip validated by shape/hash/identity and exact grid; on same identity never regress generated time or coverage. Reuse verified full record and chunk, resume exact prior checkpoint if new earliest missing day permits. Freshly sample common endpoint with current restored world and compare. Write content-addressed files/checkpoint first, check entire candidate manifest and all referenced artifacts before atomic rename manifest LAST. On corruption, incompatible runtime/revision, stale or unexpected regression fail closed, old manifest unchanged; explicit local repair from exact start allowed. Stage copies only active manifest references to a fresh directory, validates, then atomically renames; excludes orphan chunks produced by a failed stage. Old immutable cache files stay until separate safe cleanup. Prototype assumes a locally restored cache; a future standard Actions job may restore last verified published artifacts (via hash-validated transfer), or cold build same historical state from compatible checkpoint; transport/workflow integration not implemented here.

## Results

Fixed 5-hour illustrative **complete** fixture range (05:00–10:00 UTC around 07:00) archived for two numeric identities:
* fixture/ Node research identity bf512a…; manifest SHA4d83394d0f4e77b36951119ba142843738f53852848d47753937277980fceb5d, 232 unique full samples (193 at/before as-of,39 future),12 chunks compressed501061B, manifest7762B. Independent byte JSON of every sample and exact tip matches fresh Node genesis. Q197 consumer coordinated.
* chrome-fixture/ locked published-compatible Chrome identity ab0c8f…; same time grid, 232 unique full samples/12 chunks501045B, manifest7771B; SHA ac2aba602c556b0b21b124b441bd0762e13660e07b7cb1321ecc71544af72525. Independent exact locked 232 sample comparisons and 467 checks; 220/232 Node samples differ in JSON so cross-runtime rejection essential (chrome-fixture-verification.json). These fixtures not the full default horizon; complete illustrative subset each.

**Actual full default interval** (24h past+future to next04:37+6h reserve), held same fixed as-of and same IX:

| recent UTC cadence | all unique frames | chunks | gzip data | producer wall Node local | independent exact samples |
|--|--:|--:|--:|--:|--:|
|5 min|823|36|1,651,582 B|2.562 s|823|
|2 min|1752|75|3,229,070 B|6.382 s|1752|
|1 min|3300|139|5,825,198 B|8.879 s|3300|

Every full sample JSON compared to independent direct Node genesis, exact checkpoint at day201. Data size excludes manifest (17.3/32.8/58.2KB) and exact 4.3KB tip. Max compressed chunk54.9KB, raw hard cap768KiB. Node process RSS sampled after build 234/354/521MB in sequential process, not peak or client memory; all local shared-host timing.

**Locked Chromium actual full 5min default** first 823 unique samples independently checked fresh locked browser from genesis, exact day201 checkpoint; 36 chunks1,651,779B, 21.840s producer elapsed (excluding binding/Chrome initial start, installation and independent verification; Node CPU not browser CPU). Published fingerprint compatible. Second full next-day run from exact warm day201→231: 853 unique, 319 new +534 reused, 21 chunks reused, 37 chunks1,714,323B; 7.396s producer elapsed, all853 independent direct samples and exact checkpoint match. Node/Chrome arithmetic identities kept separate, no source changes.

Node fixture independent QA1180 checks: all232 initial,234 warm,234 explicit repaired + direct after simulated failure; exact old-new overlapping220, actual seed day170, reused220/234,8 chunks reused, same deterministic manifest after corrupt chunk recovery. Stale generation, coverage regression, corrupt digest, incompatible identity and before-commit failure rejected. Old manifest hash unchanged on interruption. Stage copied only13 active files/512753B from 18-file cache containing orphans. Between-record direct value differs as expected; nearest saved frame distinct and exact. No client solver. 

Recommended initial 5-minute rolling detailed cadence, exact boundaries inserted and daily archive: 5 real min = 2h30m model at ×30, closest regular sample up to ±1h15m model; day boundaries extra. 2/1 minute viable if desired; UX needs user test. No daily fine-history retention beyond rolling window until measured.

## Capacity / operational constraints

Official [GitHub Pages limits](https://docs.github.com/en/pages/getting-started-with-github-pages/github-pages-limits): site 1GB maximum, soft100GB/month bandwidth, deployment timeout10 minutes. [Standard public runner](https://docs.github.com/en/actions/reference/runners/github-hosted-runners) ubuntu-24.04: 4 vCPU,16GB RAM,14GB disk, [standard public usage free](https://docs.github.com/en/actions/concepts/billing-and-usage), no paid runner. Local benchmark not a measurement of actual GitHub VM or deployed content. Logical checkout inventory 388.58MB at measurement excludes .git/.github/Q196 and is approximate because concurrent work; projected headroom 611.42MB, see capacity.json. Current measured per daily archive frame ~2.19KB compressed incl overlap; at ×30 an additional real day ~66KB archive. Naive constant current-IX size extrapolation to full 36,526-frame limit ~80MB (NOT full-cap validation, future s complexity can grow). First uncached selection data worst measured ~72KB manifest+one chunk, plus existing UI assets; do not download all 1.65MB for one view. 5-minute recent ring ~1.21MB fixed-size nominal current state, not accumulating all fine frames. Long history full-cap memory/index production limits not validated; stream archive groups and hierarchical index when needed; enforce caps and avoid runaway retention. Existing research archive itself large; measure staged actual inventory each deployment. Current timer skip logic (only 128-day boundary) must be revised on future explicit integration because precomputed future requires daily horizon renewal. Keep previous valid site on late/missed job; player must stop at last frame with status, not compute new physics locally.

## Local reproducibility (no deployment)

From repository root, small research Node fixture (identity not production math):

    node docs/research/Q-196/producer.mjs /tmp/new-fixture 2026-12-31T07:00:00.000Z 5 2 2026-12-31T10:00:00.000Z
    node docs/research/Q-196/verify.mjs
    node docs/research/Q-196/benchmark.mjs

Existing locked browser exactly as Actions, fresh directory and optional temporary npm cache:

    npm_config_cache=/tmp/mars-npm-cache bash .github/checkpoints/install-runtime.sh /tmp/mars-q196-runtime
    export NODE_PATH=/tmp/mars-q196-runtime/node_modules
    export MARS_CHECKPOINT_CHROMIUM=/tmp/mars-q196-runtime/chrome-headless-shell-linux64/chrome-headless-shell
    node docs/research/Q-196/chromium-test.mjs
    node docs/research/Q-196/verify-chrome-fixture.mjs
    python -B docs/research/Q-196/public-checkpoint.py
    node docs/research/Q-196/public-seed-test.mjs
    node docs/research/Q-196/producer.mjs /tmp/new-full-cache "$(date -u +%Y-%m-%dT%H:%M:%S.000Z)" 5
    node docs/research/Q-196/producer.mjs stage /tmp/new-full-cache /tmp/new-static-snapshot-directory

Benchmark/test scripts use explicit named temporary caches; rerun in a fresh temp directory or remove only your own previous generated cache, never production data. Actual daily build needs source revision/clock runtime fingerprint pinned, artifact promotion separately authorized and reviewed.
