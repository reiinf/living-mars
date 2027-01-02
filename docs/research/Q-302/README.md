# Q302 — raw durable checkpoint → exact warm presentation bridge (inactive)

**PASS as a local isolated integration; NO-GO for activating the live workflow on this evidence alone.** The active IX physical model, source commit, Pages and workflow are unchanged. This is not a second actual shadow run. No ZIP, raw engine shard or future anchor is committed; compact evidence and scripts only.

## Distinct clocks, distinct proofs

Pinned checkout `35583333c247d31c7b0909171360e4e0fe91cc23`, locked runtime Node 24.24.0 / Playwright 1.62.1 / Chromium 151.0.7922.34 per repository policy. Reuses Q294's **actual** successful seed artifact 18445349155 from run 53249785781: 441,748 bytes, SHA-256 `a8f1ba17dec0bdf1f6e672484e23fbfb1b8681ed0bf25a4c67edd092f928989e`. Read-only download, strict archive extractor, raw index/proof pins and 225 daily files independently validated; 224 is the last elapsed completed model day at actual seed time 2027-01-02 04:44:40.169Z. No credential/temporary download URL retained.

A and B are independently staged calendar presentation editions:

| | A | B |
|---|---|---|
| Calendar generation UTC | Jan 2 04:37 | Jan 3 04:37 |
| Hidden future endpoint UTC | Jan 3 04:37 | Jan 4 04:37 |
| Q196 full samples | 3503 | 3533 |
| Reserved tip checkpoint | day 261 | day 291 |

A predates the actual seed by 7m40s (same model day); it was **not** generated from that later artifact. The bridge checks deterministic daily lineage retrospectively. B is a **local** extension for a future calendar; it is not an actual future GitHub run or an authorization to publish forecast/history.

1. `raw-bridge.mjs`: actual seed seal → build sparse exact checkpoint normal entry point at B's calendar → Q287 independent suffix replay. 30 producer steps from day224, independent 30, retained all 225 old daily files byte-for-byte; raw B through day254. Local receipt has a different schema and cannot masquerade as an authenticated successful Actions proof. No future/day255+ files enter this raw durable proof.
2. Actual Q196 warm production for A→B (shared Q301 fixture) retains overlap and appends the necessary new coordinates. Raw checkpoints themselves do **not** contain the complete presentation sample (daily/phase/geochemical explanation); simply projecting `cp.frame` is invalid. The bridge restores each elapsed checkpoint and runs the actual sample getter (one next tick and explanation), compares all 255 archived integer day rows of both A and B plus 92 fractional cursor samples. QA reconstruction is extra test work, not the ordinary warm build's cost. From B raw endpoint, a hidden-only bank verifies seven days through A's prior reserved tip and extends 30 further days to B's exact future checkpoint. All 37 hidden anchors are checked, 44 daily and 37 fractional full-display comparisons. If a valid retained presentation tip is available, only the 30 newly needed suffix steps are necessary; the extra seven here independently bridge the raw-only state boundary. If the retained presentation cache is missing or incompatible, reconstruct exact samples from verified elapsed/hidden anchors or take the original Q196 cold path. Never repurpose a raw checkpoint as a finished visitor row.
3. `rollup-bridge.mjs`: verify original Q204 A rollups, exact source graph and both Q196 manifests. Reuse 2063 rows byte-for-byte. Compute the remaining 1470 rollups using original display functions over 2940 required exact stored sample coordinates, without physics (0 naturally missing). Deliberately remove/reconstruct two fractional sample points, one from an elapsed raw checkpoint and one from a hidden future anchor, each with one exact tick; both byte match. Independently generated *full* original Q204 B in locked Chromium from genesis serves as oracle, not the warm production path. All 3533 rows and all 148 compressed files plus manifest match byte-for-byte. No approximation or hidden client-side fallback.
4. `release-bridge.mjs`: isolated copy of actual Q295 A/B stage. Validate content-addressed immutable release files, exact inventory, CSS, transport descriptor pin and every referenced pool blob. Boot metadata binds both actual upstream manifest SHA values, including the bridge's byte-identical B rollup result. A and B each retain permanent daily and short-timescale future display; Q295 viewer keeps future coordinates hidden by elapsed cutoff (Q301 independent real browser verification). Verify B before committing a same-filesystem atomic pointer rename, using expected active pin and lock. A still valid after all six negatives (interrupted before rename, wrong expected pointer pin, wrong upstream snapshot pin, corrupt B-only packet, missing B renderer file, stale A downgrade after B). A remains unchanged and readable after B commits. This does not claim that remote GitHub Pages deployment or cross-build CDN invalidation is atomic; the production adapter still needs isolated actual remote test.

## Reproduce

From repository root, pinned source. Use pinned runtime from Q294 policy; environment variable `MARS_CHECKPOINT_CHROMIUM` points to exact verified headless Chrome binary; use pinned Playwright via NODE_PATH. Obtain actual seed artifact by authorized GitHub read (expired artifacts may no longer be downloadable; verify above exact size/hash, never substitute newer artifact silently). Use Q295 A/B recipe and Q301 shared fixture (see Q301 evidence), private directory `FIXTURE` contains `old-snap`, `new-snap`, `old-roll`, `roll`, `old` and `new` normalized transports plus `site/docs/research/Q-295` staged two editions. Original Q204 oracle generation:

```sh
BROWSER_EXECUTABLE="$MARS_CHECKPOINT_CHROMIUM" node docs/research/Q-204/produce.mjs "$FIXTURE/old-snap" "$FIXTURE/old-roll" old-roll-proof.json
BROWSER_EXECUTABLE="$MARS_CHECKPOINT_CHROMIUM" node docs/research/Q-204/produce.mjs "$FIXTURE/new-snap" "$FIXTURE/roll" roll-proof.json
node docs/research/Q-302/raw-bridge.mjs seed-proof.zip "$WORK" "$FIXTURE/old-snap" "$FIXTURE/new-snap"
node docs/research/Q-302/rollup-bridge.mjs "$FIXTURE" "$WORK"
node docs/research/Q-302/release-bridge.mjs "$FIXTURE" "$WORK"
```

`WORK` must not exist initially. Q204 oracle directories must be fresh. No repo-local output of raw shards required. Receipt files at this directory are the actual local run (calendar and artifact identities pinned; reproducible with same input). This is a fixed-fixture proof of integration, not generic future-date orchestration. Next step: generalize to verifiably compatible prior artifact + previous presentation bank under one shadow-run trust boundary, hold the old pointer if either proof fails, enforce checkout and release guards, then independently verify actual uploaded artifact and reader behavior. Root/live activation requires separate decision.

Independent Q306 checked 149 rollup files and 234 release/pool leaf inventory entries, with B active and A intact. Important recovery boundary: an OS error during directory fsync *after* successful rename can leave B committed even though the call throws. A real crash can also leave a stale lock; do not assume the previous pointer or automatically break a stale lock. A production recovery procedure must re-read and verify the actual pointer and release, reconcile the committed state, and release a stale lock only after proving no writer is alive. Current interruption test is before rename, not a process-kill/power-loss test.
