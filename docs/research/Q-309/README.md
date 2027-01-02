# Q309 — general UTC producer, actual two-run raw lineage, warm exact presentation

**PASS local inactive research. No Actions invocation, publication or live change.** Source checkout `d2040ae6da47ac5e7ebac74bd1bee737a50ab243`, locked runtime Node 24.24.0, Playwright 1.62.1, Chromium 151.0.7922.34. This generalizes the Q302 fixed calendar test without changing Q196 or IX.

The reader can receive a static current-at-open minute and archive; all dynamics are computed on the server. Current UTC is floored to one minute, never a future minute. Next scheduled daily instant is strictly next 04:37 UTC; reserve 6h (same Q196 policy), giving an internal end at 10:37 UTC the following day. When running before 04:37, reserve is through the same day's 10:37. This corrects the Q302 README's calendar endpoint label; its actual retained data already extended through 10:37 UTC, not 04:37. The reserve is **NOT** a visitor-accessible forecast. Q295/Q308 reader applies elapsed UTC cutoff before selecting any row; Q309 verifies current row exactly, but the raw full presentation files contain hidden future rows intentionally. No guarantee of future bytes being secret. Never publish raw shards.

## Verified inputs and trust

Two actual successful Q294 runs were independently authenticated with GitHub API and artifact downloads by orchestration/Q313; both jobs build and roundtrip completed successfully. The exact external test descriptor `actual-input.json` records verified IDs, times, branch, metadata and byte/manifest/proof pins; its independently supplied SHA-256 is `7b04ba3c0dd8aec3ef7ed4658803aba891feeda806f429a21c1a0ebacaec0185`. Generic dates are NOT hardcoded in producer; this file is the historical actual-input fixture, not a forever trust policy. ZIPs not committed.

- Seed: run53249785781, artifact18445349155, completed04:45:36 UTC, 225 daily paths through day224.
- Append: run53253565718, artifact18447857213, completed05:23:25 UTC, 226 daily paths through day225. All 225 old descriptors and bytes exact, parent metadata exact; one actual suffix day.
- Producer CLI accepts independently provided trust descriptor **and expected digest**; validates archive bytes via strict extractor, identities, chronology, expiry, lineage and full raw state. No digest calculated from untrusted public content and then accepted as a pin. Production authenticated metadata supply remains a distinct gate, not implemented as CLI magic.

The other input is a retained previous **presentation snapshot manifest** with independently verified expected SHA, never mutable Pages manifest hash obtained at runtime. All immutable chunks and checkpoint refs are checked and copied to private staging, then verified again. Prior tip is compared to raw lineage by direct locked-runtime checkpoint equality; full prior displayed day sample must match too. Reuse earlier full sample rows. Build/stage uses Q196 unchanged with the verified raw sparse dir rather than a public source, then checks current exact row, every overlapping sample, every elapsed daily archive and horizon. Physical verifier/contiguous raw replay is independent Q287.

The raw lineage gate produces a local-only receipt with distinct schema (not Actions proof). It verifies new completed days only, zero work if same day; previous raw files byte-identical. Maximum raw history 2000 days in this prototype, maximum new daily suffix60, maximum past raw→retained forecast-tip bridge60. Corrupt/missing/incompatible or stale state fails closed; old presentation does not advance. On legitimate cold start/missing presentation, existing Q287 cold full canonical proof and Q196 cold presentation path are necessary, not guessing at partial state; this warm CLI deliberately requires retained presentation.

## Actual verified three runs

| run | UTC | raw days advanced | reused sample rows | new sample rows | raw→retained tip QA steps | presentation engine seed→tip |
|---|---|---:|---:|---:|---:|---|
| A controlled | Jan2 05:24 | 0 | 3456 | 0 | 36 | 261→261 |
| B controlled | Jan3 05:24 | 30 | 2016 | 1470 | 6 | 261→291 |
| real UTC | Jan2 05:34:46.076Z, cursor05:34 | 0 | 3446 | 0 | 36 | 261→261 |

A retained source is Q302/Q308 original Jan2 04:37 snapshot SHA84d98741...; A and real UTC fit its prior reserve, no new presentation samples. A current row at exact minute, 226 elapsed daily rows, 1789 hidden reserved rows. B uses A's local sealed, verified output as private chained fixture (not remote trusted prior), 256 elapsed daily rows, 1789 hidden reserved rows. B raw latest actual shadow day225→255, 30 independent raw replay steps, no genesis. B full display seed prior day261→291 exactly new30-day suffix; QA separately checks six overlap days from elapsed raw day255 to retained future tip (not visitor work). 82 chunks reused on B. Both A and real have 144 reused chunks. A/B/current pins and precise receipts in JSON. Calculation does not occur in visitor devices.

## Run locally

From pinned checkout, environment NODE_PATH and MARS_CHECKPOINT_CHROMIUM verified as Q294 runtime. Authorized read-only retrieve exact seed/append ZIPs; input artifacts may expire. Command:

```sh
node docs/research/Q-309/producer.mjs \
  /tmp/fresh-edition d2040ae6da47ac5e7ebac74bd1bee737a50ab243 \
  docs/research/Q-309/actual-input.json 7b04ba3c0dd8aec3ef7ed4658803aba891feeda806f429a21c1a0ebacaec0185 \
  /tmp/q294-seed-proof.zip /tmp/q294-append-proof.zip \
  /tmp/verified-previous-snapshot EXPECTED_PREVIOUS_MANIFEST_SHA \
  real
```

For controlled test pass a canonical UTC string instead of `real`. A used Jan2 05:24 with the expected prior pin above; B used Jan3 05:24 with A's exact pin e22e87df422487a1a040b57e34f708244c9ecb3e3ec7febc1ef59e61e293f0d3. Real entry point reads Date.now() and reports its observed and minute UTC separately. No writes under the source tree/runtime; fully verified candidate becomes visible through private same-filesystem directory rename. **Only `presentation/` is display-stage input**; `raw/`, `raw-sparse/`, extracted proofs and caches stay private. A/B are not website packages yet: after rollups/renderer preparation, the independent Q308 elapsed-only reader and Q310 guarded staging are required.

## Promotion boundary (NO-GO live)

- The warm prototype uses exactly two shadow ZIP roles (seed and its immediate append), with independently authenticated descriptor and expiry. It is not generic production main prior selection nor an online trust oracle. Never alter Q287's production schema/path/branch checks to accept a Q294 shadow artifact or this local receipt. `production-input.mjs` defines a separate non-invoked seam using **existing Q287 authenticated restoreTrusted**; only its genuine main schema and run branch can become a production raw anchor; if no compatible actual production proof, returns cold-required. As there is no such actual production proof now, the **first production activation must cold-genesis once** (or restore a future actual authenticated Q287 main proof). The server CLI remains explicitly shadow research. Production must commit and bind the actual Q309/Q204/Q295 trust paths and verify the external prior presentation manifest through an actual successful producer run; no self-pinning public files.
- User-facing opening, elapsed cutoff, renderer full site staging and actual remote Pages deployment belong to other tested gates. A producer-owned hidden forecast packet can be inspected by a technical downloader; the UX must not show it early.
- Do not silently resume after input expiry/limit, missing/invalid prior, concurrent publication interruption, or identity change. A new approved authenticated production run and cold recovery may be necessary. No remote run created by Q309.

## General warm rollups (actual A/B integrated display fields)

`rollups.mjs` now generalizes Q302's prior rollup reuse: reads independently pinned old/current Q196 manifests, exact old Q204 hash and private producer receipt pin; verifies source graph, all compressed and decoded pins, and local raw proof. It computes required original Q204 reader outputs from exact stored samples, only reconstructing missing samples from the closest verified elapsed raw day checkpoint (bounded at60 days ahead; no client calculation). A's prior Q204 independently regenerated full 3503 rows and pin52eb919d... from genesis. A reused all3456 rows, no new or missing samples, 144 chunks; pin cd7270ec2082b4a5c36b6fc4f3681c93c74cf63510ced2b3207e54742c06537a. B reused2016, generated1470, all2940 required exact sample points already present, no fallback needed; all **146 gzip chunks and manifest byte-identical** to independent full B Q204 Chromium oracle (3486 rows, SHA e4c96482a0b9bdb8d8332afbe58100367ee48d1efdd68944f821c5d0c4a9ac36). Q302's deliberate missing-point tests cover reconstruction concept; Q309 natural missing count zero, no separate forced reconstruction claimed. Receipts `roll-A.json` and `roll-B.json`.

Generic CLI for local staging (all SHA pins are independent except private output receipt pins from verified immediately prior stage):

```sh
node docs/research/Q-309/rollups.mjs OLD_SNAP OLD_SNAP_SHA OLD_ROLL OLD_ROLL_SHA \
  NEW_SNAP NEW_SNAP_SHA NEW_PRIVATE_RAW NEW_RECEIPT NEW_RECEIPT_SHA OUT_ROLL \
  [FULL_Q204_ORACLE_DIR FULL_Q204_ORACLE_SHA]
```

`verify.mjs` ran 32 checks, including date-floor/next-schedule leap-day boundaries, seven fail-closed cases (wrong trust/source/prior pins, future/expired proof, missing previous, corrupt append), prior manifest unchanged, and production shape gate rejecting actual Q294 shadow proof/local Q309 proof. No actual production Actions API called by the promotion seam. See `negative-results.json`.
