# Q-200 — Why Q192 mantle-zero release counts fail macrostep convergence

**Status: GO for diagnosis; NO-GO for live IX, full weather or count-closure replacement.** No new atmospheric source, no adjustment of temperatures, snowfall, or activation. This research reads Q192's archived moving 320-cell, two-layer, six-cohort actual matched 200 s versus 2×100 s stage samples. Phase-only counterfactuals use existing conditional Q137 phase flux and explicitly frozen actual total water, enthalpy, dry mass and layer pressure; they are not independent forecasts.

## Exact reproduction

`recover.py` reconstructs I (mantle mass), N (active counts), U (free origin counts) at the omitted prephase interface. Bytes match Q192 omitted-array SHA-256 for all 3 stages. The independently recovered `transfers.py` recomputes vertical stock mixing, fall mantle/count packets, ground mantle/count removal, local mantle/count, horizontal face fluxes and final prephase mantle/count; each matches the archived hash exactly. No inferred fall speed or new coefficient.

Coarse nuclei release = **9.04578218134e15** counts, refined first = 1.75491676105e13, refined last = 8.44441750607e13; refined sum = 1.01993342671e14 (1.127523752% of coarse, −98.872476248%). The atmospheric active+free inventory is about 2.6176e24 counts, so the huge relative release difference is small relative to total inventory; nevertheless release and reuse are nonconvergent diagnostics.

Three actual groups account for 98.42246% of coarse events (zero-based cell/layer/bin):

| cell/layer/bin | coarse count (global) | coarse event | refined first after phase I kg/m² | incoming net I before second phase kg/m² | second event |
|---|---:|---:|---:|---:|---|
|318/1/1|5.06981543604e15|177.281935 s|1.214179435e−9|2.330670418e−8|none|
|243/1/1|2.99850562223e15|198.419861 s|1.705102015e−9|2.173892868e−8|none|
|243/1/2|8.34760119664e14|192.426259 s|3.624879013e−10|5.784143531e−9|none|

Refined first almost depletes these aggregate groups, and the next actual transport replenishes the same aggregate bin, including mantle from other parcels. First-to-last transported net counts increase only ~220.60 /150.34 /36.54 m⁻² respectively, but mantle increases by factors ~19.2 /12.75 /15.96 relative to the first phase-end residue. The aggregate radius increases or remains large enough that still-positive mantle prevents release of every count in that bin. It is not a failure of exact nucleus-number accounting or a positive cutoff.

## Fixed-bank root/order control

`joint.py` uses simultaneous log-radius mass integration for all the active groups, rather than Q186's sequential 50-s alternating order. All groups share one finite V/I/H bank. It accepts only strictly undersaturated banks even if **all** mantle sublimates: at this extreme vapor is maximal and temperature minimal, so all Kelvin-equilibrium fluxes remain negative. Exact terminal mantle-zero roots return their original count; no positive mantle is deleted or reassigned. At each event the remaining groups continue with the same finite W/H and released group excluded. Tests compare 200 vs 2×100 (or 100 vs 2×50) on the *same bank without intervening transport*, plus independent LSODA and DOP853 algorithms. Six selected actual cells per stage include the three dominating bins and smaller release cases.

Actual archived event count matches joint count for the selected banks. Event time differences are microseconds, not tens of seconds, and all split duration controls preserve released count exactly. This does not claim growth/activation near equilibrium is solved, nor a globally coupled scheme.

## Same actual transport separated by source packet

`packets.py` traces a target's exact horizontal donor fractions back through recorded actual vertical mixing/fall and ground removal; every resulting packet retains its opening cell/layer/bin provenance, existing mantle and count. Frozen original transport coefficients are reused, **not recalculated**. Independent whole-grid checks cover all 320 cells × 2 layers × 6 bins in each of 3 actual stages. The aggregate projected I/N remains the original archive (worst relative discrepancy about 6e−16). Then strictly undersaturated joint phase is applied to source-separated packets at actual target W/H/P.

| stage | cell | original pooled release /m² | source-separated release /m² |
|---|---|---:|---:|
|200 s|318|9906.656|9414.967|
|200 s|243|8605.968|9092.808|
|first 100 s|318|0|9441.942|
|first 100 s|243|0|8204.618|
|second 100 s|318|0|9662.338|
|second 100 s|243|0|8386.774|

For cell318 upper bin1, the actual first 100-s transport includes a resident 9441.886 m⁻² packet whose true finite mantle exhausts at 33.616 s, and an incoming 246.160 m⁻² packet from cell306 upper layer that remains mantled. Both belong to the same pooled bin: its averaged mantle never reaches zero in 100 s, so both counts remain active. At cell243 upper first 100 s, the resident upper bin1/bin2 packets release 6409.770/1794.848 m⁻² at 13.846/5.680 s; incoming packets from cell241 remain active. This identifies the lost within-bin size distribution, not a numerically missed terminal root. The coarse pooled answer also incorrectly releases some incoming counts because it treats all residents/donors as one mean-radius population.

The second refined counterfactual is evaluated against Q192’s *unaltered* second-stage opening state, not the output of the first packet counterfactual. Do not sum those separated-packet releases as one trajectory. A full corrected moving stage must actually carry independent mantle/count packets (or a conservative radius-distribution/remapping closure with verified moment bounds) through transport, radiation, fall, ground, and subsequent phase. A mere smaller scalar phase timestep cannot restore a distribution discarded by transport aggregation. Source splitting here is a diagnostic/research candidate, not an unvalidated production replacement; memory and runtime growth need explicit tests. No claims about real Mars aerosol size distribution or future weather.

## Reproduction and verification

Run from checkout root using Python, NumPy/SciPy and original Q192/Q168 modules:
```
python -B docs/research/Q-200/recover.py
python -B docs/research/Q-200/transfers.py
python -B docs/research/Q-200/diagnose.py
python -B docs/research/Q-200/joint.py
python -B docs/research/Q-200/packets.py
python -B docs/research/Q-200/verify.py
```
`verification.json` reports 38,436 ledger/source projection checks across actual stages. `diagnosis.json`, `joint.json`, and `packets.json` contain numerical details and controls. Q192 inputs remained unchanged. Q200 changes only this research folder.
