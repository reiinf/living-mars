# Q-177 — дальнейшая весна/осень северного/южного CO₂

**Research-only.** Exact Q171 last standalone `continue-sol20.npz` checkpoint t5694728.487668122s, global step4815, last completed Ls10.907093577710498. Непрерывное продолжение одной actual conditional Q159 траектории из Q141, Q147, Q153, Q159, Q165, Q171. Первоначальный объём 22 relative SOLs, затем целевой полный 15–20° bin на 19 full SOLs (порог Ls20+); каждый SOL отдельный точный state checkpoint. No reset with archive Q105, no new mass/heat, no rate fitting. Same actual chronological Q105 solar stream and remainder, dt cap1200s, strict=True, halving until min60s unchanged. If next guard, fail closed with accepted prefix. Q165 exact memoization retained without solver changes. 

The Q159 thermodynamic fast-equilibrium boundary branch remains **conditional, not validated finite-rate sublimation**. Q117 finite tau relaxation of any positive donor leaves positive residual analytically; numeric zero after prior tiny trace underflow is not forced clipping or a proof of finite completion. Ordinary finite strict negative controls remain rejected. No annual or IX physical claim.

## Exact cache / controls / independent QA

Repeat Q165 byte-key cache of pure Q117 geometry and scalar caloric inverse (per microstep, original pure function, no interpolation, no temperature clipping, no h change). Q177 exact parity controls: 10 actual Q171 accepted first/last sampled full steps (including grouped archive and last standalone); 5 actual Q153 former rejects corrected by Q159 conditional mode; actual Q171 terminal source. Recursively exact full states, complete stages, scalar ledgers, all packet proofs and conditional event metadata for cached vs uncached. Five strict finite rejection reasons exact. Current dry-regime measured CPU vs uncached 4.736710389→3.909812781 s,1.21149×; earlier Q165 mixed cases2.025× and Q171 dry1.737×. This is measured case-dependent cache speed, not universal 2× guarantee. Tested extra pure Q105 memoization benchmark (8 local actual Q177 dry steps,2.8053→2.4547 CPU s), exact but modest additional speed, **not adopted**; run uses unchanged Q165 cache only. 
     
Independent auditor reconstructs all physical stocks and U/H/E/S, pressure coordinate, energy incl actual radiative input, separate atmosphere/ground phase, density and entropy guards. Selected original raw actual stage replay with **uncached** Q159, exact states and scalar stats; all repair events if any, exact fresh onset of airborne CO₂ if positive cloud first appears from zero. Exact old Q105 comparator at matching forcing macro index, never used to reinitialize. Separate full raw stage/control proof archives, exact source hashes. Each SOL archive contains all accepted band stock vectors, scalar ledgers, step/h/index/remaining forcing time, cache hit/miss counts, first/every48th/last raw complete stage traces and vertical packet proofs. Final compact groups of up to4 SOL files preserve every array by exact elementwise comparison and keep final checkpoint standalone. Every file <800k. 
 
## South cap growth and physical pressure budget

Q171 actual first southern surface CO₂ frost onset at band0 (−85°), Ls4.326444: radiative ground cooling moves surface affinity from unsaturated to supersaturated, finite donor surface deposition. Starting Q177 has existing S frost (not artificially seeded). Track N and S ground frost independently, atmospheric gas and suspended solid separately; exact total C/NC and external radiative E conservation. Global loaded atmospheric pressure change follows −g*(total surface CO₂ frost mass change per area), not a gain/loss invented in global gas stocks. Direct surface phase and airborne snowfall separate. If suspended stock remains numeric zero, say so, not a physical absence of every particle. If atmospheric condensate reappears, archive first P1/P2 or transport event, actual source temperatures/phase and donor stock; no new weather scenario forced.

## Proper same-Ls comparison

Q111 [GRS Kelly et al. 2006 §32–33 Fig4a](https://doi.org/10.1029/2006JE002678): 3.48±.17×10¹⁵kg north Ls337.5; S6.1±.25 or5.8±.30 at Ls142.5. Q177 Ls~11–21 does not overlap those precise reference phases. No falsely corresponding residual; initial Q141/J Q105 north mass ≈5.34e15 at Ls337.607 already mismatched. Q111 MCS near-surface NC enrichment≈8.5 near N75/Ls235 [Piqueux et al. 2023](https://doi.org/10.1029/2022JE007332) is not same season/footprint. Existing paired diagnostic lower6–9, column1–2 and layer height<2km is not calibration target. Q177 reports actual cap/NC and old Q105 exact same macro comparators, not an observed cap residual at unmatched phase.

For current Ls range use raw recorded local Viking PDS data from Q10 and Q111: VL1/VL2 year2, BB, 0≤flag15≤.001, positive pressure, ≥3 samples per bin. Report **complete 5° Ls bins only** of same continuous path (Q165 wrap + Q171 onward + Q177), every exact Q105 end macro index in bin present. Corrected and old global Pa median on same indices; observed station local median in native mbar. Relative trends normalized to each series' own first complete bin (0–5) and current first complete new bin (10–15), not local mbar equal to global Pa, no annual mean/amplitude for conditional trajectory. No fit or atmosphere scaling. Proper same-Ls diagnostics still constrained by local footprint, year/weather differences.

Reproduce in clean Q177 output copy with prior source/archives:
```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B controls.py
python -B continue.py 19
python -B compact.py
python -B observations.py
python -B audit.py
python -B summarize.py
```
If actual guard fails, use blocker script for exact rejected traces before audit. Existing running checkpoint can resume from exact state and time/calendar. Target can be reduced at actual committed SOL if computational budget; not a physical failure. Final accepted duration authoritative in summary. 

**NO-GO physical model/IX:** same unresolved finite sublimation kinetics, cloud optics, vertical phase/transport rate and resolution, polar observed mass and enrichment. No whole year nor real weather claim.

### New causal surface expansion observed

The source Q171 already has southern frost only at −85° (source local28.6963kg/m²). Q177 first new southern frost band: −75°, sol11 local step28, global starting step5593, exact forcing idx443 Ls16.413145434158253, h1200s ending t6616607.580786014s. Before this event band frost=0; after deposit .0008561840018153077kg/m². Bare ground radiative cooling during RAD makes T_ground146.0733036611→146.0633000828K, Pc475.2686619319Pa, surface affinity −.00141576705→+8.238105627e−5. First actual donor phase in P2 creates finite solid stock, gas delta−.0008561840018046496kg/m², T_ground146.0640019883K, Pc475.2635339231Pa, residual−3.35342323e−5 after phase/sensible. No atmospheric cloud/snow; direct surface frost. Global pressure still rises642.135362938→642.149568203Pa due simultaneous north release. Exact uncached full step and raw stage sequence archived `south-expansion.npz`; independent audit checks phase source and all conservation. This is actual season-driven expansion of frost footprint beyond original poleward band, not arbitrary event or observed snowfall prediction.

### Same-Ls descriptive observation series

At completed 10–15° bin, all21 actual macro indices (Q171→Q177 continuously; prior 0–10 from Q165/Q171) present. Corrected median634.914829160Pa vs old Q105634.930523277Pa. Raw year2 local station VL1 median8.091mbar (10 qualifying records), VL2 8.8885mbar (8), compared to respective 0–5 base local medians8.0645/8.933. Corrected global +2.35967%, old +2.35394%, local VL1 +.32860%, VL2−.49815%. Opposite local VL2 sign vs global despite same Ls sample means no direct physical validation. Additional complete 15–20 bin if reached will provide same-Ls relative trend based on 10–15 baseline; partial bins are not extrapolated. 

## Полученный результат

Target reduced from22 to exact19 full relative SOLs at durable sol16, nearest full 15–20° Ls bin with endpoint Ls20.193551676415723. Resume from exact committed state, time, forcing index/remainder; uncommitted fraction of sol17 recomputed, never added to accepted sequence. Final t7381458.123668122s, global step6240, total83.1477086525 sols from original Q141. **1425 accepted microsteps, zero rejected attempts.** CPU429.461s accepted blocks; wall substantially longer due other concurrent workers. No physical guard failure, no new Q159/Q153/Q147 conditional events; all atmospheric solid stocks remain representable zero in this numerical trajectory. Previous finite-time kinetics still unresolved; no annual/physical validation.

| Additional SOL | Last completed Ls | Global P Pa | N ground frost 10¹⁵kg | S ground frost 10¹⁵kg | suspended CO₂ kg |
|---:|---:|---:|---:|---:|---:|
|Q171 source|10.907094|632.275574250|4.552492634|.031470170|0|
|1|11.389399|633.134607051|4.516373386|.034160911|0|
|5|13.551359|636.765566025|4.363952780|.045285938|0|
|8|14.985172|639.694948138|4.241282775|.053961612|0|
|10|15.937795|641.746639077|4.155525177|.059879459|0|
|12|16.887862|643.699547787|4.066583623|.072825287|0|
|15|18.308259|646.656753536|3.927198580|.097133265|0|
|18|19.723131|649.752252207|3.780630150|.123243084|0|
|19|20.193552|650.816574370|3.730175327|.132280745|0|

P rises +18.541000119 Pa while N cap loses8.223173066e14kg, S gains1.008105746e14kg; net surface CO₂ release7.215067320e14kg. Pressure rise exactly expected from conserved global atmospheric loading (−g·ΔM_{ground}/area), not injected gas. S cap expansion not an imposed animation: new −75° band starts physical donor phase after actual radiative frost point crossing, separate from ongoing −85° deposition. No new airborne onset in accepted interval; do not claim physically all particles gone because predecessor had numerical underflow of tiny trace. 

### Complete four same-Ls bins across continuous 0–20° path (Q165/Q171/Q177)

| Complete Ls bin | exact sampled model macros | corrected global median Pa | old Q105 global median Pa | VL1 local median mbar (#) | VL2 local median mbar (#) |
|---|---:|---:|---:|---:|---:|
|0–5|20|620.278291738|620.328381600|8.0645 (10)|8.9330 (9)|
|5–10|21|626.645700016|626.673487833|8.0860 (7)|8.7700 (10)|
|10–15|21|634.914829160|634.930523277|8.0910 (10)|8.8885 (8)|
|15–20|21|644.889079500|644.861717342|8.1390 (10)|8.8810 (10)|

Across the two new complete bins10–15→15–20: corrected global +1.5709588%, old Q105 global +1.5641387%, local VL1 +.5932518%, VL2 −.0843787%. From first complete0–5 bin through15–20, corrected +3.96770096%, old +3.95489493%, VL1 +.92380185%, VL2 −.58211127%. Different local seasonal pressure/weather/elevation and global loaded atmospheric mass, so this discrepancy is not a global cap calibration residual. No fitting. Observation parser uses raw Viking year2 BB quality records, every actual Q105 macro in each complete Ls bin verified. Independent verifier recalculates both raw station medians and model same-index medians and relative ratios.

Final independent QA **49,528 checks**, all1425 accepted states,57 selected original uncached complete stages plus exact S75 expansion stage,2052 sampled vertical packets/1033 derivative proof intervals,16 cached/original exact parity controls,40 independent observed raw/model ratios/medians,5 strict finite negative controls unchanged. Global C/NC max2.985e−12kg/m², cumulative E9.721e−8J/m², post density6.620e−16; minimum weighted transport S+.00212226353, phase S+9.31322575e−10, contact S0. No new conditional events/no repairs, no tolerance weakening. Local actual S75 donor loss=ground gain verified independently, all energy and chronology. No new north/south band formation except S75 in this interval; airborne formation count0. 

Final same-macro corrected P650.362429968 vs old Q105 P650.323689790Pa; N cap3.751709679 vs3.751209727e15, S cap.128419024 vs.130426516e15, 85N lower/column effective NC EF.05373024/.87193242 vs old .05544778/.87195522. Final SOL lower/column85N .05245124/.86808300: intense near-surface dilution during retreat, not high-enrichment winter observation at another Ls. Net surfaceDm−4.997574156kg/m², upperDm/lowerDm/upperFall/groundSnow/warm phase all0. Weight increase −g·surfaceDm=18.541000119Pa, same as actual loaded P increase, conservation verified. 

Six compact archives (all previous groups exact lossless, last `continue-sol19.npz` standalone), source hashes/manifest, summary, observation raw diagnostics and S expansion proof. IX and all prior research unchanged.
