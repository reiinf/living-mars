# Q-171 — непрерывная сезонная весна после Ls360→0 (исследование)

**Research-only.** Exact Q165 terminal accepted checkpoint `continue-sol21.npz` t3919223.6076681223s, global step3316, last completed actual Q105 solar macro Ls0.860897924212054. Продолжение того же условного Q159/Q153 пути, не нового состояния Q105 и не иного года. Q165 exact cache retained unchanged (source hashes), actual Q135 vertical, horizontal, Q117 cloud/finite phase and surface sensible, Q123/Q147 contacts, Q153/Q159 conditional boundary bridge, actual Q105 radiation and solar chronology. No new heat/mass/fit, no rate validation. Initial target30, bounded computational cycle target20 relative full SOLs; durable checkpoints every1 SOL and actual elapsed/step/forcing index/remaining macro preserved. Strict max1200s, retry halving to min60s unchanged. If new guard fails, only accepted prefix archived.

Q165 conditional fast-equilibrium boundary is not a finite phase law: Q117 tau600 finite sublimation factor leaves positive f*exp(−dt/tau) analytically. Numeric zero after prior tiny trace underflow is not proof of finite donor completion and not forced clipping. Prior strict finite negative controls still reject. Only previous conditional trajectory continued; no claim real atmosphere is dry or full year completed.

## Exact computation and independent checks

Use Q165 exact cache of pure Q117 geometry and scalar inversions (same bytes / exact scalar keys, immutable arrays, per-step reset, same physics, same numerical tolerances). 18 prior control steps: 12 actual Q165 source archive first/last samples (six SOL checkpoints incl grouped archives and post-wrap last checkpoint), five actual Q153 prior rejected tests corrected by Q159, one actual Q165 terminal source. Recursively exact cached-vs-original return tuples: states, stages, scalar ledgers, all packet proof and conditional event metadata. Five finite-mode exact rejection reasons unchanged. Current dry-regime benchmark 7.073787216→4.072097894 CPU s, 1.73714×; Q165 prior diverse states benchmark2.02546×. No additional cache or vectorization of Q105 phase (batch convergence criterion could change numerical map). Q171 independent audit replays sampled raw actual steps with original uncached Q159 and checks exact states/stages/scalar stats. All accepted states reconstructed independent pressure/energy/entropy and mass/radiative ledgers; exact forcing calendar and macro comparisons. Every new conditional event individually verified if activated, sampled vertical packet proof. 

One SOL archive per checkpoint with all accepted band stocks/H/U/M, per-step scalar ledgers, actual time/h/solar index and remaining macro, cache counters, raw first/every48th/final complete stages + sampled vertical packets/proofs, all actual conditional event states. At final, `compact.py` groups prior four-SOL archives losslessly (exact array equality, independent group hashes) and keeps last checkpoint standalone for future continuation. Each compact group <800k. Index records actual accepted duration and reasons, not nominal target. No prior Q modified.

## Observation comparison at appropriate Ls, no fit

Q111 [GRS Kelly et al. 2006 §32–33 Fig4a](https://doi.org/10.1029/2006JE002678) north cap 3.48±.17×10¹⁵kg at **Ls337.5**, southern mass6.1±.25 or5.8±.30 at Ls142.5; not the post-wrap Ls ~1–15 investigated in Q171. Original Q141 north source around Ls337.607≈5.34e15kg is already mismatched. Do not equate older observed peak with mass at Ls5 or Ls10. Likewise Q111 MCS near-surface NC enrichment≈8.5 near N75/Ls235 [Piqueux et al. 2023](https://doi.org/10.1029/2022JE007332) is not same season/footprint. Existing paired diagnostic lower6–9, column1–2 and layer height<2km is not calibration target. Q171 reports actual cap/NC and old Q105 exact same macro comparators, not an observed cap residual at unmatched phase.

For this Ls range, `observations.py` uses actual raw Viking daily pressure Q10 PDS, Q111 quality rule: VL1/VL2 year2, BB, 0≤flag15≤.001, positive pressure, ≥3 samples per bin. Report **only complete 5° Ls bins** of the exact continued path (first bin begins in Q165 wrap, includes same Q105 end-index samples and Q171 onward). Verify every Q105 macro index in each full bin appears, actual corrected and old Q105 global loaded Pa median on exactly same indices; raw observed local station median in native mbar over same solar longitude range. For relative trend normalized to first complete bin of each separate series; no comparison of absolute local vs global pressure, no annual mean/amplitude for conditional trajectory. No new fit or scaling of atmosphere. Raw data and Q111 archived sources used; no visual digitization.

Commands from clean Q171 output state with prior Q code and archives:
```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B controls.py
python -B continue.py 20
python -B compact.py
python -B observations.py
python -B audit.py
python -B summarize.py
```
If runtime stops before nominal target, preserve last committed full SOL and mark bounded checkpoint, not a physical failure. If actual strict guard fails, save exact rejected traces before audit. Existing running checkpoint can resume using exact final state/calendar. No state reset across post-wrap path.

**NO-GO physical model/IX:** same unresolved finite sublimation kinetics, cloud optics, vertical phase/transport rate and resolution, polar observed mass and enrichment. No whole year or observed climate claim.

## Полученный результат

Target20 full relative SOL after agreed runtime threshold. Initial trial target30 was interrupted after committed sol13, then resumed at exact sol13 disk checkpoint (same accepted state, elapsed, step, forcing index, macro remainder; only uncommitted part of sol14 recomputed). No physics reset, no rejected state inserted. All20 verified full SOLs, 1499 consecutive accepted microsteps (macro/sol intersections), 0 rejected trial attempts. Final global step4815, t5694728.487668122s, 64.1477086525 sols from initial Q141. CPU414.226s over accepted blocks, not including discarded uncommitted work. Complete bounded target20, no new physical blocker. No conditional phase or contact extension activated in this dry numerical interval (previous trajectory remained conditional).

| relative SOL | Last completed Ls | Global P Pa | N ground frost 10¹⁵kg | S ground frost 10¹⁵kg | Airborne CO₂ |
|---:|---:|---:|---:|---:|---:|
|Q165 source|0.860898|618.738543537|5.110744462|0|0|
|1|1.358295|619.269118975|5.090097585|0|0|
|5|3.586989|621.584003875|5.000015873|0|0|
|7|4.572552|622.832751673|4.950430282|.000991668|0|
|10|6.045272|624.735135763|4.870290662|.007101681|0|
|15|8.485112|628.268706885|4.721233157|.018653371|0|
|18|9.940406|630.615353249|4.622358689|.026210157|0|
|19|10.424098|631.435847794|4.587820753|.028819268|0|
|20|10.907094|632.275574250|4.552492634|.031470170|0|

Global P +13.537030713Pa while N ground cap shrinks by5.582518288e14kg, S ground cap increases3.1470170435e13kg; net surface frost loss5.267816584e14kg. Atmospheric weight from surface transfer, not external CO₂. Dry numeric airborne stock stays0 in this interval, unlike earlier positive trace trajectory, but prior physical finite-phase completion was not established.

### First southern frost event: exact chronological source

At sol7 local step33, global starting step3799, t4491475.071668122→4492669.20524018s, actual forcing idx393 Ls4.326444283570481, h1194.13357205818s. Bare southern polar band −85° has Pc434.1895158Pa and Tg145.4675358573K before radiation, surface phase log residual −.0006883250. Actual radiative energy makes Tg145.4540333128K while Pc stays434.1895158Pa, residual +.00135233467 (supersaturation). At P2 finite Q105 donor **direct surface CO₂ deposition** adds .0139830281497204kg/m², gas CO₂ decreases −.0139830281497240kg/m², Tg partly recovers to145.4621859595K, Pc434.116173799Pa. Residual ends−4.876785236e−5; the remaining sensible heat in P2 allows small endpoint offset (no claim instant exact saturation). Southern global cap grows from0 to1.5334668399e10kg, no artificial initial ice seed, no airborne precipitation, no atmospheric CO₂ generated. Whole globe P still rises622.497273377→622.505516483Pa from simultaneous N sublimation. Independent raw step replay `south-onset.npz` exactly reproduces all stages and ledger; not a prescribed season event.

### Same-Ls descriptive observation comparison

| Complete Ls bin | model matched macros | corrected global median Pa | old Q105 global median Pa | VL1 local median mbar (#) | VL2 local median mbar (#) |
|---|---:|---:|---:|---:|---:|
|0–5|20|620.278291738|620.328381600|8.0645 (10)|8.9330 (9)|
|5–10|21|626.645700016|626.673487833|8.0860 (7)|8.7700 (10)|

Change from first bin in each own series: corrected global +1.02654%, old Q105 global +1.02286%, local VL1 +.26660%, local VL2 **−1.82469%**. The second local series moves opposite direction to the global model. This is proper same-Ls sample comparison but not a global validation because site elevation/weather/years and local barometers differ. Do not equate Pa of global loaded atmosphere with native mbar of stations or interpret discrepancy as required mass correction. Raw observation parse independently audited, only complete Ls bins used and no fitted baseline. North cap still substantially exceeds original GRS reference (other Ls), no calibration. 

Final independent QA **46,398 assertions**, all1499 accepted states,60 selected full original uncached stage replays plus exact first-S-frost event full stages, 2160 sampled vertical packets/816 derivative proof intervals, 18 additional exact cache controls and 5 strict finite negative controls,16 same-Ls observed-bin checks. C/NC max3.78009e−12kg/m², cumulative E1.39059e−7 J/m², post density ≤6.560e−16; minimum weighted transport S+1.46097e−5, phase S−9.31323e−10 rounding (below unchanged 2e−7 guard), contact S0. No forced mass/energy, exact source hashes. Observed local trend discrepancy remains diagnostic.

Final same macro Ls10.907094 corrected P631.935201777 vs old Q105 P631.955297766Pa, N frost4.566809819 vs4.565397524e15, S frost.030398281 vs.031028558e15, effective NC lower/column85N .223243/1.053316 vs old .227216/1.053208. Final SOL lower/column85N .21514549/1.04933701, strong near-surface dilution rather than high peak enrichment; paired diagnostic0, different Ls from observed N75 peak. All net atmosphere/ground transfer comes from direct surface phaseDm−3.648795341kg/m² planet area (net N sublimation exceeds S condensation); upperDm/lowerDm/upperFall/groundSnow/warm atmospheric phase all0. Weight increase (−g·surfaceDm=13.537030713)Pa, agrees with observed model P change exactly to numerical precision; pressure rise is causal conserved stock, not scripted. Ground soil H/phase/latent effects conserved. 
     
Lossless six compact archives (five groups and standalone `continue-sol20.npz`), independent source/array/hash checks, final checkpoint ready for exact later continuation. No external publication in this work, no IX or annual/physical validation.
