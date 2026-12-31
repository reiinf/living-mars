# Q-183 — непрерывный сезонный перенос CO₂: Ls20–30°

**Research-only.** Exact Q177 standalone `continue-sol19.npz` checkpoint t7381458.123668122 s, global step6240, last completed Ls20.193551676415723. Continue the one actual trajectory from Q141 through Q147/Q153/Q159/Q165/Q171/Q177 without resetting to Q105, same absolute forcing time and macro remainder, unchanged Q159 conditional solver and Q165 exact cache. Planned 22 additional full SOLs, enough to approach two further complete 5° bins; checkpoint every SOL, stop only at complete committed SOL or physical guard. Strict dt cap1200s and minimum60s unchanged.

Q159 remains a **conditional fast-equilibrium** phase transition treatment, not validated finite-rate sublimation. Ordinary finite tau Q117 analytically retains a positive residual at every finite relaxation period if starting donor is positive. Earlier trace airborne CO₂ stock fell beneath representable precision; numeric zero is not proof of finite physical disappearance. Negative controls retain rejection, no artificial heat or mass, no claim of annual validation or IX integration.

## Independent checks

Original Q159 uncached solver replay for first/every48th/last accepted sample per SOL and every new physical event; exact full state/stages/scalar ledgers and independent physical reconstruction of loaded pressure, gas/Sensible/latent/geopotential energy, local entropy, densities, phase stocks and finite vertical packet bounds. Q165 exact cache controls compare prior actual Q177 full steps, five former Q153 conditional event failures and exact checkpoint, then repeat strict finite-rate rejects. Archive all accepted 18-band stocks and raw timing/forcing records, extensive raw stages and vertical packet proofs. Source hashes retained. Lossless groups of four SOLs checked elementwise; latest standalone checkpoint stays unpacked. Each archive <800k.

Southern cap growth is not prescribed: track old −85° and −75° frost bands, detect first actual expansion to a formerly frost-free latitude and first airborne onset if any with uncached stage trace. Surface direct deposition distinguished from atmospheric ice deposition/settling. Global loaded pressure identity −g Δsurface mass per area, with atmospheric total CO₂ plus surface constant; no external gas. Old Q105 comparators use exact same forcing index, not reset or fit.

## Observation bounds

Raw Viking year2 station local pressure medians from Q10 and Q111: BB, 0≤flag15≤.001, positive pressure, ≥3 samples; report only complete 5° Ls bins containing every exact chronological Q105 END index within the same continuous Q165–Q183 trajectory. Observed medians in native mbar, model global loaded pressure in Pa; compare each series relative to own baseline (0–5 and first complete new bin at ≥20), not local absolute pressure as global. No atmospheric scaling or fit. Q111 GRS cap reference N3.48±.17×10¹⁵kg at Ls337.5; S6.1±.25 or5.8±.30 at Ls142.5. Current Ls20–30 is not same season: no false cap residual. NC observed enrichment near N75/Ls235 likewise not collocated. See Q111 primary source metadata. Existing paired lower6–9, column1–2 and layer height<2km is an exploratory diagnostic, not validation.

## Reproduction

Use prior source archives and clean Q183 output copy:
```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B controls.py
python -B continue.py 22
python -B compact.py
python -B observations.py
python -B audit.py
python -B summarize.py
```
A time-limited run may resume from exact committed SOL and shorten target to complete bin; this is not physical failure. Physical failure is recorded separately with exact rejected trials if encountered. Final duration authoritative in summary. **NO-GO physical model/IX:** unresolved finite phase kinetics/cloud optics/vertical transport rate and observed cap/inert composition constraints. No biological changes.

## Result — completed 22 SOLs, new airborne CO₂

Actual continuous 22 SOLs, **1649 accepted microsteps, 0 rejections**; t9334513.491668122s, global step7889, last completed macro Ls30.859822169179893, active forcing idx506 Ls31.088680787953933. Total105.14770865251715 SOLs since original Q141. CPU463.1407s. Q165 exact cache controls16, measured1.3732× CPU gain (case-dependent), five strict finite rejects preserved. Independent 63,466 checks, 66 uncached sampled steps,2376 vertical packets,1463 certificates; exact onset and peak replays additionally. Max global stock C/NC residual1.592e−12kg/m², cumulative E1.346e−7J/m², post density contrast6.844e−16; weighted minimum reported transport entropy9.926e−5, phase2.321e−6, contact0. Local numerical tolerances unchanged. No new Q159 extensions; 36 inherited Q153 conditional fast-equilibrium lower sensible/phase events independently checked (all sol14), no inherited heat contact. Thus this remains conditional even in ordinary phase later.

| SOL | last completed Ls | global pressure Pa | northern cap 10¹⁵kg | southern cap 10¹⁵kg | airborne kg |
|---:|---:|---:|---:|---:|---:|
| Q177 source |20.193552|650.816574|3.730175327|0.132280745|0|
| 5 |22.770392|656.388628|3.465887868|0.179736637|0|
| 10 |25.098112|662.364584|3.181606682|0.231468729|0|
| 14 |26.950546|667.457627|2.939746290|0.275137834|3.505e−19|
| 15 |27.412344|668.774111|2.877249484|0.286404834|2.378|
| 18 |28.794679|672.849767|2.684662844|0.320390874|2.478e8|
| 20 |29.713737|675.679120|2.551232039|0.343719907|7.986e8|
| 22 |30.859822|677.407987|2.460439432|0.367235196|3.686e9|

**Actual first reappearance after zero-representable period**: `cloud-onset.npz`, sol14 step9 global starting7224, h1200s, forcing idx487 Ls26.719452069248632, t8547536.295668121s. First positive atmospheric solid originates at −85° lower layer P2 after radiative forcing: T145.0584022K, Pc424.5992815Pa, positive supersaturation log(Pc/Psat)=.03899377. P2 lower airborne ice1.1413288e−5kg/m² survives settling, T145.0615507K, Pc424.3608423Pa, affinity .03795332. Local gas delta −.03115372kg/m² includes concurrent surface frost and sensible effects (not all suspended). Horizontal H2 spreads trace ice even into unsaturated bands; this is transport not local spontaneous deposition. Final full-step global airborne12,516,529.684kg, pressure rises666.3214522→666.3390286Pa with simultaneous north release. `cloud-peak.npz` independently reproduces largest **accepted endpoint** stock at final sol22 step73:3.686104605e9kg total,3.663547334e9 lower/2.255727138e7 upper, max local .003322832kg/m² at −85°. Peak is measured among accepted microstep endpoints, not within-step maximum or proof of observed cloud. Warm phase transport/fast equilibrium unresolved. No new southern surface frost latitude beyond prior −85/−75° bands; ground accumulation continues, direct deposition dominates.

Pressure rises26.591412149Pa. Whole interval weighted ground direct phase −7.1681508764kg/m² (net surface sublimation) plus positive ground snow .000654340165kg/m²; their sum times −g exactly accounts global loaded pressure increase, atmospheric cloud mass stays within atmospheric load. UpperDm −.001263194619, lowerDm +.001943066883, upperFall .0000119574567, groundSnow .000654340165, warmSublime7.2391e−21kg/m². Separate phase transfer ledger independently closes to1.948e−20kg/m², pressure relation residual1.495e−13Pa/step. Snow mass ≈9.44e10kg in conditional model, not measurement; actual total ground net loss≈1.035e15kg. Endpoint northern NC lower/column85°N .0200860/.687249, paired observed diagnostic0. Matched last macro corrected/old pressure677.391306415/677.419153349Pa; north2.461568174/2.457588024e15, south .366755545/.369652056e15; no false difference at unmatched active forcing time.

### Two complete new Ls bins (same trajectory; six total bins 0–30°)

| complete bin | model macros | corrected global median Pa | old Q105 global median Pa | VL1 local mbar (#) | VL2 local mbar (#) |
|---|---:|---:|---:|---:|---:|
| 20–25 |21|655.745200331|655.673000004|8.168 (11)|8.9025 (10)|
| 25–30 |22|668.651399552|668.549818278|8.2095 (10)|8.971 (11)|

Relative trends (25–30 vs20–25): corrected +1.96817%, old +1.96391%, VL1 +.50808%, VL2 +.76945%. Same sign but distinct amplitudes and local/global geography: descriptive only. Full six bins in `observations.json`, 56 independent raw observation checks. No fit. Research checkpoint `continue-sol22.npz` remains standalone with exact chronology/remainder recorded in `continue-index.json`; no annual physical validation or canonical IX updates.
