# Q-195 — CO₂ polar cap persistence and condensate cycle, Ls40–50

**Research-only.** Exact Q189 standalone `continue-sol20.npz` SHA4ca04e8163b3be7d7bf483c7113f6210f56f911e8d1c1016210c05cbfdeb93a8, t11110018.371668123s, global step9389, last completed Ls40.15329371580526, active forcing idx547 Ls40.37785425681409. Actual Q159 conditional finite-phase/settling/contact/radiation path and exact Q165 cache; no reset, forced frost, introduced gas or heat. Preserve absolute calendar/remainder, max1200s min60s unchanged. Planned22 full SOLs; first complete additional bin Ls45 at sol11, Ls50 at sol22. Every SOL full durable checkpoint; physical fail closed if any new guard. No IX change.

### Why persistent is not permanent

The model tracks a *single* ground solid CO₂ reservoir M per band, not distinct permanent/seasonal reservoirs and no molecular tracer. A full year/return to same season is absent: cannot determine true perennial cap. `caps.py` independently scans all exact accepted states Q165 source (Ls349.970232)→Q171→Q177→Q183→Q189→Q195, hashes every source archive, confirms exact state/time/step continuity and weighted N/S endpoint caps. Reports per-band min/max, source/ending mass, positive endpoint count and duration proxy, transitions and positive lower envelope. Lower envelope is only surviving *stock magnitude throughout sampled phase*, not material identity or proven perennial mass. New explicit photosurface changes can be traced to raw accepted endpoint pairs and actual Q117 operators. `cap-extrema.npz` includes raw states for every band min/max and first observed transition of each sign and band (historical/current separately), all transition counts and exact all current raw states remain in checkpoint packs. No artificial permanent floor. Trace zero is representable stock, not physical absence of every molecule. Temperature support and observed cap phase mismatches remain honest.

### Cloud and energy split

Q159 conditional fast-equilibrium boundary treatment is not finite-time sublimation kinetics validation. Negative controls remain rejected. Q117 assumed radius32µm and conditional drag, phase rates and vertical resolution remain unvalidated. Gas-only optical radiation, not cloud optical feedback. Existing airborne CO₂ stock2.104576399e10kg at source. Every accepted endpoint and per-SOL min/peak, raw exact uncached peak/new onset if any. Q189 `settling.py` separately reproduces actual max ground snow, upper fall, signed net direct surface gain/loss, and first southern cap band and northern disappearance if any. Independent donor solid thermal+latent energy plus gravitational potential, receiver/donor E transfer, full entropy/mass, physical pressure; exact regular atmospheric latent internal partition vs actual SW/LW and net from unchanged Q105 gas-only radiation. Surface dm*L(Tground) scale only, not exact energy. No cloud optical heat injected. Q159 conditional events separately verified. All actual scalar ledgers + raw suboperator state archives preserved. All accepted microstep physical stocks/pressure/energy/entropy checked by independent audit with raw Q159 uncached first/every48th/last replay and selected events; exact cached/uncached prior controls and strict finite rejects. Compact lossless four-SOL groups with final standalone state; each file <800k.

### Observed comparison boundaries

Complete 5° bins only, every exact Q105 end macro index in continuous same trajectory Q165–Q195; raw year2 local Viking VL1/VL2 BB positive pressure and flag15≤.001, ≥3 samples, native mbar separately from corrected/old global Pa. Relative trends normalized to each own base 0–5 and first complete new bin at≥40; no fitting and local/global not interchangeable. Q111 cap references at N337.5/S142.5 and inert enrichment near N75/Ls235 not same season: no false cap residual. Physical annual model/IX remain NO-GO.

### Reproduce
```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B controls.py
python -B continue.py 22
python -B compact.py
python -B observations.py
python -B audit.py
python -B settling.py
python -B caps.py
python -B summarize.py
```
If shortened target, use actual SOL count. Do not ignore guard failure or restart; preserve exact accepted prefix. Final verified result appended after checks.

## Final verified result

22 more SOLs completed, **1650 accepted steps, zero rejected attempts**; t13063073.739668123s, global step11039, last completed Ls50.17773576760999, total147.14770865251717 SOLs since actual Q141 source. CPU588.0644s. Main independent QA73,047 checks, 66 original uncached raw full steps,2376 vertical packets,1810 certificate checks; additional independent settling4222 and cap chain28,771 checks. 135 bounded heat contacts,82 lower sensible phase equilibrium transitions,12 Q159 contact/radiation phase boundary extensions verified. Exact cache16 controls,5 strict finite negative controls intact. C/NC residual6.2812e−12kg/m², cumulative E2.4012e−7J/m², max positive interface contrast3.1404e−14; minimum reported weighted transport entropy+.004034225, phase+.000810832, contact0. Conditional fast-equilibrium limitations remain, no annual/IX validation.

| SOL | last completed Ls | global pressure Pa | N ground 10¹⁵kg | S ground 10¹⁵kg | airborne endpoint 10⁹kg |
|---:|---:|---:|---:|---:|---:|
| Q189 source |40.153294|684.2239237|1.816976420|.745462001|21.045763986|
| 5 |42.394882|686.0585317|1.628826259|.862220000|27.822785911|
| 11 |45.073612|688.4452182|1.389669356|1.008501096|35.242004773|
| 17 |47.963057|691.0357337|1.136542508|1.160820312|43.474313129|
| 22 |50.177736|693.3521183|.915371767|1.291850979|49.674013728|

**North–south ground cap mass crossover:** first continuous accepted endpoint with S>N in the checked Q165→Q195 window, Q195 sol17 local step48 (endpoint49), global starting10637→10638, t12588834.026200904s, active forcing Ls47.96305742737297, h1200s. N/S before1.1519291567091125e15/1.1516386006792515e15kg; after1.1513451617613022e15/1.1519700230668445e15kg. Net ground stock still decreases, with simultaneous north sublimation and south accumulation. Raw `cap-extrema.npz` crossing pair and exact `settling-replay.npz` full step and separate suboperator replay. At crossing global weighted settling .0001135286539kg/m², net direct surface−.001862992718kg/m²; actual ordinary atmosphere latent internal partition +72.2967177J/m², actual SW114501.2847/LW114517.4161/net−16.1314546J/m²: latent redistribution is not a new external input. No geographical change artificially programmed.

**Persistence audit:** 9298 exact accepted endpoints (from Q165 source Ls349.970232 through Q195), 28,771 continuity/hash/stock checks. Only +75° and +85° ground frost positive every accepted endpoint: +75°717.4595292→145.2605212kg/m², sampled max720.3994423, minimum145.2605212; +85°854.7359021→403.3204619kg/m², sampled max908.0222484, minimum403.3204619. Area-weighted positive lower envelope .91537176724e15kg north, zero south. +65° starts396.0075657kg/m² and becomes bare historically; −85/−75/−65° start zero and accumulate278.0303503/189.1224157/69.7736413kg/m² by final Q195. No new frost footprint or loss this specific 22-SOL interval, no actual perennial identity or annual survival claim. `caps.json` complete extrema, duration proxy, transition count and all current SOL band stocks; `cap-extrema.npz` raw exact min/max states and first transition pairs plus dominance crossing. This shows nonperennial seasonal exchange in the sampled window, not a fully determined permanent cap.

**Airborne cycle:** all accepted endpoints positive, first SOL min15.561/peak26.184e9kg; last SOL min33.572/peak50.160e9kg. Peak sol22 local step23 global starting10987, h922.954113572261s, active Ls49.95655821512878, t13002821.449781695s, airborne5.015978591e10kg, lower5.0159785655e10 and upper258.59146kg, local max0.0137363562kg/m² at −85°. Raw uncached `cloud-peak.npz`; no new zero crossing. This is accepted endpoint peak, not substep or observed cloud maximum.

**Mass/energy/settling:** ground snow+0.133875841743kg/m²≈1.932784148e13kg, upper→lower fall+.000371222331kg/m²≈5.359388422e10kg, direct net surface−2.594305658654kg/m²≈−3.745435163e14kg, net global surface release3.552156748e14kg. ∆pressure+9.128194621Pa follows −g*(surfaceDm+groundSnow); atmospheric solid remains atmospheric loading. Upper signed phase−.03972349408, lower+.17379763169, warmSublime1.0945e−17kg/m². External SW187.106162356MJ/m²/LW187.169692753MJ/m²/net−.063530397MJ/m²; separate internal sensible signed−1.236268072MJ/m², no cloud optical input. Selected exact atmosphere latent reconstructed, no claim whole interval gross latent from net phase mass. Max ground-snow actual step sol22/63 Ls50.3988512, snowfall.000132288133kg/m², direct phase net−.001994911241kg/m²; ordinary phase latent release83.1232283/absorb−.59698025 net82.5262480J/m², actual external net+58.08693476J/m². Snow physical donor E−80.20377401J/m² in selected reference, potential drop+.14001644J/m², exact receiver/column E. Max upperFall sol18/22 .00000234462054kg/m², ordinary latent−66.84108345J/m², actual radiative net+4.96652567J/m², physical packet−1.353573576J/m², potential drop+.0680215825. This is internal conversion/transport, not imposed surface frost. `settling.json` complete five distinct replay step metadata and per-SOL aggregate cycle, raw suboperator arrays in `settling-replay.npz` (4222 independent checks).

### Two more complete observed bins

| complete Ls | model macros | corrected global median Pa | old Q105 global median Pa | VL1 local mbar (#) | VL2 local mbar (#) |
|---|---:|---:|---:|---:|---:|
|40–45|22|686.066736691|686.117905727|8.2780 (9)|9.0375 (10)|
|45–50|23|690.575522861|690.733991250|8.3175 (10)|9.0450 (11)|

Relative corrected +.6571935%, old+.6727831%, VL1+.4771684%, VL2+.0829876%; all same sign, amplitudes/geography distinct. Ten complete 0–50 bins preserved, no fit. Last same macro corrected/old pressure693.259360254/693.455656546Pa, N.924061276/.921982168e15kg, S1.286771068/1.281211478e15kg. Endpoint85N enrichment lower/column.02431526/.56943008, paired observed diagnostic0. No observation mismatch at different season misrepresented. Final `continue-sol22.npz` standalone exact stock/timing checkpoint. Research only; IX, weather accuracy and validated finite-rate/optical CO₂ physical model remain NO-GO.
