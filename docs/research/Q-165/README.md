# Q-165 — непрерывное северное сезонное продолжение к Ls360→0

**Research only / conditional fast phase equilibrium.** Исходная задача: не обнуляя реальные Q159 states/forcing chronology, пересечь числовую календарную границу Ls360→0 и продолжить 20–30 sols, если все прежние strict guards пройдены. Q159 source — exact terminal accepted checkpoint `continue-sol10.npz` SHA из Q159 index, t2054943.4836681224 s, global step1741, initial next archive idx337, remaining macro18596.14951965295 s, previous completed macro Ls349.97023156585. Actual Q105 calendar wrap idx375→376, Ls359.8637449863→0.1133293722, ожидаемая boundary на +19.18718580469 SOL. Target21 relative full SOL (не whole-year).

## Unchanged physics, exact acceleration

При каждом принятом step вызывается буквально Q159 operator (Q135 transport, Q117 cloud/finite phase and settling, Q123/Q147 contacts, Q153/Q159 conditional boundary bridge, actual Q105 solar/radiation). No reset to Q105, no new mass/heat, no correction of prior observation disagreement. Step cap1200s, strict=True, halving on failure until minimum60s. Same conditional **fast-equilibrium** limits, explicitly not finite-time sublimation law: Q117 tau600 finite stage only removes (f(1-e^{-dt/\tau})), residual positive at any finite dt. Q159 phase/contact/radiation conditional branch is not physical validation; ordinary finite strict control rejections stay exact. No opacity or dynamics changes.

To accelerate, `cached.py` memoizes only pure Q117 geometry and scalar inverse temperature functions for current accepted/trial microstep. Geometry exact float64 2×4 raw bytes key, nonstandard shapes/dtypes bypass, returned dict shallow copy and read-only immutable numerical arrays (no consumer mutates them). Decode/soil scalar exact bit keys of original inputs, not rounded bin keys. Caches cleared/restored after every step including exceptions, bounded sizes. No approximate EOS tables, altered time step, adapted tolerance, clamp, phase or mass. `controls.py` compares full cached vs original uncached return tuple **recursively exact** (states, all stages, scalar stats, vertical packet proof metadata, conditional phase/contact event information) at 20 prior Q159 actual first/last sampled steps; 5 actual Q153 previously rejected then Q159 repaired steps; actual Q159 source. 26 exact parity controls. Uncached vs cached finite strict negative reason equality for all five. Benchmark measured CPU8.07847308→3.98845959 s, 2.02546×; speed isolated from physical changes. Independent audit explicitly replays selected actual Q165 raw stage traces with *uncached original Q159* and compares exact archive endpoints, plus independent equations.

## Data preservation and QA

One complete chronological trajectory; checkpoints after each relative SOL (88775.244s), forcing index increment only on actual full macro boundary DT43198.742358078605s. No cyclic phase/atmosphere state reset when longitude wraps, solar stream remains actual chronological Q105 archive. At identical macro completed index, reference old Q105 only used for P, surface frost, effective noncondensable enrichment/height comparisons. Both systems remain simplified, not observed ground truth.

Per-SOL checkpoints include **all** accepted per-step stocks/H/U/M, scalar external energy/phase/transport/contact ledgers, time/h/index/remaining macro, cache hit/miss counts, all actual Q159/Q153/Q147 repair event states, selected raw stage traces (first, each48th, final) and vertical packet proofs. `audit.py` independently reconstructs all states' physical pressure/E/entropy, mass ledger separate ground and suspended CO₂, actual radiation external budget, acoustic/density guards, all-stage selected original replay, all actual phase extension state/forcing inputs and energy/entropy; exact same old Q105 comparisons. If fail-closed, archive exact last trial input/reason and independently reproduce; no unsupported state introduced. Actual trained conditional branch is not a finite kinetics claim even if no failure through calendar transition. 

For final compact archive `compact.py` losslessly groups up to4 preceding SOL files as disjoint keyed arrays (`solNN__` prefix), verifies exact equality of every array and archive SHA before removing redundant standalone copies in Q165. Each archive <800k, keeps final checkpoint **standalone** as previous Q159 interface to next research; no reinitialization. Index stores prefix, original hash and group hash/size. `audit.py` reads each prefix; source hashes fixed from prior Q159 and dependencies. This does not change calculation, precision, chronology or accepted state contents.

Commands clean Q165 copy with earlier Q source/archives:
```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B controls.py
python -B continue.py 21
python -B compact.py
python -B audit.py
python -B summarize.py
```
If next guard, blocker script saves exact rejected trials before audit. Existing running checkpoint resumes from exact last state and original time/forcing index/remaining macro; no source reset. Actual completed duration and calendar wrap evidence in summary/index, not nominal target. 

## Observation boundaries

Original Q111 GRS north seasonal CO₂ cap around Ls337.5 =3.48±.17×10¹⁵kg (Kelly et al. 2006 §32–33 Fig4a, DOI 10.1029/2006JE002678), compared baseline Q105 at Ls337.607 ≈5.34e15kg. Comparing this observed peak at another Ls does not produce a same-time observation residual for current trajectory. Actual Q105 reference same-index dynamics for diagnostic only. Near-surface MCS NC enrichment near N75/Ls235≈8.5 (Piqueux et al. 2023 DOI 10.1029/2022JE007332) is not measurement near current Ls350–0; paired diagnostic lower6–9, column1–2, height<2km from Q111; old observed argon distribution remains unresolved. Viking pressure local station series not global area-weighted loaded P. No forced fit of pressure or cap mass, no claim annual amplitude from partial year. Airborne CO₂ separate from surface frost.

**NO-GO physical model/IX:** conditional phase limit, finite kinetics unknown, optically transparent CO₂ cloud, unresolved vertical flow rates/layers and two-layer dynamics persist. Calendar wrap in continuous actual conditional trajectory, if passed, is meaningful numerical evidence but not a full year or observed climate prediction.

## Actual completed result

21 additional full SOLs, 1575 consecutive accepted steps, **zero retries**. Final t3919223.6076681223s, global step3316, 44.1477086525 sols from original Q141 initial state. No new Q159 extensions, Q153 sensible phase events, Q147 bounded-heat fallsbacks; previous trajectory already conditional, unchanged finite-rate controls remain rejected. No annual or physical validation. All timestamps below actual accepted states, Ls is last completed solar macro (SOL checkpoints not exact macro boundaries).

| Relative SOL | Last completed Ls | global pressure Pa | N ground frost 10¹⁵kg | suspended CO₂ kg |
|---:|---:|---:|---:|---:|
|Q159 terminal|349.970232|611.825971037|5.379741149|5.531406919e8|
|1|350.485396|611.981126406|5.373703414|5.079900201e8|
|5|352.537435|612.768210715|5.343074719|3.424948711e8|
|10|355.336807|614.136614059|5.289824505|1.325465117e8|
|14|357.356907|615.551908648|5.234749560|4.457288316e−6|
|18|359.363981|617.260522226|5.168260363|4.124787883e−269|
|19|359.863745|617.734392736|5.149820109|0 representable|
|20|0.362716|618.227021460|5.130649895|0 representable|
|21|0.860898|618.738543537|5.110744462|0 representable|

The suspended stock decreases continuously under existing phase/settling, then positive numerical traces reach representable zero (underflow); not imposed zero, not evidence tau law exactly completes in finite time. Total P grows by 6.912572500 Pa during this window while N cap loses 2.689966864e14kg, due to net transfer out of ground stock, not an added atmosphere. The area-weighted loaded pressure budget follows g*ground frost mass change / planetary area. All ground frost is separate from suspended cloud, no H₂O inference.

### Actual single-path calendar transition

Reached macro index375 (Ls359.8637449863337) at t3715091.8427947666s then index376 (Ls0.11332937220061012) at t3758290.5851528454s: **+19.18718580469 SOL** from Q159 checkpoint. Actual Q105 forcing constant over macro as old implementation; exact Ls=360 time within macro not resolved by this forcing. No reset in stocks, temperatures, H/U, solar index or remaining time. Macro arrival states both preserved:

| Macro idx/Ls | Corrected P Pa | Old Q105 P Pa | Corrected N cap 10¹⁵kg | Old Q105 N cap 10¹⁵kg | Air frost kg |
|---|---:|---:|---:|---:|---:|
|375 /359.863745|617.589821523|617.643470086|5.155445970|5.153358284|0 |
|376 /0.113329|617.824519399|617.877696985|5.146312909|5.144243550|0 |
|377 /0.362716|618.063558860|618.116408157|5.137010898|5.134954314|0 |

Old Q141 separate dry-wrap control was initialized near Ls359.614 directly from Q105 (not the same trajectory). At macro376 that separate control P617.878161741, cap5.144225464e15, compared actual continuous Q165 P617.824519399 and cap5.146312909e15. This difference is expected from accumulated prior physics, not a calendar reset. New `crossing.npz` contains exact accepted wrap macro final microstep input/output, records, ledgers and complete uncached Q159 stage replay; verified independently alongside all prior/following microsteps. No unsupported jump between high-to-zero Ls.

Final independent QA: **40,881 assertions**, all1575 accepted states, 63 selected raw stage replays with completely uncached original Q159 plus exact wrap final microstep (sol20 local step13, global starting step3179, h1017.465484722874s, P617.818942499663→617.824519399158Pa, all15 exact stage arrays archived), 2268 sampled vertical packets and484 continuous proof intervals. 26 cached-vs-original exact parity and five exact strict negative trials also independently rechecked. Global C/NC max1.649e−12kg/m², cumulative E2.117e−7J/m², density contrast positive post max5.286e−16; all exact time/forcing/stock continuity. Minimum weighted transport S+2.57600757e−4, minimum phase S+9.00831074e−5, contact S0. Ground snow .0005967974kg/m², direct surfaceDm−1.8638238864kg/m², upper formation−1.23747e−10, lower formation+.00059296615, upper fall9.40232e−13, warm phase projection5.33468e−17; separately accounts every physical solid/ground path. No new Q159/Q153 conditional or Q147 heat corrections in this interval. Cache counts geom2,935,982 hits /960,648 misses, decode518,793 /1,641,362, soil1,243,224 /353,073; actual total CPU313.499s.

Last same actual macro Ls0.860898 corrected P618.555134168 vs old Q105 P618.607311245Pa, N frost5.117881677 vs5.115851252e15, lower85N/column NC EF1.079536/1.245748 vs old1.084768/1.245660. Final SOL 85N lower/column1.060379/1.242521, paired diagnostic0. No observation fit, no support to assert MCS peak enrichment or true seasonal polar mass. 

Final data grouped losslessly into five 4-SOL archives plus final `continue-sol21.npz` standalone for next task. All hashes verified by independent audit; each compact checkpoint group max532514B, all individual files below800KB. `crossing.npz` separate complete wrap evidence. Summary JSON and verification JSON contain exact numbers. 
