# Q16 — независимая сезонная масса, пространственное распределение и энергетический бюджет полярных шапок

Исходный HEAD Q15: `154f973ec2ef486b5a55a6ce8b92275fce56d199`. **Исследование современного Марса, не изменение VIII.** Координатор предложил исследовать термическую инерцию/обмен энергии в полярных областях после Q15. Независимая поправка: сначала совпадение *сезонной* массы, географии и дат. Если наблюдения требуют поправку, это ещё не доказывает её физическую причину; ранее не проверялась точная форма оптической/гравитационной задачи. Сравнение не должно форсировать рост температуры или жизнь.

## 1. Первичные источники, что именно сравнивается

- [Litvak et al. 2007 HEND](https://doi.org/10.1029/2006JE002832), §§3,5.1–5.2: изменение leakage neutron flux относительно летней композиции; сезонная CO₂ колонная масса, включая отложения над остаточной шапкой, **не постоянная CO₂ шапка**. Предварительные две марсианские сезонные записи. Именно **50–90°S**: 6.6±0.6×10¹⁵ kg при Ls160°. Отдельно 60–90°S: 6.1±.6 при Ls166°, NS вторичный comparator из той же статьи 5.4 при Ls165, GRS юг40–90°6.1 при142.5. Не использовать другой cutoff потому, что он лучше совпал. Три точные численные spatial constraints из текста: 50–60S max 16.4/17.1 g/cm²=164/171 kg/m², Ls145/135; 70–80S ~75 g/cm²; 80–90S 112/100 g/cm², Ls180/187. Заявленная относительная погрешность 10–12%, не все ошибки строго независимы. 
- [Kelly et al. 2006 GRS](https://doi.org/10.1029/2006JE002678), §§3,4,5: отношение H gamma ray flux к максимуму в сезонно свободной от инея местности; поправки regolith, residual cap, atmosphere и gamma ray background. Результат сезонного изменения, не абсолютная залежь CO₂. North total ~3.5×10¹⁵ kg при Ls~340°. Грубый прежний engineering допуск ±25% не указан как измерительный σ статьи. Плотности показаны по 7.5° кольцам с центром60°,67.5°,…, но **масса** рассчитана в 5° полосах, точный суммарный северный cutoff в тексте не установлен. Поэтому сравнение всей северной полусферы и границы56.25° (поддержка plotted density) показываем как два *условных* значения, не выдавая второе за точное определение total GRS. GRS background может давать upper-bound frost mass; значительное ослабление gamma signal при толщине >75 g/cm² даёт большие неоднозначности. 
- [Aharonson et al. 2004 MOLA](https://doi.org/10.1029/2003JE002223): сезонная topographic height change, **не масса сама по себе**, нужен объёмный ρ, меняющийся в сезоне/местности. Первичная работа пересчитывает совместную оценку ρ≈500±100 kg/m³; Litvak et al. дают широкий южный диапазон ~400–1250 в зависимости от разных MOLA обработок. Прежняя MOLA [Smith 2001](https://doi.org/10.1126/science.1066556) и новая обработка различаются. Не превращать выбранную плотность в «измеренный» local cap. 
- **Новый независимый** [Genova et al. 2016, Icarus](https://www.sciencedirect.com/science/article/pii/S0019103516001287), [авторская полная версия](https://www.researchgate.net/publication/297633790_Seasonal_and_static_gravity_field_of_Mars_from_MGS_Mars_Odyssey_and_MRO_radio_science), Table3, Table4, Eq1–3,8. MGS/ODY/MRO radio tracking data; atmospheric contribution removed with Mars-GRAM2010; odd C30 better determined than even C20, authors note C20 instabilities of MGS/MRO. Table4 ODY-only C20 + joint C30 isolates 11-year monthly fit; Table3 all-mission 3-frequency fit. Source finite published numbers retained in observations.json; no copied article figures or raw paper. Point-mass estimates defined with minima zero, not spatial integration over actual frost. 
- **Новый независимый pressure** [PDS Viking daily mean pressure](https://pds.nasa.gov/ds-view/pds/viewProfile.jsp?dsid=VL1%2FVL2-M-MET-4-DAILY-AVG-PRESSURE-V1.0), exact file SHA6307b96c… already in Q10. Previous pressure gate used VL2 mission year2, here VL1 different instrument. Primary year2 strict, year3 sensitivity with unknown bit quality because all bit-error fields in source year3 sentinel −.999999. No silent zero imputation. 10° Ls bins n≥5, BB, max gap6h, known bit error≤.001, normalize model and observed means over identical available bins. Year2 strict only Ls5–165 (17 bins), year3 separate 27 bins. Cannot infer a full measured annual atmospheric mass from one site: orography, local circulation, weather. [Lange et al. 2022 recalibrated InSight](https://doi.org/10.7910/DVN/RUWICY) data repository returned 403; not pretending InSight pressure retrieved. [Corchete 2025](https://doi.org/10.3389/fspas.2024.1532334) fit InSight→mass to Kelly GRS and fixed27×10¹⁵ kg; therefore not a new independent frost mass validation.

## 2. Независимое сравнение Q13 и Q15

Точный published raw CSV hashes Q13 e510fb0…, Q15 3487edbb…; no large CSV copies in audit. For band edges integrated area `A·[sin(hi)−sin(lo)]/2`, partial masks exact, mass=area×column mass. Seasonal amplitude from annual peak−summer minimum. All 36 modeled bands minimum **0** for both controls, i.e. no permanent simulated CO₂ stock, so changing definition doesn't erase excess; compare summer anomaly, not assume actual residual present in code. The exact matched 15° Ls time means preserve date window; don't misinterpret a daily model peak as 15° observation. Whole planetary dry gas + frost inventory closes within ±1e−6 mbar from six-decimal CSV rounding.

| Seasonal comparator | obs 10¹⁵ kg | Q13 max/time | Q15 max/time | Q15 mean in 15° observed date window |
|---|---:|---|---|---:|
| HEND S50–90 |6.6±.6 @160|8.507@155.37|8.661@156.42|8.612|
| HEND S60–90 |6.1±.6 @166|6.860@169.23|6.906@170.33|6.870|
| NS S60 (secondary)|5.4@165|6.860|6.906|6.865|
| GRS N seasonal approx |3.5@340|4.979@339.18|5.109@340.25|5.088|
| N≥56.25 (support bound, NOT known mass mask) |3.5 comparison only|4.892|5.008|4.984|

The real HEND mask ≥50 matters: Q15 ≥60 looks much closer but isn't comparable to HEND target6.6. S50–90 peak residual +2.0613×10¹⁵ kg, larger than ±.6. The spatial hypothesis is more useful than global cap scaling:

| HEND column max by 10° belt | observation kg/m² | Q13 | Q15 |
|---|---:|---:|---:|
| 50–60°S |164–171 (±12%)|275.80|289.47 @140.61°|
| 70–80°S |~750 (±12%)|840.38|844.07 @178.64°|
| 80–90°S |1000–1120 (±12%)|974.17|974.14 @190.06°|

The worst relative mass excess is equatorward 50–60°, not at the pole tip; 80–90° model even nominally lower and within broad error. HEND explicitly says 70–80 contributes major component; the high-latitudes vs edge peak times differ 35–50° Ls. This motivates seasonal geographic thermal and pressure structures rather than uniformly reducing condensation.

## 3. Independent gravity projection and pressure holdout

Use Eq1–2 normalized C̄ℓ0=Pℓ(sinφ)/√(2ℓ+1) * dm/M_Mars * (R/a_e)^ℓ, integrate exactly over sin latitude for uniform model band column (a_e3396 km, R3389.5 km, MM6.4171e23). Subtract constants via harmonic coefficients from equally spaced Earth-day model rows. Phase uses fixed (e=.0934,Ls_{peri}=251°) and fixed epoch Ls274.1° from [NASA RP1349](https://eclipse.gsfc.nasa.gov/TYPE/mars1.html), 2000 Jan1 0 DT very near 0 UTC; no target-fitted rotation or phase. Table3 Eq3 epoch clear; 5-frequency Table4 monthly fit's separate phase reference not independently established, use only phase-invariant amplitude there, not a phase accusation. Ignore elastic load and topographic radius corrections; structural differences larger than formal coefficient errors possible. 

| Normalized harmonic C30 amplitude ×10⁻⁹ | source | Q13 | Q15 |
|---|---:|---:|---:|
| Annual, Table3 |2.883|2.400|2.428|
| Semiannual, Table3 |.383|.283|.284|
| Triannual, Table3 |.198|.295|.300|
| Annual, monthly Table4 |3.607|2.400|2.428|

C30 annual Table3 fixed phase diff Q13 6.38°, Q15 6.85°; thus **amplitude too small**, not an incorrect season sign. Annual Table4 independent amplitude also too small. Point-pole inversion Eq8, minima shifted to zero, gives Q15 equivalent mass **N3.521/S5.597×10¹⁵ kg** despite true integrated N5.109/S8.700. Genova point-mass south maximum ~8.4 around180 (not interchangeable with HEND spatially distributed 6.6). Model could have *too much widely spread mass and too little projected polar moment* at once; different measurement kernels and years also matter. Do not select one source after seeing result. Reducing both peaks uniformly may worsen independent gravity constraint. Q15 Table3 annual amplitude modestly closer than Q13, semiannual similarly low. C20 unstable in authors' global fit; report both tables but not use very small formal errors to claim precise causal mechanism.

Pressure matched strict VL1 year2 shows correlation 0.994, 17 bins, range 19.397% observed vs Q13 26.044%, Q15 26.375%; Q15 normalized RMSE .02319 (Q13 .02194), dominant trough 145 vs155°, peak in covered 0–170° interval. Primary matched-range criterion ≤6pp fails (6.98pp). Year3 separate unknown-telemetry sensitivity range26.167%, Q15 27.891% (27 common bins), normalized RMSE .02571 and corr .960; passes amplitude diagnostic, not equivalent to independent known-quality full annual. No claim that Q15 passes all pressure observations.

## 4. Latent-equivalent energy scale and exact closed ledger

HEND S excess2.0613×10¹⁵ kg ×590kJ/kg=1.2162×10²¹ J. If spread over actual model positive-deposition area×time (pre-season last zero to peak, includes finite repeated sublimation and all growth bands), **~3.08 W/m²** conditional equivalent. Broad 50–90° mask over preceding 100–130° Ls Earth-day durations (HEND paper mass>1×10¹⁵ period scale) gives3.88→2.96 W/m². N whole nominal3.5 comparison excess1.6093e15, active condensation equivalent3.75 W/m². This is sizing of hypothetical **redistributed** net energy necessary if mismatch due solely to latent flux, not proposed heat input or validated actual thermal reservoir.

Exact carbon diagnostic traced 687×36 Q15 steps, raw SHA2f8cb768…; regeneration available, no 11.8MB trace duplicated. Independent `verify-ledger.mjs` uses opening/closing primitive layer T, ground capacities, local pressure, m0/m1 (not solver's reported residual). Computes each ground sensible, ice sensible and latent, air enthalpy, phase sensible cancellation, SW/LW and exchanged internal fluxes, and global boundary. max local closure1.52e−6 J/m²/step, max global1.70e−5, cumulative −0.00204; mass max1.99e−12 mbar; external heat and water latent input exactly zero. Continuity max2.94e−12. Separate per-layer storage and reported flux differences <4e−14 W/m². No double-counting.

During actual positive-condensation support, area-time weighted fractions (W/m²):
| | Latent release | net ground LW | ground SW | release ground heat | air→ground sensible |
|---|---:|---:|---:|---:|---:|
| S50–90 |12.984|−19.261|+3.551|+2.637|+.075|
| S50–60 |9.269|−19.128|+6.431|+3.133|+.281|
| N50–90 |12.278|−20.538|+3.842|+4.332|+.081|

Thus required ≈3 W/m² is comparable to whole modeled ground thermal release during condensation, much larger than existing net sensible air/ground term. Could be physically meaningful geometry/inertia/optical-LW/partial-p correction, not proof that storage alone is wrong. Additional primary [Piqueux et al. 2023](https://doi.org/10.1029/2022JE007332) finds polar noncondensable enrichment and surface frost point reduction; well-mixed assumption may bias seasonal deposition. More detailed independent peers examine this finite redistribution, H₂O film and thermal inertia. No arbitrary increased sensible coefficient, unlimited heat, or globally changed residual mass.

## Воспроизведение
```sh
node --test audit/audit.test.mjs
# Need exact published Q13 and Q15 CSV, source hashes checked:
Q13_CSV=/path/spectral.csv Q15_CSV=/path/verticalSW.csv node audit/mass.mjs | cmp - audit/baseline-results.json
# exact local ledger regenerated from carbon/replay-ledger.mjs:
Q16_LEDGER=/path/local-ledger.json.gz node audit/verify-ledger.mjs | cmp - audit/ledger-results.json
```

If testing a new candidate use optional Q16_CSV pointing to complete 687-row exact modern daily output; prior CSV still pinned, no science targets altered. New model results are diagnostic, not live canonical prediction. 

### Независимая поправка: годовое «равновесие» скрывает локальную память глубокого грунта

Из точных openingLastYear/closing primitive enthalpies: Q15 годовой S50–60 soil **−.3099007 W/m²**, S50–90−.4733822, S80–90−.7320287; N50–90−.2723690, N80–90−.6305152. Минус означает конечный запас грунта **теряет** тепло, не новый geothermal source. Глубокий слой самой южной полосы 184.313→182.195K, северной 194.172→193.742K. Глобальный грунтовый баланс +.01485712 W/m² (потепление других областей), лёд −.00161830, воздух −.00007805, сумма ≈+.01316077 W/m² совпадает с малой разностью ASR−OLR. То есть глобальный почти нулевой годовой поток не даёт локальное периодическое состояние. Постоянная исходная глубокая температура 195K и разное время распространения сезонного тепла пока оставляют finite transient. В периодическом контроле с adiabatic нижней границей нет ежегодного бесконечного тепла; исчезновение старого полярного release может даже увеличить массу сезонной шапки. Поэтому не лечить excess повторной инициализацией тёплого грунта, не называть малый глобальный drift доказательством settled climate. До физического продвижения требуется same-opening контроль и отдельно оценка локальной сходимости энтальпии/температуры глубоких слоёв. Это не делает 7-year Q15 нерепродуцируемым: он точно воспроизводим как конечный переходный stand, но не равновесный Марс.
