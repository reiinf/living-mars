# Q-14-A · независимое рецензирование и проверка отражённого света

## Проверка постановки
Исходная формулировка координатора: после Q13 проверить абсолютную отражательность грунта и сезонного льда, сохранив спектральный ИК, геометрию солнца, конечные запасы и независимую проверку. Мы сначала проверили её предпосылку. Q13 **не измерял избыточное истинное альбедо Бонда**: сравнивались конечнополосная направленная солнечная радианс TES и полусферическая модель. Координатор согласился с поправкой. Без forward-модели реального направления нельзя приписать расхождение исключительно поверхности. Кроме того, сочетания аэрозольной фазы, SSA (отношение рассеяния к экстинкции), τ, материала, размеров и покрытия инея могут давать похожие остатки. Годовой OLR не превращён в измеренное солнечное альбедо путём требования ASR=OLR.

Соответственно, сначала выполнено различающее сравнение на **одних и тех же** температурах, конечных запасах, открывающем шаг состоянии CO₂ инея, фактической геометрии, локальной τ и энергетическом источнике. Независимая новая карта поверхности здесь лишь условная оптическая гипотеза. Протокол с границами до открытия яркости находится в [PROTOCOL.md](PROTOCOL.md). Ни один вариант не подгонялся по новой яркости или нужному будущему нагреву.

## Новая независимая проверка TES
NASA PDS [MGS TES TSDR V2.0](https://pds-geosciences.wustl.edu/missions/mgs/tes-tsdr.html), выбор volume по дате из астрономической сезонной геометрии Q13 ±целое число лет по 686,98 земных суток, **до яркости**. MY27 большой инфракрасный канал прекратил основной обзор около Ls81°, поэтому поздний BOL-only без современного ему τ не выдаём за совместимое наблюдение; остальные сезоны из MY24, когда прибор работал. Четыре независимых продукта, все holdout:

| Volume / год | UTC исходного продукта | median Ls | BOL/GEO | поддержанная same-year IR τ | полос ≥6/12 |
|---|---|---:|---:|---:|---:|
| 1384 MY27 | 2004-06-07 12:31—08 19:55 | 44,29° | 465 | 363 | 24 |
| 1106 MY24 | 1999-05-02 00:36—03 02:04 | 132,74° | 278 | 258 | 27 |
| 1144 MY24 | 1999-10-13 11:51—14 05:27 | 224,11° | 247 | 211 | 25 |
| 1176 MY24 | 2000-03-07 19:32—09 10:44 | 314,775° | 422 | 391 | 29 |
| **Всего** | | | **1412** | **1223** | **105** |

Первичный бинарный архив `tes-new-rows.tar.gz` содержит только lossless 81-byte пары и attached labels. Decode pinned Q13 format, exact clock+detector, проверка 43 GEO/30 BOL, attached ^TABLE, HEX SHA полного источника. Те же геометрические фильтры, что в Q13: поверхность, местное время 10–16,5 ч, i≤75°, e≤10°, отбор SHA по 5° широте ×30° западной долготе, ≤3 записи/ячейку разнесённые во времени. Ни одна выбранная строка не отвергнута за invalid radiometry/lamp-gap; вычисленный Lambert совпадает с архивным полем до <3×10⁻⁷. Relative azimuth вычислен из `cos phase = cos i cos e + sin i sin e cos Δφ`, все 1412 восстановленных геометрий проходят .03° допуск округления. Не перепутаны фаза планеты/камеры с солнечным зенитом, западная и восточная долгота.

Пыль: NASA PDS [column dust/ice optical depth](https://doi.org/10.17189/kwez-jq47), 12 соседних preselected SOY IR maps, labels MY24/MY27, фактический Ls из TXT, 6×3° gridded East longitude. Измерена **абсорбционная** толщина 9,3 µm местного столба (CDODTOT, колонка9), не нормализованная к 610 Pa. Pick nearest map by Ls, before inspecting cell validity, ≤1° and source time interval enclosing BOL product. All 1412 time support. 1223 have CDODNUM>0, CDODREL≥.8, valid local τ & uncertainty; remaining omitted in primary, **no fallback**. Map values are gridded weighted ±several-sol retrievals (not perfect exact instantaneous site). Conversion τvis≈2,6×τ93 approximation inherited, uncertainty also multiplied; mean τvis .333/.172/.692/.396; mean reported uncertainty .109/.086/.141/.109. Spectral shape, phase and different observing epoch remain structural unknowns. Raw compact maps/data labels and exact source SHA/URLs are in `dust-new-maps.tar.gz`; no overlap of raw MY26 Q13 fixture.

## Измеряемая величина и математическая проверка
TES calibrated I [W/(cm² sr)] and Lambert ratio `A_L=I/[0.01666/r_AU²*cos(i)]` instrument response, finite-band .3–2.9 µm; ×10⁴ converts radiance, not flux. [TES primary calibration report](https://pds.nasa.gov/data/mgs-m-tes-3-tsdr-v1.0/mgst_0162/document/process.pdf) §3.2(9), §3.3. Zero-level 3σ tendency and probable early 1% response accuracy stored separately; not identical to error of hemispheric BRDF. `πI/Fnormal` directional; divide by μ0 for measured Lambert equivalent. True TOA reflected energy integrates upward directions with cos(view-zenith), not one observed value.

Actual-angle photon transport from [optics](../optics/) independently invoked at each row i/e/relative azimuth. Photon histories normalized to incoming horizontal energy, scattered/reflected/absorbed fractions and directional peel-off. HG g=.65 common reference; two independently sourced side-phase variants of Clancy side-angle shape (lower/upper, fixed unobserved forward-lobe width24°) predeclared, no fit. Common Lambertian A45 old values with fixed opening Q13 frost; not exactly Q13's angle-varying surface direct/diffuse. Separately compute Q13 hemispheric proxy **same A** and original angular A controls. Source `spectral.csv` SHA e510fb0… exact published Q13 output; only unique selected previous-day climate values in `state-slice.json.gz`. No local observed CO₂ frost invented, old f=m/(m+1 kg/m²) is model assumption. Same state in all optical branches. 
Independent 10k photon histories for each row and same seed between each optical branch; 12 metadata-hash-selected convergence rows repeated 80k (max difference .00210 albedo), no brightness-based selection. All 1223 scenes arithmetic residual ≤1.4×10⁻¹⁵, no truncated energy. [angle-energy-results.json](angle-energy-results.json) independently integrates *actual* directional radiance over Gauss-Legendre cos(zenith) and azimuth including grazing e89°+, compares escaped photon weight: vacuum Lambert/non-Lambert difference ≤6.11×10⁻¹⁶, dusty HG .000273, high-incidence side-phase .001025, against prior .012 combined sampling/quadrature allowance. Thus direction and flux are physically distinguishable in solver, not normalized to target observation.

## Факторное сравнение на новой выборке
All known-τ rows (1223, 105 bands), longitude cells equal before latitude-band mean; solar-area weighted uses observed normalized response incident geometry. Bias = model − observed:

| Case | bias equal | RMSE equal | RMSE solar-area | % weighted within cell range±.05 |
|---|---:|---:|---:|---:|
| Q13 hemispheric proxy same A | +.05839 | .08390 | .06787 | 89.5 |
| True-direction HG fixed old surface | +.02150 | .05730 | .04920 | 95.0 |
| Side-phase lower | +.02376 | .05825 | .05027 | 94.6 |
| Side-phase upper | +.02727 | .05950 | .05124 | 94.3 |

At identical new data and surface/τ, changing *the comparison/transport from hemispheric to real direction* explains much discrepancy (about 63% of positive bias on this NEW cohort—not a decomposition of prior Q13 original .1 bias where different year/opacity sampling). This is a material independent correction to initial premise, but not proof absolute absorbed power is correct. Scope gate bias≤.04, RMSE≤.08, coverage≥80% passed by true directional HG; side alternatives do not improve by .01 vs HG. In southern winter window (MY24 Ls314.8) HG bias +.04334, so not perfect. Conditional bare −10%/+10% gives RMSE .05228/.06807; optically remove all frost (mass unchanged, deliberately bound) .05432; SSA .90/.96 .05488/.06137; IR τ uncertainty low/high .05866/.05611. Many changes interact and can shift bias; not reason to fit one global coefficient.

Independently digitized [surface](../surface/) OMEGA figure3 coarse A45-like estimate (MY26–30 maps, atmospheric-corrected under their assumptions, τvis=.7 geometry reference; not original numeric atlas, not exact contemporaneous MY24/27, not ideal vacuum Lambert). Grid 5×30° east lon; only ±60° and decoded cell coverage≥.7. Same matched subset 990 rows, 89 bands for all combinations, not filling missing high-latitudes. No new parameter fit to these observations.

| Common mask | bias | RMSE | solar-area RMSE | % weighted range |
|---|---:|---:|---:|---:|
| Same-A Q13 hemisphere proxy | +.05271 | .07550 | .06295 | 91.4 |
| True direction HG constant old A | +.01708 | .04791 | .04487 | 96.7 |
| HG + external spatial A45 map | +.01485 | .02043 | .01981 | 100 |
| Side lower + map | +.01718 | .02231 | .02206 | 100 |
| Side upper + map | +.02064 | .02458 | .02406 | 100 |

All map variants pass the limited predeclared directional proxy criteria, including improvement ≥.01 and no season deterioration >.02. Compared with same-mask uniform A, HG+map sensor-response reflected RMSE 8.20→3.40 W/m² (response band, not bolometric). Mean solar-area weighted *directional* albedo change from map **+0.001531** (not globally darker), phase-only +.002761/+.005676, combined +.004291/+.007213, interaction −3.33×10⁻⁷/+5.91×10⁻⁶. So spatial structure improves fit without an arbitrary mean darkening, and physically improved direction is a different task from fixing planetary energy mean. Fig3 digitization uncertainty/epoch and no full polar map remain. Different phase hypotheses at equal surface not selected over HG. No globally promoted surface map.

## Проверка фактического нового ядра и решения координатора
Source diff of Q14 carbon vs exact Q13: only path re-use of verified Q13 operators and bounded opening-state `surfaceOptics` hook; no changes to mass, pressure solve, latent, flow or new heat sources. Independent 12-day closed test of actual `epsilonOnly` hook with preexisting finite ice (transferred from atmosphere before start) altered 22 frost-band steps. Independent state storage ground/air/CO₂ sensible + latent and recomputation of TOA from exact opening state: max energy 2.568×10⁻⁶ J/m²/step, cumulative 4.80×10⁻⁶, dry species 8.88×10⁻¹⁶ mbar-eq, TOA 1.42×10⁻¹⁴ W/m². [epsilon-check.json](epsilon-check.json). Arithmetic conservation verified; no new energy or species.

Carbon's separate ε-only run (same Q13 opening) improves regional OLR 11.414→11.397, pressure seasonal range 27.50→28.50% (obs28.16%), temperature column RMSE6.921→6.912K, but annual OLR105.688 vs111.7±2.4 and both cap maxima worsen (north5.261e15/south8.748e15 kg). Climate **NO-GO** remains. Coarse spatial direction map local experimental GO does not close independent OLR/cap gates or derive true global R/I. The coordinate decision not to promote new history/forcing is supported; initial attribution fully to surface would not be supported. Next step should independently constrain full absolute map including poles, real angle/phase function and separately measured optical frost coverage and LW emissivity, not choose map darkening or artificial heating to match an equilibrium. No human intervention and no canonical edits.

## Reproduction
```sh
Q=docs/research/Q-14
python3 "$Q/audit/tes-new.py" --summary | cmp - "$Q/audit/tes-new-summary.json"
python3 "$Q/audit/join-dust.py" --summary | cmp - "$Q/audit/dust-new-summary.json"
node "$Q/audit/score-angle.mjs" | cmp - <(gzip -dc "$Q/audit/angle-results.json.gz")
node "$Q/audit/angle-energy.mjs" | cmp - "$Q/audit/angle-energy-results.json"
node "$Q/audit/verify-epsilon.mjs" | cmp - "$Q/audit/epsilon-check.json"
node --test "$Q/audit/audit.test.mjs"
```
For optional source rebuild, `tes-new.py --extract --fetch --work working --archive rebuilt.tgz` verifies SHA of all original V2 tables, `join-dust.py --extract --fetch --work working --dust rebuilt-dust.tgz` retrieves exact source names; compare archive SHA and per-file entries inside index.json. `state-slice.py path/to/regenerated/spectral.csv | gzip -n -9`; source SHA pinned and only Q13 paired regeneration required. No entire prior archive or article figures distributed. 
