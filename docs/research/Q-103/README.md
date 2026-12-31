# Q-103 · От канонических снимков IX к сухому пространственному shadow-стенду X

**Исследование LM-05/LM-08, не новая глава IX.** Исходный публичный HEAD adbbcc75d2722cf5236cdc7609ddb7d5c02156a7, IX 0.9.22. Цель: проверить, реально ли передать существующие конечные сухие запасы пространственному оператору, не изготовив новый газ, глобальную воду или карту погоды. Вопрос отличается от Q59/Q61: их единственный возраст150.283 и фиксированная смесь теперь заменяются различными фактическими IX-снимками, включая живой момент пользователя; сравниваем область Q89, фактическое движение и причинные ограничения. Эффективный рельеф — только исследовательское начальное приближение, не новое географическое поле.

## 1. Источник состояния и интерпретация интерфейса

sample.mjs читает действительный createWorld с неизменёнными data/world.json, observation-clock.json, MOLA, SITES и ATMOSPHERE_SPECIES, сохраняет точные T, весовую P, все шесть видов, мировые сухие reservoir totals и три локальных диагностики на возрастах 0/50/100/154/155, два дробных неперекрывающихся отложенных возраста 74.25/137.125, Q59 anchor 150.2830052083 и момент сообщения пользователя 31.12.2026 03:23:09 МСК = age158.8486302083. Это модельные значения IX, **не наблюдения настоящего Марса**.

В момент сообщения:

- T глобальная средняя −6.53964°C, P сухого веса 121.1433644 мбар. O₂ **0.0006043646% = 6.04364598 ppm**, парциальное 0.0007321476 мбар (0.0732148 Па), масса 0.01486365 кг/м². По сравнению с genesis 0.13%, 0.008268 мбар, 0.16397018 кг/м²: запас уменьшился примерно в 11 раз, а объёмная доля — в 215 раз из-за увеличившегося общего столба. Не нулевое количество.
- «Влажная площадь» 52.6053222% = арифметическое среднее **трёх колонок по 1 м²**: Valles 57.81597%, Hellas 100%, Olympus 0%. В IX s.wet=mean(s.sites[].water) (src/world.js); текст metrics-note в src/app.js прямо исключает долю планеты. Обнажённая жидкая фаза Valles 6.937916 кг/м², Hellas 21.716543, Olympus 0. Даже 100% локальной колонки не является озером или картой берегов района. Нельзя умножать 52.6% на поверхность планеты. Эти данные не переносятся в пространственный сухой run, не утверждается отсутствие воды физически.

## 2. Привязка массы и оптики

Фактические шесть сухих видовых запасов kgM2 дают среднюю молярную массу M=Σm/Σ(m/M_i), молярные доли x_i=(m_i/M_i)/Σ(m_i/M_i), R_d=R*/M. Видовой вес и парциальное давление нельзя смешивать. Каждый снимок создаёт **отдельное диагностическое начальное состояние**, нет ежедневного reset будущей динамики. При условии идеально перемешанного, изотермического, неподвижного сухого газа сохраняем глобальную массу Σm_i × A (площадь сферы Q59, R=3396190 м, g=3.71 m/s²). Используем фактический coarse MOLA растр ([NASA PDS MOLA MEGDR](https://pds.nasa.gov/ds-view/pds/viewProfile.jsp?dsid=MGS-M-MOLA-5-MEGDR-L3-V1.0)); геометрический алгоритм Q59/Q53: subdivided 0.125° quadrature, exact triangle side assignment, native 0.5° heights retained. Никаких новых снимков, льда, масок воды, источников кислорода.

H=R_d T/g; p_ref=P* A/Σ A_pixel exp(−z/H); exact mesh-area mass σ_i= p_ref Σ_cell A_pixel exp(−z/H)/(g A_cell). z_eff=−H ln(g σ_i/p_ref) даёт фиксированное согласованное равновесие Q61. Для отдельных буквально-средних высот нужен **другой** norm и другая σ_mean. Q59 anchor совпадает с опубликованным σ от Q59 до 2.25e−14 относит. (округление порядка сложения). areaByHeight lossless histogram позволяет повторно вычислить норму по любому конечному пробному снимку без переизобретения карты, не подменяя разрешение MOLA.

| IX age | mean T K | P* мбар | p_ref мбар | native surface P мин–макс, мбар | Ошибка массы при p_ref=P* | native effective midpoint мбар |
|--:|--:|--:|--:|--:|--:|--:|
|0|210.15|6.36|5.83775|0.8493–11.9413|+8.946%|0.42495–5.97481|
|50|239.846|58.6992|54.7700|10.4956–101.1426|+7.174%|5.17340–49.85447|
|100|256.667|93.6303|87.9027|18.7998–155.8437|+6.516%|9.26043–76.76583|
|154|266.089|119.3510|112.3880|25.3992–195.2158|+6.195%|12.50816–96.13642|
|155|266.199|119.7224|112.7416|25.4949–195.7849|+6.192%|12.55525–96.41644|
|158.84863|266.610|121.1434|114.0940|25.8606–197.9630|+6.179%|12.73521–97.48805|

Q89 imports actual Q13 opacity table (120–320K gas, 0.2–200mbar **effective one-layer midpoint**). Evaluated all mesh cells, using actual pc=x_CO₂ gσ, p_d=gσ, actual M, conditional Ts=Ta=T mean (not globally observed surface T), ε=.96. Effective mixture pressure correction unresolved line-specific air/self broadening .75; x_CO2 decreases from 95.2736% to 89.0401%. All nine snapshots numerically inside table at every native populated height and all 320 cells. At observed current age, mesh midpoint range 33.02266–90.37103 mbar, native 12.73521–97.48805 mbar. Both spatial normalization and gate required. This is **numerical table coverage only**. Native full-column/vertical pressure & temperature distribution may leave table, no CIA/line-mixing/H₂O/cloud/dust opacity or high-pressure physical validation, no SW change. Actual Q89 LBL independent source uses modern 6mbar and the 500hPa profile outside source domain: [Q89 primary benchmark](../Q-89/README.md). Original Q13 JS may clamp; Q89 strict rejects and Q103 never extrapolates. Q89 conditional dry-only one-slab diagnostic OLR/down LW (W/m² surface area weighted): genesis106.8792/16.0669, age100240.1227/87.8055, current280.0710/115.2118. These are imposed isothermal equal-surface temperatures, **not IX radiative climate**, not a comparison of actual TOA energy states. No energy flux applied from this diagnostic during the dry control runs.

## 3. Short dry actual Q37 runs, no fabricated water

Actual Q61 terrain-capable axial Q37 run with snapshot-dependent R_d, inherited constant cp=735J/kg/K uncalibrated for evolving mixture. All nine snapshots use normalized σ and corresponding z_eff and zero wind, integration600s; no water field, radiation/heat, additional degassing or escape. Not a forecast: verifies the compatibility of geometry, finite canonical dry stock and existing dynamics. Uniform dry composition is retained as a **passive proportional** mass ledger, not proof of separate species transport or chemistry.

| current age158.848630 | RMS wind at600s, m/s | Max ΔT K |
|--|--:|--:|
| effective height, exact Q59 stock |1.148e−14|5.68e−14|
| literal mean height, corresponding normalized mean-height stock |1.220e−14|5.68e−14|
| mismatched actual mass/effective height → literal mean |0.311493|0.195208|
| mismatched flat-z without changing mass |5.899581|1.302616|
| effective with one initial conserving ±0.6% smooth density perturbation |0.045795|0.000824|

Matched both geometries preserve stock and do not manufacture weather, but mismatching them manufactures winds. Perturbation preserves finite total (normalization only at initialization) and creates real dynamic response, not frozen weather. Two untuned heldout snapshots at ages74.25 and137.125, perturbation 217s:0.015465 and0.016402m/s. Their 600s rest controls also remain near machine zero. All 15 runs (9 rest + 2 heldout perturbation + 4 current contrasts) conservatively preserve dry mass, full energy and atmospheric axial J + terrain torque; actual accepted SSPRK2 face budgets independently checked by array scatter. Geometry archive exact z bins, area and coordinates; each state archived separately under 80KB lossless; no binary >800KB. No browser/mobile performance claimed.

## 4. Decision and next gate

**GO research:** read-only canonical dry input adapter and bounded dry isothermal initial reference now work across nine IX snapshots, including current day. This is tangible reusable input, not a future publication of X. Negative controls prove rejecting incompatible mass/terrain matters even before moisture.

**NO-GO live IX or forecast X:** no spatial global H₂O/ice accessible mass or depth from canonical three columns, no coupling of deep atmosphere source into spatial mesh, dry composition not yet independent species advection, no validated global vertical profile, source Q89 thin/thick validation limits, no atmospheric/ground heat initial stock beyond diagnostic temperatures, no moist cloud or surface precipitation, Q102 common moving pressure-level moist transport pending, no physically calibrated thermal/emissivity fields and no rotating general terrain/entropy theorem. Before meaningful shadow X, build explicit mapping of which canonical reservoirs are global and which are not; retain local columns as local observations, choose physically defensible scenario support for spatial water separately from legacy IX, no arbitrary global mass. Test coupled dry radiation with finite ground and realistic vertical state, actual Q102 species and energy closure, time/mesh convergence, and matched old/new shadow history without touching IX. Do not equate any optical interpolation with validation or turn 52.6% into an inhabited ocean.

## 5. Reproduction and audit
From repo root:

    node docs/research/Q-103/sample.mjs
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B docs/research/Q-103/model.py
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B docs/research/Q-103/verify.py

verification.json: 337 independent checks from archived arrays, long-double native MOLA area via independent trigonometric formula, pressure and species stock independent reconstruction, Q59 anchor, exact UI mean and oxygen display, 27 real actual Q13 JS optics on selected cell endpoints including all snapshots, 6 actual Q89 invalid-domain rejections, full mass/energy/J/torque audit. Independent max species residual 5.13e−16; dry mass9.69e−18, energy1.61e−17, axial1.10e−17 relative; original Q13 JS optics parity ≤3.42e−13 W/m². These are independent mathematical/code-path checks, not independent planetary observations. results.json includes input checksums, archives and exact accepted run diagnostics. GDD/clock/IX/runtime untouched.
