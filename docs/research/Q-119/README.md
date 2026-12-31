# Q-119 · Оптика конечного облачного льда: допустимый тонкий диапазон, SW и спектральный LW

**LM08. Исследовательский оператор; IX не меняется.** Сопряжение фактического локального термодинамического состояния [Q101](../Q-101/README.md)/[Q107](../Q-107/README.md), спектрального сухого переноса [Q89](../Q-89/README.md) и явно ограниченной оптики водяного льда. Не повтор Q12/Q15 (те использовали изолированное оптическое облако или условную геометрию): здесь масса льда берётся из фактической конечной фазовой ячейки, IR добавляется к существующему сухому спектру, и полный поток фактически меняет энтальпию, фазу и поверхность с книгой Q101. Нет заявления о прогнозе будущего климата, новом облаке, новом источнике воды/тепла или произвольном увеличении плотности атмосферы.

## 1. Свидетельства и границы

| Первичный источник | Что именно измерено / рассчитано |
|---|---|
| [Guzewich et al., 2014, CRISM](https://doi.org/10.1002/2014JE004704) | Дистанционное извлечение размера водяного льда: эффективный радиус >3 мкм у нижнего края апгелийного пояса, примерно 1 мкм к 40 км; полярные облака ~1.5 мкм. Не один универсальный радиус, не аэродинамический размер отдельных кристаллов. |
| [Hinson & Wilson 2004 §33–36, табл. 1](https://doi.org/10.1029/2003JE002129), [полный текст NOAA](https://www.gfdl.noaa.gov/bibliography/related_files/hinson0401.pdf#page=7) | Коэффициенты **рассчитаны Mie** для 4 мкм сфер чистого льда при 180 K: SW 0.1–5 мкм Qext=2.5/ω=.98/g=.80; IR 5–11.6 мкм Qext=1.313, ω=.484; 11.6–20 мкм 1.691,.516; 20–100 мкм .372,.437. Узкие 12 мкм Qabs=1.315 **не** среднее широкополосное Qabs≈.818. Эти константы не измерены для будущих размеров, форм, T или смеси газа. Используем как замороженный условный материальный прокси. |
| [MCS PDS DDR V6.2](https://doi.org/10.17189/6khc-s052), фактическая производная [Q15](../Q-15/clouds/README.md) | 2008-04-15 одно окно Ls58.8°, 233 прошедших отбор профиля из 433; опубликованная **extinction** τ11.9 мкм min/.1-quantile/median/.9-quantile/max = .003/.00462/.0166/.05306/.1172. Для 75 тропических .00464/.0259/.0702 P10/50/90. Это не климатология, не доля облачного покрытия. Не пересчитываем эти числа как видимый или absorption τ без соответствующей модели частиц. Архив actual `mcs.json.gz` и исходный raw SHA сохранены в Q15. |
| [Kleinböhl et al. 2024 Icarus, §5.2.1](https://doi.org/10.1016/j.icarus.2024.116000) | MCS референс extinction 843 cm⁻¹ (~11.86 мкм); в апгелийном поясе 2010 MY29 встречаются ~0.1–0.2. Видимая τ/843cm⁻¹ зависит от размера/принятых свойств: ~3.1 для стандартной модели, ~1.6 для ~3 мкм. Это не постоянный коэффициент. |
| [Smith et al. 2013 CRISM](https://doi.org/10.1002/jgre.20047) | В Q15 приведён отдельный пример τ=.35 на 2219 nm; не broadband SW, не совпадающий с MCS момент. |
| [Whiteway et al. 2009, Phoenix lidar, pp. 68–70](https://doi.org/10.1126/science.1172344) | Наземный lidar 532 nm, из extinction оценено ~1.9 г/м² ледяного столба и 35 мкм объёмно-эквивалентный размер вытянутого ледяного кристалла по fall streak. Как в Q107: это косвенная локальная оценка, а не наблюдение массы глобальных 4 мкм облаков. |
| [EMIRS 2025, full diurnal cycle](https://doi.org/10.1029/2025JE008961) | Дневные/ночные IR retrieval, апгелийный зональный средний максимум α~0.5 утром, минимум ~0.15 около полудня; IR optical depth не автоматически видимая extinction. |

`I=W−V−L` в кг/м² настоящей ячейки (не вся её вода). Для **заданной** компактной сферы `τ_ext=3Q_ext I/(4ρr)`, `ρ=917 kg/m³`, r=4 μm. Qabs=(1−ω)Qext; узкие 12μm Qabs отдельный диагностический коэффициент. Условный внутренний guard: τSW ≤.30; солнечный прямой путь τSW/μ ≤1, иначе отказ. Это **выбранный консервативный диапазон тонкого приближения**, не измеренный верхний предел Марса. Для .30 нужно не более 0.58688 г/м², τabs12=.1578; для .15 0.29344 г/м² и τabs12=.0789. У ледяного столба Phoenix 1.9 г/м² при его условном Qext=2 и 35 μm сферическом радиусе τvis~.0888, а при другом 4 μm и Qext=2.5 та же масса дала бы .9712, вне guard. Нельзя смешивать эти оптические выводы или ограничивать массу изменением радиуса ради прохождения gate.

### Фактическая проблема масштаба

| Архив | Число положительных облачных колонок, rejected | Диапазон условной τSW у положительных |
|---|---:|---:|
| Q101 half-seed начальный/конечный |14/12|180.10–1401.53 / 53.56–524.90|
| Q107 K1000/3µm начальный/конечный (пересчёт τ **для отдельной** 4µm optical hypothesis) |14/14|180.10–1401.53 /173.32–1379.05|
| Q107 условное низкое давление начальный/конечный |2/2|55.40–70.24 /55.02–69.86|
| Q108 cold_cloud начальный/конечный |14/15|232.09–2223.00 /19.00–2209.45|

**Все 87 положительные записи (в восьми полях, включая повторы одних initial states) отвергнуты**, не `τ=.3` clipping, не игнорирование оставшейся облачной массы. Не годится применять даже современный тонкий облачный интерфейс ко всем толстым экспериментальным облакам; Mie single particle + тонкий radiation bridge не доказывают корректность оптически очень плотного влажного воздуха, разброса форм/размеров, облачных покрывающих долей и многократного рассеяния. Existing Q101 dry-only optics of these conditional banks were not a proof of weather; Q119 не запускает динамику их облачного парника.

## 2. Реальная фазовая траектория для малого допустимого облака

Вместо произвольного cloud cap используем **реально исчезающий исходный облачный запас** из предыдущего стенда. Для четырёх объявленных Q101 ячеек 85,156,257,284 повторно проигрывается actual same cold half-seed `Q101.step` dt300, без изменения запасов, скорости mix/fall, GRS, температуры или Солнца. 85/156 проходят исчезновение льда до архивного часа; 257/284 имеют **битово идентичные** результаты первых 3600s с архивом Q101 и продолжены той же формулой (~4650–4790s). Для двух pressure-scale .05 ячеек 120/242 берутся точные исходные `q0/s0` из Q107 `lower_pressure.npz` с их уже существующей конечной водой; затем запускается **отдельный** явно Q101 fixed-rate comparator, dt137, а не повтор Q107 K1000 и не реальная современная колонка. Он даёт условный современный порядок давления и эрозию того же конечного ледяного запаса.

В момент когда реальные соседние шаги пересекают заранее объявленный тонкий диагностический диапазон τ=.15, локализуем внутри этого интервала фактическим шагом Q101 с истинным solar midpoint (переменяем только дробную длительность диагностики). Биссекция сохраняет обе исходные границы интервала, историю и фактическую фазовую ячейку, не устанавливает вручную I или T и не прибавляет/извлекает кг воды. Начальный лёд был велик и в этой контрфактической transparent-cloud траектории исчезает; найденный тонкий срез — допустимая **точка открытия** для сравнения оптики, а не утверждение, что толстое предыдущее облако в реальной радиации прошло бы этот путь. В реальной модели толстая фаза должна использовать другого обоснованного решателя или fail closed.

| срез | время пути s | реальные крайние I в полном исходном шаге kg/m² | P нижн./верх. base Pa | T upper K | S горизонтал. W/m² |
|---|---:|---:|---|---:|---:|
| Q101 ночь 85 |2992.468|.0495054 → 0|10100/3182|222.097|0|
| Q101 ночь 156 |2374.624|.0441264 → 0|13718/3182|220.311|0|
| Q101 день 257 |4789.603|.0680340 → 0|14976/3185|227.078|364.889|
| Q101 день 284 |4646.843|.0339955 → 0|14688/3184|226.750|469.771|
| Q107 base/ночь 120 |4612.883|.00265493 → 0|634.89/159.43|210.178|0|
| Q107 base/день 242 |3929.412|.00289591 → 0|630.82/159.36|209.228|478.322|

Opening all `I_upper`≈0.00029344 kg/m², no lower cloud. τSW≈.15, τabs12≈.0789. Column mass source exactly preserved to roundoff; no claim that it actually happens in IX or on present Mars. **All cloud temperatures differ from 180K**, so Hinson frozen sphere constants are only a sensitivity assumption; no calibrated temperature dependence. Q89 dry gas constraints remain (actual trace W/D≤1%, T/P table, no water vapor line/cloud dense adaptation; thick pressure numerical coverage ≠ validated climate).

## 3. Coupled heat and energy

**SW**: incident direct `S` is actual horizontal Q83 sunlight, μ=S/solar-normal. Each slab intercepts 1−exp(−τ/μ), absorbs (1−ω), directs scattered source into up/down diffuse with (1∓g)/2. Two slabs then exchange diffuse up/down with 1.66 path factor, single-event slab coefficients `r=(1−e^-1.66τ)ω(1−g)/2`, `a=(1−e^-1.66τ)(1−ω)`, `t=1−r−a`. All interlayer/surface reflected exchanges solved simultaneously (not exact internal slab angular multiple scattering). Surface Lambert albedo unchanged. To preserve Q101 clear-ray baseline, retain its explicitly conditional dry/background heating allocation: 8% of net absorbed noncloud boundary flux distributed by dry layer mass, 92% surface. This is bookkeeping, not a separately validated depth-resolved SW gas/dust transfer. Cloud SW absorption is additive only **within** the incoming energy ledger; outgoing reflected energy counted once.

**LW**: Q89/Q101 actual pressure- and temperature-dependent CO₂ rank-k absorption reproduced (actual finite dry mass and conditional broadening). Hinson three IR bands use Qabs≈.677508/.818444/.209436. Add cloud absorption optical depths to gas (not emissivities) per actual ice mass in each corresponding layer; share its T, source `(1−exp(−1.66(τgas+τice))) B(T)`. Coarse band averaging by wavenumber range overlap at band boundary; no fictitious spectral rank-position correlation. Retain all native Q89 Planck bands outside 400–1800 cm⁻¹ for cloud-only supported wavelengths; residual transparent beyond supported data. Q89 absent dry opacities left transparent. **LW scattering ignored** across all bands (not a general exact cloudy transfer), Hinson constants at 180 K only; no extra opacity for liquid, H₂O gas, dust, dense CO₂ beyond inherited table, or future particle shapes. Finite matched clear path reduces to actual Q101 `moist_lw` and full thermal source exactly in these states.

`Q101.q55.project` recalculates both layers' phases with actual heat; `Q62.account` tracks moving interface work/pressure, finite Q45 surface/deep capacities; external input only ASR−OLR, no latent heat injected again. Radiation changes phase, **not** total H₂O in each layer or surface stock. Six same-opening controls, 30s radiation+contact only, clear (optical ice invisible, **same physical cloud mass**), SW only, LW only and both; no horizontal/vertical/sedimentation during this isolated heat interval. Re-evaluated two 15s steps as sensitivity (same opening solar forcing). No projection or correction to impose cloud optical thickness on final state; if next state outside gate further coupled step would fail.

| opening | SW-only Δsurface / ΔASR W/m² | LW-only Δsurface / ΔOLR W/m² | both Δsurface / Δair lower,upper / ΔTOA W/m² |
|---|---|---|---|
| Q101 night85 |0/0|+3.189/−3.175|+3.189 / +1.203,−1.216 / +3.175|
| Q101 night156 |0/0|+2.777/−3.975|+2.777 / +1.477,−.279 / +3.975|
| Q101 day257 |−4.704/−3.451|+3.154/−3.935|−1.550 / +1.361,+.673 / +.484|
| Q101 day284 |−4.117/−2.629|+3.150/−4.153|−.968 / +1.377,+1.115 / +1.524|
| low-P night120 |0/0|+3.691/−3.587|+3.691 / +.688,−.792 / +3.587|
| low-P day242 |−4.095/−2.594|+3.599/−8.915|−.496 / +.425,+6.392 / +6.321|

Δ relative to identical opening clear optics, not net absolute warming: night surface remains losing ~97–116 W/m²; cloud reduces that loss slightly. Day surface still gains net energy but cloud reduces it at these local opening conditions. Downward LW increments 2.89–3.84 W/m². Surface flux sign is different from TOA and layer redistribution; cannot replace with one warming knob. Conditional low-pressure day *air-upper* may gain rather than lose heat from extra ice absorption. Neither conclusion generalizes to other radii, pressure, latitude or cloudy mass. After 30s, both-case upper ice 0.2063–0.3036 g/m²; phase can increase or decrease despite unchanged local H₂O. Half-step re-evaluation max air T difference 2.25e−4 K and cloud mass 2.282e−6 kg/m² (largest at low-P day, ~1.1% of final cloud). No claim of steady climate or converged weather; observed order-of-magnitude of flux not a calibration.

## 4. QA and reproduction

`verify.py` uses independent scalar/Scipy gas interpolation, independent weighted IR band coefficient construction and per-rank two-layer source equation, separate iterative positive direct/diffuse radiosity solution compared to matrix solve, longdouble sum of actual endpoint H/E, finite water/dry stock and external net energy. Replay actual six source trajectories up to exact opening time and full crossing endpoint independently, source difference exactly 0; exact Q101 clear source parity. Explicit guards thick archived positive cases (none capped), low solar slant, out-of-table gas pressure and invalid solar geometry. Heldout actual qualifying phase state cell257, 17s, S137.5 W/m², μ=.51, albedo=.31, energy conserved and finite ice remains (not actual solar path, a separate radiative heldout). 1243 checks, independent relative gas opacity error ≤1.65e−14, ice τ absolute ≤1.39e−17, individual LW interfaces ≤7.55e−15 W/m² and SW ≤5.69e−14, Q101 clear flux difference ≤2.28e−13 W/m², independently summed mass exactly 0, energy residual ≤5.24e−8 J/m². Each model local absolute energy residual ≤2.02e−7 J/m²; archive results have paired interface details and raw source/phase/flux, total six compact NPZ each <90KB with deterministic hash and source SHA.

```bash
cd docs/research/Q-119
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B model.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B verify.py
```

**GO**: bounded thin-cloud source coupling conditional on physical finite/cloud-partition state; directional SW vs band LW visible effects and exact ledger; explicit guard on common prior large-mass clouds. **NO-GO**: thick cloud optics, high-angle/low-sun beyond stated thin slant, dense gas/H₂O line and continuum opacity validation, variable particle size/temperature/shape/coherent scattering, global atmosphere forecast, precipitation, IX. Next concrete step physical particle size distribution and number-density/ice mass from actual finite microphysics, modern matched directional spectral retrieval (e.g. ice opacity from MCS/EMIRS with correct size/T), higher-order radiation scattering and thick-cloud-domain verification; integrate with common Q108/Q114 mover only after opacity and column support agree. Never force model clouds or rainfall by prescribing optical depth or cap hidden ice.
