# Q-105 — конечная сублимация CO₂ с оплатой скрытой теплоты грунтом

**GO: finite thermodynamic pathway в фактической двухслойной Q99; пройден старый seasonal stop Ls37.6769 и завершены три полных модельных года no-eddy. NO-GO: измеренная кинетика, реальный прогноз погоды, перенос в IX.** Исследовательский расчёт no-eddy продолжен без изменения начальных запасов, закона календаря, геометрии, forcing или транспортных коэффициентов. Эта папка не меняет действующий мир.

## Зачем и что унаследовано

[Q99](../Q-99/README.md) сохранил энтропию конечного столба и грунта, но вариант с outgoing solid enthalpy hs(Tg) не отводит скрытую теплоту от поверхности: на этом пути Tg остаётся постоянной, а холодный CO₂-газ достигает нулевой affinity при недостаточной сублимации. Настоящий Q99 сезон остановился в первый год на 65°N, Ls37.67693, при почти 200 K и ещё 226.828278 kg/m² frost. Продолжение без исправления было бы экстраполяцией за поддерживаемую модель. Q99 отдельно проверил alternate hg(Tg) на этом блокере; здесь именно этот оператор включён в действительную модель, а не только ещё один локальный тест.

Не меняются фактические два изотермических pressure-coordinate слоя Q81/Q93, Q70/Q75 horizontal/vertical exchange, Q11 forcing/MOLA, начальный finite stock и sensible heat H=.1 W/(m² K) (условная величина из старых опытов, не измеренная скорость). Источник насыщения и условной калорики: [Span & Wagner, 1996, eq. 3.12](https://doi.org/10.1063/1.555991); сопоставление скрытой теплоты с независимыми лабораторными ориентирами [NIST Chemistry WebBook](https://webbook.nist.gov/cgi/cbook.cgi?ID=C124389&Mask=224) см. [Q70](../Q-70/README.md). Физически интерпретируется лишь ограниченный режим идеального газа, cp=735 J/(kg K), hg=cp(T−150), L=Rc T² dln(psat)/dT, hs=hg−L; supported frost 85–200 K. Теплоёмкость твёрдой фазы cp−L' положительна на этом диапазоне, на 1001 узле min301.887/max1810.982 J/(kg K). Вне диапазона — fail-closed, не clamp.

Проверки сезонных наблюдений в полном прогоне унаследованы из [Q93](../Q-93/README.md): [Piqueux et al., 2023](https://doi.org/10.1029/2022JE007332) near-ground EF и [Sprague et al., 2007](https://doi.org/10.1029/2005JE002597) Ar column не synchronous и не одна смесь; не подгоняем параметры под их значения.

## Изменение конечного пути

Пусть x — положительное приращение массы CO₂ frost (kg/m²), отрицательное для сублимации. Сохранение участков массы и энтальпии:

    m' = m+x, C_l' = C_l−x, U' = U+x hd, H_l' = H_l−x hd.

Верхняя атмосфера и нижний неконденсирующийся газ на этом локальном шаге не изменяются. Величина U=Csoil(Tg−150)+m hs(Tg), H_l=cp(C_l+I_l)(Tl−150). Действительные pressure-coordinate Ps=g(σl+σu), Pi=gσu, Pc=Ps Cl/(Cl+γIl); Q99 energy ledger включает геопотенциал, не добавляем его повторно.

- Конденсация оставлена на hd=hg(Tair,0), как Q99. Сублимация теперь hd=hg(Tg,0)=hs(Tg,0)+L(Tg,0). Для a=−x>0 грунт дополнительно платит ровно a L(Tg,0) относительно ухода его исходной твёрдой массы. Это gross transferred energy: **не** новый внешний heat source, не повторно прибавляемый к U/H. Воздух получает паровой пакет исходной температуры грунта; его конечная T при сублимации лежит между исходными T воздуха и грунта (конечная смесь с тем же cp).
- Вместо Q99 constant-T sublimation target вычисляем Tg' из полного U'/m' на обоих направлениях. При a запас ограничен frost mass и холодной границей конечной энергии:

    a_max = min(m, [U−Csoil(85−150)−m hs(85)]/[hd−hs(85)]).

  Внутри интервала T грунта убывает (при hd>hs(Tg')), Pc возрастает, psat убывает; следовательно, сначала ищем насыщение или конечный bound. Один ULP внутрь поддерживаемого диапазона при границе — численный guard без подведения тепла. Счётчик phaseTempLimited теперь означает, что потолок допустимого пути ограничен thermal domain, **не** что именно выбранный endpoint обязательно достиг этой границы.
- Сохраняем Q99 критерий полной энтропии S=Sgas,2layers+Sground и исходную pressure integral affinity с ориентированным знаком. Перенос в сторону насыщения не производится при adverse initial affinity; конечный путь ограничивает первый ноль направленной производной, либо насыщение/конечный запас. Bisection ищет noncrossing saturation (40 итераций) и затем entropy bound (36 итераций). Векторизованный state decoder вызывается для каждого trial, но не изменяет начальное состояние. Отдельная sensible heat стадия не изменена, применяется ровно как Q99, без пересчёта скрытой теплоты второй раз.
- Фазовый шаг условно быстрый, не имеет поверхностной площади и физической mass-flux kinetics, поэтому phaseTempLimited, phaseAffinityLimited и phaseUnsaturated — пересекающиеся row-event счётчики, а не площади/доли планеты. phaseLatentGroundJm2 — невзвешенная сумма по row events на всех принятых подшагах. Не трактовать её как среднюю по планете или новый energy budget.

## Контроли и независимые проверки

verify.py использует независимое численное интегрирование ∫ ln(P)dP в каждом слое, а не ту же аналитическую формулу полной S. Точные исходные Q93 negative states и Q99 actual accepted blocker сохранены в источниках. 

| Q93 perturbation ΔU J/m² | legacy phase ΔS J/(m² K) | Q105 dm kg/m² | Q105 ΔS J/(m² K) |
|---:|---:|---:|---:|
|−500|−.166873506|−.094249289|+.271395314|
|0|−.167717352|−.094996747|+.274002127|
|+500|−.168553652|−.095744206|+.276616095|
|+1500|−.170203622|−.097239124|+.281865488|

Все 4 сублимируют до насыщения (не до нуля affinity; конечная oriented derivative ≈+2.23 J/(kg K), поэтому нельзя выдавать за entropy maximum по всем возможным массам). Полная энтропия положительна, противоположный результат старого пути воспроизведён. На точном 65N Q99 state: Tg=199.99999991994, Tl=149.157749410 K; dm=−94.131002690 kg/m², конечный frost132.697274934 kg/m². Ground latent debit55.506457653 MJ/m², Tg'=154.060461876, Tl'=190.941922686 K, ΔS+49989.20897944 J/(m² K), C/E residual0, log residual −.14074818 (affinity-bound, не exact saturation). Совпадает с отдельно сохранённым Q99 alternate.

Новый seed 20261231, **256** независимых фактических Q93 archive cells с U perturb±100kJ/m²: 54 phase candidates, 53 moves, 1 adverse blocked, 11 affinity-limited, 12 unsaturated. Independent ΔS min0, summed +4.12619165 J/(m² K); E≤4.657e−8 J/m², C≤1.137e−13 kg/m², верхний слой и NC bitwise. Independent central FD vs initial affinity≤2.325e−4 J/(kg K), separate sensible stage mass bitwise and heat entropy nonnegative. Точное исчерпание frost при нулевом lower CO₂/positive NC прошло как при Ta180, так и при Ta80; последнее теперь допускается благодаря finite surface energy, unlike Q99 pure-solid donor. Trace 1e−6 kg frost exhausted without rescale. Bare 210K, no CO₂ — unchanged; cold 135K condensation15.25252008kg/m² сохраняет прежний положительный результат. Unsupported lower NC0, frost84K, γ≥2 отказаны. Equal-T sensible bitwise.

Отдельный path-qa.py: scalar Brent oracle использует реальное давление, отдельную грунтовую инверсию и pressure quadrature, не вызывает фазовую функцию для своих endpoints. На 256 других actual Q93 perturb samples (seed55105) + 65°N blocker, 54 moves (30 sub,24 con), 33 sampled derivative positions на каждом ненулевом пути к saturation/stock: max oriented rise 0; agreement по выбранному dm≤1.228e−9 kg/m², полная энтропия min0; agreement ΔS≤2.794e−9 J/(m² K). Это независимое численное подтверждение для проверенных путей, **не универсальная теорема** о concavity вне EOS/проверенных диапазонов.

Дополнительная широкая numerical stress-qa.py (160 синтетических крайних состояний, не реальные условия): 152 accepted, 80 sub и 44 con, независимые S min0, E≤2.826e−8, mass≤1.137e−13. Восемь отказов: 4 strict 80–400K air guard (включены точные граничные T), 3 inherited finite complementarity root residual, 1 exhaustion below 85K support. Это fail-closed, а не утверждение, что вся формально допустимая область безошибочно вычисляется; отдельная работа нужна для предельной численной устойчивости.

## Действительный сезон — три полных года

Actual Q99-matched no-eddy **18 latitude bands ×1374 macro/год ×3 года**, Q11 forcing, bulk vertical6h, eddy mix off, κbulk=1e7, κtracer=1e6, f=.08. Изменены только finite phase path и его диагностический gross latent counter; прежние gas contact, radiation, sensible and transport unchanged. Checkpoints каждые 128 completed macro. Проверен checkpoint 640 (пройден прежний Q99 cutoff Ls37.67693), затем 1280 first year; run завершён спустя 761.624 CPU s (не mobile benchmark).

**Все 4122 actual accepted substeps, 0 retries.** Заключительный статус pass в численной supported model, не validated weather. C+frost closure≤2.487e−11 kg/m², NC≤1.128e−12 kg/m², perstep E≤4.219e−8 J/m², cumulative relative E4.021e−16; phase-ground ledger≤4.769e−7 J/m², phase mass≤2.274e−13 kg/m²; interface work/Φ ledger≤3.425e−9 J/m². Никаких внешних резервуаров или исправления истории. Изменение к концу 3-го года max Δice .0024974 kg/m²/ΔT .001471K, близко к repeatability, не наблюдательный факт.

- 238421 actual gas-contact row-events, no full S losses; 101576 heat-only. 170455 finite phase events >1e−10 kg/m², 170455 audited, missing0, tiny184 отдельно. **0 significant negative full phase S** (min−3.085e−9 J/(m² K), roundoff) против 4948 из 177306 у соответствующего старого Q93. Donor full guard 0 negatives (min−4.657e−9), separate sensible 0 losses, max implicit heat residual8.668e−10 J/m². Proxy same-interface+ground отрицателен148159 раз (min−11.6112): это не полный S, нельзя им заменить полный учёт. Не утверждаем глобальный total entropy theorem для открытого радиационного сезона.
- Phase candidates171771, moves170537, adverse638, affinity3164, temp cap15030, unsaturated3802, frost-exhausted23; max phase log residual .000681387 (все trial accepted phase endpoints), final rows max .000446964. Сублимация/конденсация невзвешенные суммы 13945.458/14747.923 kg/m² по repeated row events; gross latent donor sum8.376551942e9 J/m² также невзвешенная, не площадь/глобальная энергия.
- Final year archive содержит **1374 ×18** actual completed rows, exact chronological reconstruction independent in season-qa.py: C≤2.486e−11 kg/m², NC≤1.127e−12, adjacent E≤2.044e−8 J/m², cumulative E−8.277e−8 J/m². Ps/global/cap bitwise, partial≤2.274e−13 Pa, height≤3.411e−13 m, zero inversion over guard (max6.655e−16), nonnegative stocks. Frost T143.830–151.855K and gas135.177–238.775K, no frost support expansion. The pre-final checkpoint-state.json remains a diagnostic snapshot only (third year macro1280), not final archive.

### Сравнение с полным Q93 и наблюдательными ограничениями

Exact aligned 1374 Ls rows, same physical initial inputs; see compare-season.py/json. Дельты определены без подгонки коэффициентов.

| Metric, final model year | Q93 no eddy | Q105 no eddy |
|---|---:|---:|
| North cap maximum (10¹⁵ kg, Ls345.556) |5.407526|5.401528|
| South cap maximum (10¹⁵ kg, Ls155.400) |8.753948|8.761870|
| Global P min–max (Pa) |525.117–704.179|524.913–704.406|
| Global OLR W/m² |112.00903|112.00753|
| N surface EF maximum |3.16156|3.11078|
| N column EF maximum |1.73546|1.73414|
| N paired EF6–9, column1–2, height<2km |0%|0%|

Mean weighted annual frost34.01525→34.01731 kg/m², RMS map/time difference .54235 kg/m², max5.98552; lower T RMS .495581K (local max9.87149K), upper T .399474K, ground .120457K, Ps .217938Pa, lower EF .036755. Thus bounded phase change repairs the actual entropy defect with relatively small global climatology change, while local differences can be larger.

Observed annual VL2 normalized pressure amplitude28.164%, Q105 calculated global cycle28.2475% sampled in corresponding bins (VL1 observed19.397% vs modeled28.0045%; global pressure not station pressure). No improvement claim. Near-ground N observed EF6–9 not reproduced, paired within condition0%; Q105 N GRScolumn2701.61725, S GRScolumn901.85290. No direct equivalent validation; absolute cap masses still violate Q70/Q75 observations as before. OLR112.00753 close to previously sourced modern orientation111.7±2.4 W/m² ([Creecy et al. 2022](https://doi.org/10.1073/pnas.2121084119)); agreement in aggregate alone not adequate physical validation. Surface frost phase departure max.003158K; lower/upper gas below base frost point fractions10.9885%/9.4614%, minimum deficits−9.6523/−9.1465K. Atmospheric CO₂ precipitation/condensate still not represented. 

**Decision:** seasonal numerical integration GO (actual 3 years); physically realistic seasonal estimate and transfer to IX **NO-GO**. Next test an independently constrained finite latent energy transfer from both reservoirs and upper gas condensation/mass fall (do not add precipitation by hand or tune cap mass). 


## Reproduce

Из корня репозитория:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python docs/research/Q-105/verify.py
    python docs/research/Q-105/path-qa.py
    python docs/research/Q-105/stress-qa.py
    python docs/research/Q-105/model.py
    python docs/research/Q-105/pack-series.py complete
    python docs/research/Q-105/pack-series.py --verify
    python docs/research/Q-105/season-qa.py
    python docs/research/Q-105/compare-season.py

sources.json — точные SHA исходников и внешних зависимостей внутри репозитория. Архив lossless compact chunks <800000 bytes, manifest с побайтовыми SHA; начало/конец и order указаны явно. Финальный архив now complete, 7 raw chunks; reassembly arrays exact. Схема Q99/Q93: Ls, 18× каждый lowerCO2, lowerNC, upperCO2, upperNC, frost, Tg, Tl, Tu, Ps, Pc, Pu, EFl, EFu, EFcolumn, frost depression, interface height, lower/upper deficit, OLR, ASR; отдельные capE15/globalPressurePa arrays. Chronology from Q70 forcing, not sorted Ls order. Failure or deliberate interruption can use explicit pack mode failure/checkpoint, never compare partial cap peaks as annual. 

**NO-GO IX** сохраняется: нет измеренного распределения latent supply между поверхностью и воздухом, 3D или vertical phase/cloud physics, физической кинетики нуклеации/миграции, validated circulation or terrain-local radiation/atmospheric forecast. Никаких изменений живой истории, воды, кислорода, иных запасов или визуального мира.
