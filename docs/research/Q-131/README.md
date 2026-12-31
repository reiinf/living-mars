# Q-131 · Эмпирическая область облачного льда: температура, высота, масса и оседание

**LM08. Исследование, не изменение IX.** Q125 показал консервативный перенос при τSW>1000, но это не доказательство физически реалистичного марсианского облака. Здесь проверены реальные retrieval MCS, лабораторная спектральная область и фактические конечные Q120/Q125 состояния. Ни одна сравниваемая условная банка не изменена для попадания в наблюдения.

## 1. Первичные источники

- NASA PDS [MRO-M-MCS-5-DDR-V6.2, DOI 10.17189/6khc-s052](https://doi.org/10.17189/6khc-s052), фактически скачан именно [DDR.TAB 2008041500](https://atmos.nmsu.edu/PDS/data/MROM_2020/DATA/2008/200804/20080415/2008041500_DDR.TAB) (7,776,970 bytes, SHA256 `d856134f60374ffbe7f01c5487f930dc22f4c4c45fe41250c15de92f83d362f5`) и [MCS_DDR2.FMT](https://pdsatmospheres.nmsu.edu/PDS/data/MROM_2020/LABEL/MCS_DDR2.FMT) (SHA `4a0d991f460ed7c3942a33392cdc98a390177503dfaa7ad6b0a906d171dc6518`). Одна 4h выборка MY29 Ls58.82088–58.89383, 2008-04-15 UTC. DDR2 H2OICE — **extinction/km при 843 cm⁻¹ (11.8624 µm)**; T в K, ALT km над surface point. Тот же отбор, что [Q15](../Q-15/clouds/README.md), 233/433. Это отобранные обнаруженные облака, не полный спектр сезонов или верхняя граница реальной планеты. Опубликованный столб и интеграл видимых сегментов различаются; пропуски не заменяются нулём.
- [Guzewich et al., 2014, DOI 10.1002/2014JE004704](https://doi.org/10.1002/2014JE004704): CRISM retrieval эффективного радиуса, >3µm у нижнего края тропического апгелийного пояса (<20km), ~1µm около 40km; средние ~1.5µm в сезонных полярных облаках. [Smith et al. 2013](https://doi.org/10.1002/jgre.20047) CRISM отдельные слои 5–10km; географические границы высот 17–33km и 25–45km. Не сводим все облака к единственному r=4µm, но и не обращаем наблюдаемый эффективный радиус в размер всех частиц.
- [Kleinböhl et al. 2024](https://doi.org/10.1016/j.icarus.2024.116000), §2 и §5.2.1: MCS standard r_eff=1.41µm gamma distribution; 843 cm⁻¹. Пример MY29 Ls31.6–45.6° содержит повышенные τ~.1–.2 в апгелийном поясе. Отношение τvis(~600nm)/τ843 ~3.1 при стандартном PSD, ~1.6 при размере ~3µm; это отношения другого proxy и instrument wavelength, **не постоянная конверсия broadband SW Q125**. Новая far-IR retrieval расширяет динамический диапазон непрозрачных limb profiles; прежняя выборка имеет пропуски и bias.
- [EMIRS 2025, DOI 10.1029/2025JE008961, NASA NTRS](https://ntrs.nasa.gov/citations/20250007810): за два марсианских года в апгелийном поясе zonal mean IR optical depth ~.5 утром/~.15 около полудня. Не отдельная точечная opacity843 для всех географий и размеров, не потолок.
- [Whiteway et al. 2009, DOI 10.1126/science.1172344](https://doi.org/10.1126/science.1172344) Phoenix lidar 532 nm, местный Ls122°. Облако около 4km и fall streaks; условная колонная оценка ~1.9g/m² при r≈35µm и Q≈2, радиус оценён по оседанию вытянутых кристаллов. Моделируемая T на 4km около 207K и насыщенная плотность пара 5mg/m³. Это другой режим, геометрия и спектр; 35µm ниже тестируется только как крайний условный сферический drag, не CRISM размер обычного облака.
- [Clapp, Miller & Worsnop 1995](https://doi.org/10.1021/j100017a010) laboratory aerosol extinction crystalline H₂O ice, измерения 130–210K, опубликованные измеренные оптические таблицы с неопределённостями в [Oxford ARIA](https://eodg.atm.ox.ac.uk/ARIA/search). Загрузили точные 140/150/160/170/180/190/200/210K файлы, SHA сохранены в исходнике/результатах. Их диапазон 800–4004 cm⁻¹ покрывает именно 843. [Warren & Brandt 2008](https://doi.org/10.1029/2007JD009744) nominal 266K и [Iwabuchi & Yang 2011](https://doi.org/10.1016/j.jqsrt.2011.06.017) подтверждают значимость температурной зависимости; 266K индекс не выдаём за холодный. Предыдущий [Hinson & Wilson 2004](https://doi.org/10.1029/2003JE002129) 4µm/180K broadband proxy остаётся отдельной гипотезой Q125.

## 2. Воспроизведённый измеренный диапазон

`observations.py` заново парсит фактический raw DDR, сверяя все ID по Q15. 6071 adjacent valid pressure/altitude/cloud segments; ничего не заполняется за границами наблюдений. Интегрируем линейные k(z), T(z), z и ln p при log-pressure interpolation; точная формула ∫ y k dx, делённая на ∫ k, даёт extinction-weighted T/altitude, exp(weighted ln p) — геометрическое давление. Это не нижняя/верхняя граница облака, не массовый центроид при неизвестном PSD. Измеренное optical weight имеет валидные положительные T и T uncertainty для всех сегментов с opacity. 

| Величина | Min | P10 | Median | P90 | Max |
|---|---:|---:|---:|---:|---:|
| weighted T, K |140.93|162.65|177.90|186.24|192.00|
| weighted altitude, km |4.20|10.59|19.62|29.67|44.88|
| geometric p, Pa |5.04|39.35|119.00|241.92|362.12|
| fraction measured τ above p/Ps=.5 |.0212|.858|.9976|1|1|

Ps actual 385–1190Pa; reported τ843 .003–.1172; maximum across all selected reported τ+3σ = .1531, **не статистически строгий глобальный верхний предел**. Published optical column quality filter, не independent truth. 144 / 233 профилей одновременно имеют полный температурный лабораторный support (140–210K) и measured/report opacity ratio .8–1.2. Остальные не удаляем для диагноза, но нельзя объявлять полный mass retrieval. 193 профиля имеют полный температурный support точно с допуском 1e-10; у некоторых остальных >55% измеренной оптической толщины в support, незамеренные/неподдержанные массы не заполнены.

### Условное преобразование именно в 843 cm⁻¹

Берём фактические соседние значения измеренных n,k и δn,δk, линейно интерполируем 843 cm⁻¹ без выхода за лабораторный диапазон. Между 140–210K линейная интерполяция RI. У сфер Mie Qext=2/x² Σ(2n+1)Re(a_n+b_n), Qabs=Qext−Qsca, x=2πr/λ. Считаем через complex spherical Bessel независимо от прежнего Q14 кода; сверка с Q14 C++ recurrence. Массовое сечение κ843=3Qext/(4ρr), ρ=917. Локальные размеры и δRI углы ± проверяются отдельно. 1/1.41/1.5/2/3/4µm — тестируемые монодисперсные аналоги, **не** gamma retrieval PSD. 35µm — отдельная чувствительность Phoenix, не типичный CRISM размер. В наблюдениях применяется extinction при измеренном wavelength, не broadband SW. При r=1–4µm sampled nominal κ=454.5…588.2 m²/kg, углы ±δRI при лабораторных nodes 447.709…596.964 m²/kg. 35µm nominal κ52.38–52.63. Углы — sampled sensitivity, не математическая граница по всем возможным размерам/PSD/температурам. 

Интегрируем ∫ k(z)/κ(T(z),r) dz в температурно допустимых оптических сегментах (3-point Gauss, pretabulated κ every .25K; отдельно 7-point и random interpolation holdouts). У 144 профилей с полным лабораторным support и .8–1.2 reported coverage условный **retrieved** mass в g/m²:

| r µm | median | max |
|---|---:|---:|
|1|.04588|.23889|
|1.5|.04059|.21310|
|3|.03974|.21012|
|4|.04514|.23785|
|35 (отдельный sensitivity)|.41164|2.12826|

Для наглядного **sample stress comparison** делим maximum reported τ+3σ 0.1531 на минимальное sampled κ среди 1–4µm/температурных узлов/RI углов ≈447.709. Получаем .000341963 kg/m² (~0.342g/m²). Не физическая ёмкость атмосферы и не универсальный предел; применяется только как сравнительная шкала при замороженной лабораторной гипотезе. Для 35µm она другая (~2.9g/m²), что также показывает различие microphysics. Не выбираем r/T для прохода gate.

## 3. Сравнение фактических Q120 и Q125 диагнозов

`diagnosis.npz` включает все положительные облачные записи sampled pre/post и cumulative endpoints Q120 (392 положительных, включая повторы одних initial states) и Q125 archive rows (115) плюс шесть реальных thin Q119 срезов. Всего 513. Ни одной исходной массы не изменено. Используем q8 W−V−L, реальные слоевые T/Ps/Pi; условный geometric pressure/altitude центроид из двух-layer uniform mixing geometry (нижний конечный log pressure integral и бесконечный upper с exp decay), **не** наблюдение разрешённого vertical profile. В weighted T взвешиваем I, что эквивалентно κ=const, не строгому optical weighting при переменных r/T; отдельная явно условная geometry comparison. Для фактического T разрешаем 843 Mie только если все positive cloud layers внутри lab 140–210K (допуск 1e-10K на roundoff), иначе sentinel −1 (отсутствие результата, **не нулевая opacity**). Отдельно всегда можно показать замороженный cold-lab stress scale без применения его к тёплой физике.

| Источник | positive rows | actual ice, kg/m² | Q125 τSW 4µm conditional | отношение к .342g/m² stress scale |
|---|---:|---:|---:|---:|
| Q120 |392|.30812–2.74177|157.50–1401.53|901–8018×|
| Q101 |26|.10478–2.74177|53.56–1401.53|306–8018×|
| Q107 |32|.10763–2.74177|55.02–1401.53|315–8018×|
| Q108 |29|.03717–4.34879|19.00–2223.00|109–12717×|
| Q114 |28|.34761–2.74177|177.69–1401.53|1017–8018×|
| Q119 thin |6|.00029344|.15|.858×|

Это **не** сравнение SW extinction с MCS IR напрямую. При реально поддержанном T r=3µm условная τ843 = .15061–1407.01 across all supported rows. У остальных 371/513 opacity для actual T не вычисляется; Q120 T weighted 210.0–213.495 K против измеренных 140.93–192.0 K и pressure намного больше современного. 84 /392 Q120 rows на lab T endpoint, 308 вне. Ни поздний Ls50-е, ни плотная dry atmosphere не равны MCS MY29 Ls58.82–58.89. Даже совпадение массы одного тонкого Q119 не калибрует профиль. 

Строгий gate применяет наблюдаемый subgroup (|lat|≤30, ≤−50, ≥50, midlat; daylight SZA<85/night>95/twilight; фактическая траектория Q83 solar normal), sample envelope Ls, Ps±3σ, T±3δT, z, pcent и τ843,r3≤max reported +3σ. **Ноль** строк совпадает одновременно; индивидуальные counts: group475, Ls0, Ps6, T3, z249, pcent6, τ-r3 magnitude0. Это sample compatibility, не строгая совместная вероятность. Не объявляем все наблюдаемые облака невозможными или будущие плотные облака неверными; просто нет эмпирического основания включать Q125 в IX как калиброванную microphysics. Много строк являются повторным initial/endpoint sampling, не независимые наблюдения.

## 4. Реальная конечная sedimentation sensitivity без создания нового облака

Два deterministic min/max positive ice cells156,120 из actual seeded Q120 10800s endpoint; открывающий существующий запас q/s взят побитово. Продолжение только локального фактического Q114 `step` c horizontal=False, реальное Q107 drag, K1000 и k3e−7 как Q120, transparent-cloud Q114 dry spectral heating (Q125 здесь **не** подменяет источник). 1h continuation same solar path, одинаковые finite bank/temperature/pressure; r1.5,3,35µm, no-fall matched, dt100/50. Это controlled 1-local-column experiment с отсутствием horizontal exchange, не Q120 мировой прогноз. Выбранные 35µm проходят исходный Q107 Re guard; это conditional sphere sensitivity, не наблюдаемые в этих клетках крупные частицы.

| cell/opening I kg/m² | r µm / dt | upper fall kg/m² за 1h | final suspended ice kg/m² |
|---|---|---:|---:|
|156 / .3081209|1.5/100|.00002685|.2939182|
||3/100|.00008306|.2938625|
||35/100|.00845942|.2855493|
||no-fall|0|.2939449|
||3/50|.00008309|.2938629|
|120 / 2.5905931|1.5/100|.00022591|2.5466417|
||3/100|.00070094|2.5461705|
||35/100|.07165257|2.4757899|
||no-fall|0|2.5468658|
||3/50|.00070104|2.5461711|

Верхний лёд частично сублимирует после переноса/нагрева, surface snow settled=0 во всех десяти controls; реальные surface evaporation и фазовая вода остаются в конечной книге. Крупные условные частицы падают существенно быстрее, однако за 1h даже этот крайний случай оставляет тысячи современно-observed-scale масс (в сравнительной 1–4µm шкале; 35µm optical scale иная). Это не основание назначить r35 для искусственного удаления большого ледяного seed. 3µm control on prior Q120 stage4 recorded pre/qlocal/post_s — побитовая parity actual Q114 local prefix, без воспроизведения horizon.

## 5. Независимая проверка и запуск

`verify.py` сверяет независимые 7-point Gauss integration, ID, published opacity/actual Q15 integrated result, Mie E/A с отдельным C++ Q14 inward Riccati-Bessel recurrence (временно компилируется в /tmp, исходники не меняются), random temperature interpolation and fail-closed, 513 source q/I/P and actual-T τ guard, exact q/s finite stocks and independent H+KE+terrain and absolute axial ledger across all local steps. Heldout actual Q120 cell194 2.4µm, nondivisible 73+73+29 s. **9910 checks**: Q15 integrated τ diff2.78e−17, weighted T1.14e−13 K, altitude2.85e−14 km, independent Q14 Mie E/A 1.78e−15, κ fine-grid interpolation max relative8.78e−7, mass quadrature abs5.52e−9 kg/m². Actual layer dry/water max2.12e−12 kg/m², independent energy max9.05e−7 J/m², axial .00143 (kg m²/s)/m² absolute against large planetary angular ledger; heldout mass7e−14, energy4.63e−8, axial5.79e−5. Compact source extracts/archives include hashes.

```bash
cd docs/research/Q-131
curl -fL 'https://atmos.nmsu.edu/PDS/data/MROM_2020/DATA/2008/200804/20080415/2008041500_DDR.TAB' -o /tmp/q131-ddr.tab
for t in 140 150 160 170 180 190 200 210; do
  if [ "$t" -lt 150 ]; then range=100K_to_149K; elif [ "$t" -lt 200 ]; then range=150K_to_199K; else range=200K_to_300K; fi
  curl -fL "https://eodg.atm.ox.ac.uk/ARIA/data_files/Water_and_Ice/Ice/$range/Ice_${t}K_(Clapp_et_al_1995)/ice_${t}K_Clapp_1995.ri" -o "/tmp/q131-clapp-$t.ri"
done
OPENBLAS_NUM_THREADS=1 python -B observations.py /tmp/q131-ddr.tab /tmp/q131-clapp-{140,150,160,170,180,190,200,210}.ri
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B model.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B verify.py
```

Source raw large files are **not** distributed, compact actual adjacent-level segments and original spectral input brackets are saved. **GO** for observation-context diagnostics, explicitly bounded temperature/843 point optical data and frozen-comparison scale, exact conditional sedimentation sensitivity. **NO-GO** modern physical calibration or future cloud forecast; no observed joint altitude/PSD/temperature optical forward retrieval fit, no future water-bank or finite nuclei/number/size distribution, no dense warm spectral ice data for most Q120. Need self-consistent finite nucleation/size/transport and modern pressure/temperature/humidity initialized comparison; not impose observed cloud mass or particle size on future IX to obtain a hoped-for result.
