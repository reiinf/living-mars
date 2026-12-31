# Q-125 · Конечный облачный лёд: толстый слой и многократное рассеяние

**LM08. Только исследование.** В [Q-119](../Q-119/README.md) приближение одного события внутри слоя честно отклоняло 87 положительных записей с условной SW оптической толщиной больше 0.3. Здесь решается другой двухпоточный оператор с многократным рассеянием на той же конечной массе льда; нет искусственного cap, уменьшения частиц/массы, добавления воды или утверждения о текущих облаках IX.

## 1. Источники и материальный диапазон

- [Joseph, Wiscombe & Weinman (1976), Eqs. 5, 13–14, 17](https://doi.org/10.1175/1520-0469(1976)033%3C2452:TDEAFR%3E2.0.CO;2), [открытая запись NASA](https://ntrs.nasa.gov/citations/19770033965): delta-scaling для прямого пика HG, с сохранением absorptive и transport optical depth. Не используем их Eddington closure целиком; ниже **quadrature SW**.
- [Meador & Weaver (1980), 630–643](https://doi.org/10.1175/1520-0469(1980)037%3C0630:TSATRT%3E2.0.CO;2), [NASA](https://ntrs.nasa.gov/search.jsp?R=19800045589): двухпоточная унификация, методы quadrature/hemispheric и сравнения с дискретными ординатами. [Toon et al. (1989)](https://doi.org/10.1029/JD094iD13p16287) — устойчивый многослойный перенос; [Cahoy, Marley & Fortney (2010), §3.2.1, Eqs. 9–12](https://doi.org/10.1088/0004-637X/724/1/189) — явная angular quadrature и источники. Мы заново выводим положительные решения слоёв и интерфейсов, не копируем их код и **не переносим точность этих статей на данную модель**.
- [Hinson & Wilson (2004), §33–36, Table 1](https://doi.org/10.1029/2003JE002129), [полный первичный текст NOAA](https://www.gfdl.noaa.gov/bibliography/related_files/hinson0401.pdf#page=7): Mie расчёт для компактных сфер водяного льда, единственный радиус 4 мкм, T=180 K. Замороженные показатели, как в Q119; теперь также включены опубликованные асимметрии IR. Их модель игнорировала IR scattering в 11.6–20 мкм, хотя таблица содержит коэффициенты; здесь включение этого scattering **отдельная условная проверка**, не воспроизведение Hinson MGCM.
- [Q119](../Q-119/README.md) / [Q15](../Q-15/clouds/README.md) содержат фактические границы MCS (233 профиля в одном окне, τ extinction 11.9 мкм 0.003–0.1172) и CRISM/Phoenix оценки нескольких радиусов. Эти наблюдения не подтверждают столбы τSW 19–2223. Размер частиц Q107 был иной (радиус следования), перенос 4 мкм **одна открытая optical hypothesis**, а не измеренный/самосогласованный спектр микрофизики.

| Band μm | Qext | ω | g |
|---|---:|---:|---:|
| .1–5 | 2.5 | .98 | .8 |
| 5–11.6 | 1.313 | .484 | .809 |
| 11.6–20 | 1.691 | .516 | .619 |
| 20–100 | .372 | .437 | .337 |

Фактический слой содержит I=W−V−L, kg/m²; без жидких облаков. При компактных независимых сферах ρ=917 kg/m³, r=4 μm, τext=3 I Qext/(4ρr). Нет коррекции I ради прохождения нового gate, нет подбора радиуса по требуемому потоку. Большая оптическая толщина может математически возникать в разреженном количестве частиц по длинному пути; она **не доказывает** независимость scattering для всех масс и геометрий. Коагуляция, выпадение, неоднородная облачная доля, поляризация, 3D, кривизна у горизонта, температурная зависимость и фазовый переход к жидким облакам не калиброваны.

## 2. Собственный консервативный решатель, не повтор Q119

### SW

Delta-преобразование с f=g²: τ′=τ(1−ωf), ω′=ω(1−f)/(1−ωf), g′=g/(1+g). Независимые проверки подтверждают τ′(1−ω′)=τ(1−ω), τ′(1−ω′g′)=τ(1−ωg). D и U — положительные диффузные потоки вниз/вверх, x — вниз от верхней границы в преобразованных optical depth. J — эффективный прямой поток, включая узкий delta-пик, **не** измеренный collimated radiance.

Для SW a=√3[1−ω′(1+g′)/2], b=√3ω′(1−g′)/2, β=(1−√3g′μ)/2 — доля первичного рассеянного источника вверх; остаток вниз. Получаем

```
D' = -a D + b U + ω′(1-β)J/μ
U' = -b D + a U - ω′β J/μ
J' = -J/μ
```

Разбиение на 2ⁿ одинаковых малых слоёв выбирается только для устойчивого численного вычисления, не меняет облачные массы. Точное матричное expm при норме коэффициентов × глубина ≤0.125, затем складывание одинаковых слоёв (adding/doubling). Для диффузного отражения/пропускания R,T и direct unit-source sᵤ,s_d при direct attenuation d, используем

```
x = (s_d + R s_u d)/(1-R²)
R₂ = R + T²R/(1-R²),     T₂ = T²/(1-R²)
s_u₂ = s_u + T(R x+s_u d), s_d₂ = T x+s_d d, d₂=d²
```

У толстого слоя **не** вычисляется растущая экспонента сквозь весь слой; независимая закрытая форма сверяет R,T каждого slab. Для k=√((a−b)(a+b)), R=b tanh(kτ′)/(k+a tanh), T=k sech(kτ′)/(k+a tanh), при k→0 точно R=bτ′/(1+aτ′), T=1/(1+aτ′). Никакого cap τ≤.3, даже τ=100000 проходит математические контроли; численный guard для конечного slant>10¹², отрицательных/неопределённых параметров и отрицательного источника. Применимость настоящей plane-parallel атмосферы при μ≈0 не гарантируется. Если S=0, весь SW нулевой.

Интерфейсные и поверхностные отражения добавляются до замыкания потоков (Ламбертов альбедо). Диффузные R,T и source сохраняют passivity. Поглощение из разницы total upward/downward fluxes по граням. Для совместимости с Q101/Q114 после облачного scattering сохранён **условный** сухой SW split 8% ненаблюдаемого атмосферного фона от не поглощённого облаком поверхностного absorbed flux, 92% поверхность; не новая эмпирическая газовая/пылевая поглощательная модель.

### LW

Используется фактический Q89 rank-k gas absorption + исходная сетка Planck-band Q119: дополняем native прозрачные полосы и полностью прозрачный residual. В IR cloud extinction Qext, scattering Qext ω, scattering moment Qext ωg усредняются по wavenumber overlap внутри band. CO₂ absorption добавляется **к optical thickness**; combined ω = τcloud,scat / τtotal, g = момент cloud scattering / τcloud,scat; delta-трансформация всей смешанной оптики сохраняет absorption. Отсутствие cloud/скрытое чисто-оптическое сравнение не меняет влажную термодинамику. При нулевом облаке чистый absorption предел исходного спектра и эмиссия совпадают с Q114.

Для LW применяем те же положительные diffuse коэффициенты, но сохраняем унаследованный Q89/Q101 effective diffusivity 1/μ_d=1.66 (не утверждаем, что это точная Toon hemispheric closure 2.0). Локальное LTE на T слоя: E=1−R−T, emission в каждое полупространство E B(T); при изотермическом равновесии с одинаковым B по граням net heating=0. Поверхность emissivity=.96 и отражение LW=.04 остались прежними. Вариант lw_abs сохраняет тот же τabs без scattering для прямого сравнения с Q119; новый both включает полный заданный IR scattering, а не только absorption. Это **сравнение приближений**, не проверка истинной эмиссионной климатологии.

## 3. Реальные конечные состояния; не произвольное создание облаков

Все 87 положительных записей Q119 (Q101/Q107/Q108 initial/final) + 28 из Q114 cold_seed initial/final = **115 архивных положительных записей**, включая повторные открывающие состояния. Диапазон τSW 19.0005–2223.0044. Старый guard отклонял все. Толстый SW выполняется без радиационной подмены массы; у всех 115 также проходит inherited Q119/Q89 trace W/D≤1%, численный T/P optical table. Прохождение интерполяции не эквивалентно физической валидации плотного газа/водяных линий. Q108 не хранит finite thermal surface state, поэтому они участвуют только в SW и проверке domain, **не создаём для них новый грунт**.

Для остальных 16 thick cases выбираем детерминированно min/max τ из каждого Q101/Q107-thick/Q107-low-P/Q114 семейства среди daylight/night, без повторного отбора одной и той же исходной строки внутри семейства. Q114 сохранил движущийся q8, инвентарь и реальный грунт; также шесть тонких actual Q119 с τ≈0.15, итого 22 сравнения. Все состояния берём непосредственно из архивов, без изменения q/s/I/T; солнечная геометрия Q83 текущего условия архива (30 s midpoint открывающего/конечного времени) либо исходная Q119. Фактический Q108 common moving moist hydrostatic phase closure переносит рассчитанные heat fluxes в H+KE, грунт Q45. Никаких внешних mass/momentum flows в данном изолированном heat interval; сдвиг интерфейса расписывается как Pi Δh при неизменной массе. Одна 30s и повтор двух 15s steps, оба используют тот же источник/оптику с переоценкой фазы. Нельзя считать это полными Q114 20-минутными траекториями.

| Группа (16 thick cases, 8 night/8 day) | ΔsurfaceHeat vs clear W/m² | ΔASR | ΔOLR |
|---|---:|---:|---:|
| night | +68.13…85.85 |0 | −185.13…−65.93 |
| day | −273.62…−229.85 | −97.78…−97.35 | −185.11…−92.93 |

В thick day фактический net surface heat меняет знак относительно прозрачного контрольного расчёта (не отражает наблюдаемую марсианскую погоду). Радиационная top/ground реакция различна. Например Q101 cell 284 at 3600s, τ127.005, incoming458.71 W/m²: surfaceHeat +179.16→−57.99, OLR снижается на 92.93 W/m². При условном low-P cell242 opening τ55.404, surfaceHeat +122.92→−150.70. В Q114 moving cell284 at 1200s, τ629.92, surfaceHeat +157.14→−72.71; finite water remains in same layer, thermal source phase can sublime or deposit ice.

Тонкие 6: новое both даёт night ΔsurfaceHeat +3.59…4.78 W/m², day +.094…3.69 W/m². У Q119 day знак был отрицательным. На одинаковом opening thin state новый both отличается от Q119 в ASR до 2.8892 W/m², OLR −1.23…−2.067 W/m², surfaceHeat +.81…4.187 W/m². Это чувствительность к выбранной SW closure и дополнительной IR scattering, **не доказательство**, какая модель облаков точнее. Clear и реальный zero-water Q114/Q95 сохраняются. Результаты всех 4 режимов (clear, sw_only, lw_abs, both) и всех интерфейсных потоков записаны полностью.

## 4. Независимая проверка и запуск

`verify.py`: независимо интегрирует direct source через Green function — в каждой оптической точке рассчитывает escape в две стороны при многократных отражениях двух surrounding sublayers, quadrature до transformed direct slant=80 (хвост ≤e^-80). Отдельно аналитический semi-infinite reflectance и exponent форма diffuse R/T; шесть одновременных boundary equations вместо model adding; SciPy gas interpolation и отдельное усреднение primary IR bands. 40 предзаданных случаев (включая τ=0, 10^-10, 2223 и 100000, ω=0/1), 90 random heldouts, проверка splitting invariance, LTE isothermal и delta invariants. Архивные SW all 115, полный 22×4 spectral boundary solve, независимый finite mass/H+KE/terrain ledger, unchanged momentum, исходные bytes и source hashes. Actual Q114 dry-heat zero-water source на полном mesh + 9 independently chosen cells: фазовое/грунтовое равенство точно, integrated dry OLR разница 3.64e−12 J/m². Дополнительный actual Q114 cold_surface cell85, 17s, новый μ/альбедo; независимая энергия 2.06e−8 J/m².

**1355 assertions**, прямой Green quadrature max 2.23e−12 долей потока, split 1.71e−13 W/m², независимый архивный SW 2.22e−12 W/m², LW U/D ≤9.11e−15 W/m² на группу, finite dry/water exactly, energy ≤6.62e−8 J/m², relative small Q89 opacity absolute diff 5.87e−8 at large depth. All 22 deterministic compressed NPZ <111kB.

```bash
cd docs/research/Q-125
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B model.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B verify.py
```

**GO:** conditional optically thick positive multiple scattering transport for frozen primary ice particle proxy, finite actual atmospheric/ground state coupling, consistent clear/absorbing/conservative limits and analytic two-stream validation. **NO-GO:** measured dense/optically thick Mars cloud physics, future temperature/size cloud scattering distribution, multi-angle accuracy, gas/water/dust spectral calibration, cloud coverage, full coupled forecasts or IX. Large conditional radiation changes identify important missing microphysics; next needed finite particle number/size distribution and validated multidirectional radiation on plausible cloud masses, then full dynamic coupled experiments with strict matching physical assumptions rather than forcing opacity to produce desired planet.
