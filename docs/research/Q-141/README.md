# Q-141 — непрерывный сезонный путь CO₂ (research only)

**Не IX, не наблюдательный fit, не годовой прогноз.** Продолжение Q135: тот же физический оператор Q129 + Q117 atmospheric ice, Q123 конвективный контакт, Q135 entropy-certified vertical packet. Не изменены их формулы, phase bounds, transport dt guards, opacity, динамика или tolerances. Вода, облака H₂O и дождь не моделируются этой веткой. Прозрачная CO₂ cloud — условие старого теста, не подтверждение её радиационного эффекта.

## Эксперимент

- Main `north`: один фактический архивный Q105 state Ls337.6070886878, 18 latitude bands. Дальше только forward integration, **без сброса к Q105**. Непрерывная последовательность (A,U,M) включает газообразный CO₂, noncondensable gas, suspended solid CO₂, атмосферную энтальпию, грунтовую энергию и surface frost. Solar forcing точно из Q105 `SOL[ii]`; одно значение действует по старому macro interval DT=43198.742358078605 s. Переход на следующий индекс только при завершении его интервала; границы SOL88775.244 s создают удобный checkpoint, но не reset.
- Отдельный `wrap`: истинный Q105 state near Ls359.5, 3 SOL target; подтверждает нейтральность перехода числового календаря через Ls360→0. Это независимый старт, не продолжение main или доказательство перехода атмосферного льда через 360°.
- Max substep 1200s (Q135 N337 paired 600s/1200s prior one-sol test). Не ежегодная сходимость. Исходная цель main 30 SOL, execution budget ограничивает реально завершённый префикс. Попытки шага с exception strict=True уменьшаются вдвое до нижней границы60s; если guard не принят, не вносится новый state, сохраняется точный rejected step reason. Не растягивается область 85–200K solid EOS.
- Каждая граница SOL — отдельный immutable NPZ full accepted step states, all per-step scalar ledgers, macro time/index and remaining time, selected complete raw stage traces (first, each24th, final). Для этих traces сохранены все 18×2 vertical packet inputs/outputs, composition/H/pV/pressure/entropy, certified proof bounds. Остальные vertical transfers имеют all-step aggregate counters by mode; отсутствуют утверждения о полном независимом packet proof для неархивированных stages. При таком объёме каждая часть <800KB; JSON index заменяется атомарно, includes exact file hashes. Resume from last checkpoint uses exact prior state, calendar, cumulative budget and macro remainder. Не меняем ни одного файла прежнего Q.
- Q105 old baseline на каждой **той же macro-boundary** считывается из исходного архива (тот же chronological index), только для сравнения P, cap mass, effective noncondensable enrichment/height. Нельзя сравнивать Q105 archive с state в конце SOL на другом времени как paired measurement.

## Проверка

`audit.py` независимый Q135 packet verifier + Q129 full pressure integral; декодирует все состоявшиеся микрошаги из сырой массы и H, проверяет непрерывность и conservation (C incl surface/air frost, NC, energy incl actual radiative external source), гидростатическую массу/давление, отдельные surface/suspended ice ledgers, плотность и прежние entropy guards. Для полного sample trace повторяется actual Q135 step на архивном input, проверяется точное raw совпадение, отдельно восстанавливаются pressure/enthalpy/entropy каждой физически representable stage и все её vertical packet proofs. Сверяет все Q105 exact comparison endpoints; manifest источников прежних модулей/архивов. При failure повторяет rejected trial. Не подгоняет ни одного наблюдаемого числа.

От rebuild:
```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B run.py 30 337.5 north
python -B run.py 3 359.5 wrap
python -B blocker.py
python -B audit.py north
python -B audit.py wrap
python -B summarize.py
```
Первый аргумент — target SOL; при существующем running checkpoint допускается продолжить его без сброса. Для чистого reproduce используйте чистую копию Q source без generated artifacts. Сколько солов реально принято и какие сравнения проверены — `summary.json`/case index, не nominal target.

## Наблюдательные границы

GRS surface seasonal cap mass Kelly et al. 2006 §32–33 Fig.4a [DOI](https://doi.org/10.1029/2006JE002678): N337.5 3.48±.17×10¹⁵kg. Уже архивный старт Q105 превышает этот предел (около5.34e15kg), и Q135 исправление transport не создаёт/уничтожает недостающий углерод. Suspended CO₂ ice **не ground cap**. Если оно оседает, transfer mass into surface pool с отдельным ledger. Сравнение наблюдений по иным Ls после старта нельзя представлять как строгий residual этого конкретного seasonal point. MCS near-surface NC enrichment Piqueux et al. 2023 [DOI](https://doi.org/10.1029/2022JE007332) ≈8.5 near N75/Ls235, не измерение near N337; диагностический paired lower6–9, column1–2, height<2km, not universal target. GRS/Sprague et al. 2007 [DOI](https://doi.org/10.1029/2005JE002597) southern winter column proxy ≈6 — не данное северное окно. Viking 1/2 [PDS](https://pds.nasa.gov/ds-view/pds/viewProfile.jsp?dsid=VL1%2FVL2-M-MET-4-DAILY-AVG-PRESSURE-V1.0) локальное station pressure, не global weighted loaded P; annual amplitude данной короткой траекторией не доказана. Динамика старого Q105 treatment использована как comparator, не ground truth.

**NO-GO физической интеграции и IX.** Само прохождение всех numerical guards не доказывает physical rate при старой .08 target ceiling /6h transport time, оптические свойства CO₂ particles или resolution вертикальных слоёв. Скорость/направление вертикальной динамики, seasonal radiative feedback, atmospheric phase microphysics и distribution noncondensables всё ещё требуют независимого подтверждения. 

## Полученный непрерывный результат и точное место остановки

| Траектория | пройденные SOL | микрошаги | последний завершённый macro Ls | P start→end Pa | N ground cap end 10¹⁵kg | airborne CO₂ ice end kg |
|---|---:|---:|---:|---:|---:|---:|
| north | 4.730921 (четыре полных + частичный пятый) |354|340.013437|612.847765→611.926417|5.3758324|1.43588965e10 |
| wrap |3.000000|224|1.109694|617.413795→618.903080|5.1043417|0 |

На north единственный исходный state Ls337.607089, cap5.33997893e15kg; архив фиксирует состояния через 1,2,3,4 полных SOL и частичный пятый. Ни 5 полный, ни 10 SOL не достигнуты из-за физического guard, а не CPU cutoff. Checkpoint5 точное время419988.6812227074s (4.730921 SOL). Девять одинаковых macro boundaries для old comparison; последняя corrected P611.98018877 vs Q105 612.04840423 Pa; N ground cap5.37373990 vs 5.37108536e15kg. Максимальная paired |delta P|0.06821546Pa, |delta cap N|2.65454e12kg. Near-85N EF lower/column на последней boundary 1.59266/1.52966 vs old1.54165/1.52375; конец accepted prefix1.57548/1.52765; paired observation diagnostic клетки=0. Suspended ice на последней paired macro1.5438271e10kg, максимальный macro checkpoint5.39729e10kg. Суммарное оседание на ground =0.02750605 kg/m² planet area, surface direct deposition0.22083583, верхний net CO₂ solid formation−0.00229523, нижний net0.02990074; это разные физические потоки.

Wrap actual source Ls359.613962, actual macro Ls359.863745→0.113329 без перезапуска, далее до1.109694; 3SOL, 224 accepted, 0 retries. В этой ветке нет airborne ice, поэтому только dry seasonal boundary continuation. Это не продолжение north через 360, не годовой прогноз. 
     
### Новый blocker: допустимая тепловая нейтральность до equal-temperature границы

В точности один и тот же accepted state при t419988.68122, forcing archive index299 Ls340.27965084. Q135/Q129 **C2** (после первого half-phase), band2=65°S. Отклонены h1200/600/300/150/75s; thermal path ошибочно отклоняется Q123 «equal-temperature contact unsupported», large packet путь «unsupported caloric/weight contact path». Положительный инверсионный контраст уменьшается1.3122646791e−4→8.2710792542e−6, но не проходит guard2e−13.

`blocker.py` заново исполняет все пять реальных strict trials; сохраняет вход каждого фактического contact (и ground/column), без подмены solver и без вставки diagnostic states. При h1200 Tl=200.4997642302K, Tu=199.9967022456K, lower ice=0, upper solid=7.742209264e−54kg/m², R*n/m lower190.52298646, upper190.97715418 J/(kg K). Всякий ненулевой обмен complete donor packets приносит solid в слой >200K, даже trace нельзя игнорировать (tested fraction1e−8..1/64). Но **не требуется equal-T**, потому что thermal contrast зависит от различных R*n/m. Допустимая верхняя граница тепла до T_upper=200K Qbound302.359464 J/m² уже охватывает нейтральность: diagnostic zero-contrast at Q192.951313, T_lower200.475563/T_upper199.998807, entropy+0.002357492 J/(m² K), exact zero C/NC/E residual. На всех 5 rejected scales диагностическая density neutrality находится раньше, чем достигнута температурная граница; на h75 Qbound857.375224, neutralQ12.1596835, T200.467528/199.990781, entropy+0.0001448477. Так как обе положительные heat capacities и T_lower остаётся >T_upper на конце, весь pure heat path (dS/dQ=1/T_u-1/T_l>0). Независимый verifier перепроверяет исходные rejected traces, плотность/температуру/энергию/энтропию и поддержку по всему интервалу.

Это **конкретный overly strict algorithmic bracketing Q123, не доказательство отсутствия физически допустимого contact**. Следующий исследовательский блок может искать first density-neutral Q на пересечении thermal support and spontaneous heat transfer bounds, не требуя самой equal-T точки, с сохранением всех ledger guards. Q141 такого изменения не делает и не продолжает solver после rejected state. `blocker.npz/json` неизменяемые rejected traces for future targeted repair.

Final QA: north12688 independent checks (+25 explicit blocker checks, included separate counter), wrap9302. All578 accepted steps independently reconstructed, 38 full stage traces, 1368 sampled vertical packet end states/derivative proofs (368 supported proof intervals). Worst north C/NC1.279e−12kg/m², cumulative E4.287e−8J/m²; accepted post-density max1.229e−14, reconstructed local vertical entropy loss ≤1.165e−10 J/(m² K) (roundoff below unchanged guard). Guard minimum weighted transport S+1.98837e−7, phase S+7.12946e−5, contact S0; all five diagnostic thermal roots independently density-neutral, total E residual ≤9.314e−10J/m², entropy agreement8.149e−10 J/(m² K). None were inserted in the timeline. 
