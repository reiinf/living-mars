# Q-147 — теплообмен до плотностной нейтральности в допустимой материальной области

**Research only.** Q141 продемонстрировал ошибку старого Q123: для heat-only contact требовалось достижение equal T, несмотря на то, что разные R*n/m дают нейтральность раньше. Q147 сохраняет весь Q123, Q135/Q129, Q117 без изменений. Вводится узкий fallback только для не принятого Q123 с точно опознанным `equal-temperature contact unsupported`. Все legacy successful paths остаются побитово прежними, остальные причины ошибок не переопределяются; если новый тепловой путь не проходит, исходный state сохранён, попытка fail closed. Ни капля льда не удаляется, ни одной новой энергии не вводится, численные tolerances прежние.

## Физический оператор

В каждом слое установлены фиксированные c_CO₂, i_noncondensable, f_suspended; фиксированы веса, Ps, Pi. Пусть Q≥0 — строго внутренний heat from lower to upper, H_l'=H_l−Q, H_u'=H_u+Q. Термодинамическое H(T)=cp_g m_g(T−Tref)+f[cp_g(T−Tref)−L(T)] с теми же Q117 EOS/domain (80–400K dry, 85–200K solid), latent relation Q70. Целевой контраст ненормированный D=R*n_l*T_l/(g*m_l)−R*n_u*T_u/(g*m_u). Для пригодной тепловой ветви T_l>T_u и r_l≤r_u, r_j=R*n_j/m_j. Определяем Qmax как минимум двух точных запасов H до материальных границ T_l'=max(T_u,T_min_l) и T_u'=min(T_l,T_max_u). Если на Qmax T_l'<T_u', уменьшаем Qmax до первого равенства температур; если равенство вне support, оставляем допустимую границу. Qmax nudged by one ULP inward before decode; это не расширяет support. При D(Qmax)>0 нет допустимой нейтрали, fail closed. При D(Qmax)≤0 solve first neutral root Q*∈[0,Qmax], не fixed mixing target.

**Доказательство на всём непрерывном пути:** C_j=dH_j/dT>0. Для Q70 используем L'(T)=R*T/TT*f''(1−T/TT), f''(u)=a*u^-0.1−b*u^0.9, a,b>0. f'' строго убывает с u; при положительном f'' произведение T*f'' возрастает с T, при отрицательном L'≤0. Значит cp_solid=cp−L' имеет нижнюю границу при T=200K (301.887..J/(kg K) >0); газовый cp=735. Внутренние температуры монотонны: dT_l/dQ=−1/C_l, dT_u/dQ=1/C_u. Следовательно dD/dQ=−r_l/(g C_l)−r_u/(g C_u)<0, ровно один первый root. При T_l(Q*)≥T_u(Q*) температура не пересеклась ни в какой предыдущей точке, dS/dQ=1/T_u−1/T_l≥0 (не sampled-only). Pressure/mixing entropy constants из-за fixed stocks/weights. Физические energy partitions E_l=H_l−Pi*z, E_u=H_u+Pi*z; Pi неизменно, W=Pi*(z'−z) перераспределяет энергию, а не внешний источник. Сохраняются каждый species per layer, ground U/M, полный H, physical E, pressure, entropy; те же guard tolerances (mass/E Q117, Q123 D≤2e−13, S≥−1e−7, work≤2e−6). Мы не выдаём мгновенную density adjustment за measured convection rate.

## Контроли

Все пять фактических rejected Q141 inputs из `Q-141/blocker.npz` поданы в неподменённый Q123 и в repaired contact. Полные 18-band Q135 strict steps с тем же точным last accepted initial state, same forcing idx299 и h каждого прежнего rejected trial тоже пройдены, без новых источников.

| h(s) | Q neutral J/m² | ΔS J/(m² K) | old full step | repaired full step |
|---:|---:|---:|---|---|
|1200|192.95131287|.0023574922| reject|pass|
|600|96.92543398|.0011684885|reject|pass|
|300|48.57326553|.0005816016|reject|pass|
|150|24.31181805|.0002901042|reject|pass|
|75|12.15968350|.0001448477|reject|pass|

All 157 Q123 archived successful endpoints exact byte parity (90 no-op stable,43 heat,6 packet,18 dry Q105 exact). All 24 disjoint actual Q105 heldout starts and 264 initial/feedback-contact pairs from Q123 also exact. Hot-solid 300K/150K original unsupported example still fails unchanged. Separate counterexample lower warm 201K/upper T=200K/upper trace ice exact from Q141: no warming headroom, correct fail closed, not silently convert trace to gas. `controls.npz/json` saves all actual repaired contacts and full corrected step stages; independent audit of exact original source, exact old rejection and new accepted replay.

## Непрерывное продолжение реального сезонного пути

Не перепускаем ensemble или Q105 по новому начальному состоянию. Source exact last Q141 accepted checkpoint `north-sol05.npz` SHA из Q141 index; t=419988.6812227074s (4.7309211701 SOL от Ls337.607089), global step354, forcing idx299, remaining macro11998.742358078605s. Остальная система Q135/129, phase/settle, horizontal, radiation, vertical limiter сохранены. Strict=True, max1200s, min retry60s. План 10 дополнительных SOL; каждый 1 relative SOL checkpoint, но немедленная честная остановка при новом препятствии.

Первые **1.0270345638 additional SOL /79 accepted microsteps** до t511163.9252227074s (total 5.75795573395 SOL, step433), один полный относительный sol и частичный второй. 10 actual bounded heat corrections (Q192.633..222.328 J/m², суммарный unweighted local ΔS+.02466899). 14 rejected trial attempts, не вставленные в последовательность. Достигнут последний завершённый macro Ls340.545634; последующий forcing Ls340.811388.

| accepted checkpoint | global P Pa | north ground cap 10¹⁵kg | suspended CO₂ kg |
|---|---:|---:|---:|
|Q141 source|611.926416735|5.375832393|1.43588965e10|
| +1sol|611.782106988|5.381448080|8.66602087e9|
| last +1.027SOL |611.778626102|5.381583535|1.06276530e10 |

Последние same Q105 macro comparison corrected/old P611.83583921/611.90791578Pa, cap5.37935714/5.37655234e15kg. Оставшийся cap discrepancy vs N337.5 GRS3.48±.17e15kg (Q111) не исправлен этой тепловой ветвью; сравнение иной Ls не calibration residual. Final 85N near-surface/column effective NC EF1.53920/1.52185, не подтверждение MCS N75/Ls235 EF8.5. Отдельная airborne mass на порядки меньше surface cap excess. Annual local Viking pressure amplitude из этих коротких global windows недоказуема. Ни 5, ни 10 дополнительных SOL не достигнуты.

## Следующий реально воспроизведённый blocker не относится к Q123

В t511163.9252227074 Q117 sensible phase step P2 band2=65°S. Half step h75/2=37.5s, K=.1 W/(m² K). T_air lower199.999950598K, ground203.459793814K, air upper199.525596974K. Lower ice3.586134709e−57 kg/m², upper6.48445156e−54. Это tiny positive **finite** stocks, не искусственно обнулённые. Sensible implicit heat into ground Q=K*dt*(Tair(Q)−Tg(Q)). Требуется negative Q (warm bare ground -> lower air). Допустимый fixed-phase bracket [−.3938151014,0]J/m²; остаток f=Q−Kdt(Tair−Tground) на концах +12.58041034/+12.97441206, поэтому root вне поддерживаемой material branch. Не помогает уменьшение h1200→600→300→150→75s на том же input. При Qboundary=−.3938151014 Tair=200K, ΔS+.00003348384, C/NC/E exactly zero, но finite implicit root не решён. Никакого продолжения приближением на границе.

`blocker.py` повторяет все 5 последних rejected trials ровно с actual same checkpoint и архивирует все sensible calls + exact failing band & supported-boundary state (диагностический). Дополнительная диагностическая same-H phase conversion lower solid→gas, с явной массой 3.58613e−57 и ledger — не accepted operation, не удаление trace. P_CO₂486Pa << p_sat200155031Pa; allgas T199.999950598K (tiny latent change under floating precision), ensuing original sensible Q−12.96826682 leads T200.001577396K with ΔS+.00110237. Это свидетельство возможной coupled phase/heat route, **не доказательство finite-time physically justified path**. Нужна следующая работа над phase/sensible transition with explicit donor stock, affinity, rate, latent and heat implicit coupling across EOS support; никакой arbitrary clipping, instant evaporation as a fudge or permission to ignore tiny positive CO₂. Q147 эту ветвь не добавляет.

## Independent QA и воспроизводимость

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B controls.py
python -B continue.py 10
python -B blocker.py
python -B audit.py
```
Запуск в чистой копии Q147 без generated outputs; при running checkpoint восстанавливается exact prior state, calendar, cumulative energy and step counter. Source hash manifest и per-chunk hashes проверяются. Full accepted states/stats per step, selected actual trace replay (first/every24/final), all actual 10 repaired heat contact states. Rejected traces separate. Каждая NPZ <800KB. Independent audit reconstructs pressure integral/physical energies and entropy, entire 79 accepted states C/NC max5.969e−13kg/m², cumulative E3.152e−8J/m², no positive endpoint density (max0); minimum weighted transport S7.901e−6, phase S3.714e−5, contact S0. 3424 independent checks, 6 full sampled stage replays,216 sampled packets,31 proof intervals, all 10 actual new contacts + 5 Q141 roots with independent scalar root difference≤6.286e−10J/m²; per-contact energy partition≤7.124e−10J/m², total E≤9.314e−10, entropy agreement≤8.150e−10. Exact old parity all above, subsequent 5 exact failed P2 replays independent. Current repair no universal annual guarantee. **NO-GO IX**. 
