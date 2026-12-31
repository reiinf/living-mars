# Q135 — энтропийно ограниченный конечный вертикальный пакет для Q129

**LM-03 research-only.** [Q129](../Q-129/README.md) связал фактические сезонные H/V/radiation Q105, атмосферный CO₂-лёд Q117, полный фазовый баланс и контакт Q123. Но actual N337.5 остановился после 525 s: старый Q105 prescribed bulk к фиксированной доле .08 вызвал отрицательную энтропию даже при совместном энергетическом балансе. Здесь меняется только его вертикальный оператор, **не горизонтальный перенос, not the phase, radiation, convection or world simulation**. Проверка не ослаблена, никаких новых запасов, дополнительного источника тепла, работы или скорости переноса. Исследовательский шаг между ограниченными сезонными окнами и будущей физически определённой вертикалью; IX 0.9.22 не тронута.

## 1. Воспроизведение точного блокера Q129

Из Q129 `north337.npz`, исходное actual Q105/year3 состояние Ls337.6070886878 (18 зон, фактическое solar), первый и последний accepted checkpoint t=525 s. `reproduce.py` вызывает неизменённый Q129 `step(...,strict=True)`, сверяет **точный текст** ранее сохранённой ошибки:

| Источник | Old h s | Отказ |
|---|---:|---|
| Q129 исходное состояние t0 | 1200 | V2 weighted transport entropy decreases −3.52293053359e−6 J/(m² K) |
| Q129 последний accepted t525 | 75 | V2 weighted transport entropy decreases −1.10536764651e−7 J/(m² K) |

Это не ухудшение cloud opacity или Q123, а конкретный prescribed bulk. Во втором исходном состоянии старый V1 несёт вниз в 85°N `.001131672306147 kg/m²`. Новый exact opening full-column directional entropy derivative `dS/dλ=−2.55307681909e−5 J/(m² K)` отрицателен (λ=1 — весь пакет), поэтому этот перенос блокируется **до изменения массы**. Затем новый V2 того же полного фактического исправленного шага запрашивает `.001136669672975`, opening derivative −2.79871912394e−5; также ноль переносится. Это не «прикрыть» отрицательный старый путь последующим положительным контактным S. Фактический новый шаг t525, h75 проходит, минимальный weighted transport S +2.63975e−7; h600 +2.09107e−6; h1200 +4.13540e−6, D≈1.21e−16. `reproduce.npz` содержит именно предыдущий вход, старые диагностические стадии (не принятые состояния) и новые полные стадии. Первый h1200 из t0 также реально запущен. При каждом воспроизведении strict guards Q129 неизменны.

## 2. Предельное физическое разрешение переноса, не новый заданный итог

Фактические Q105 `.08`, 6 h bulk relaxation и no-eddy режим сохранены **исключительно как верхняя граница предполагаемого потока**. Это прежняя условная pressure-coordinate prescription, не измеренная скорость. `d=(.08(m_l+m_u)-m_l)*(1-exp(-h/21600))` kg/m² — прежний signed запрос. Донор однозначен, `m=c+i+f` включает массу частиц. `P=|d|A_d/m_d` — полный пакет CO₂ газа, NC, льда, H; ни одна часть не добывается дополнительно. Вектор `A' = A + λ Δ`, где Δ_donor=−P и Δ_receiver=+P, `0≤λ≤1`. Если исходный directional dS/dλ отрицателен, λ=0 и exact no-op. Если весь путь сертифицирован — λ=1, возвращается **побитовый** прежний Q129 full packet (dry ветвь Q105), иначе только разрешённый непрерывный префикс до первого недоказанного/неподдерживаемого интервала. Не разрешается перепрыгнуть энтропийную яму, сменить знак потока, позже компенсировать её необъявленным теплом. Это conservative admissibility limiter на уже заданный конечный перенос, **не новое физическое уравнение для mass flux** и не калибровка турбулентности.

### Полное H, pV, гидростатическая работа и гравитационный член

Сохранены Q117 EOS и фазовые границы: T dry 80..400 K, со льдом 85..200 K, `hg=cp(T−TR)`, `hs=hg−L`. Донорский пакет несёт газовую H=`(c_p+i_p)hg(T_d)`, sensible твёрдой части=`f_p hg(T_d)`, latent=`−f_p L(T_d)`. Общая пакетная H — их сумма. Явно на каждом переносе `pV_packet=R(c_p+γi_p) T_d`, т.е. газовый pV без фиктивного объёма твёрдого вещества; internal_packet=H_packet−pV_packet. Не теряем скрытую теплоту при переносе частиц, нет второго «оплаченного» источника H. Inert/solid/gas перенос проверены отдельно, а не только суммарный C.

Общая граница меняет давление в отличие от fixed-weight Q123:

```
  Ps=g(m_l+m_u) = const,  Pi=g m_u,
  z_i=R n_l T_l/(g m_l) ln(Ps/Pi),  n=c+γ i
  E_l=H_l−Pi*z_i, E_u=H_u+Pi*z_i
  Δ(Pi*z_i)=mean(Pi)*Δz_i + mean(z_i)*ΔPi
  ΔPi=−g*d*λ  (d>0 значит вниз)
  ΔE_(l,u)=ΔH_(l,u) ∓ [work + massPhi]
```

Таким образом massPhi — same-interface `g*mean(z_i)` times **actual signed packet mass**, а pV/work и масса входят точно один раз в физический E. Изменение pressure coordinate не рассматривается как дополнительный источник энергии. Работу пересчитываем из двух гидростатических состояний, включая уменьшение/рост Pi; энтальпия, pressure и масса не назначаются независимо. Это гидростатическая условная колонка Q105/Q117, **не resolved kinetic energy/convection**, нет вертикальной траектории. Не приписываем packet pV абсолютной температуре другой фазы или создаваемой механической работе.

### Сертификат полной энтропии на непрерывном пути

Вся формула S от Q117, с теми же `cp=735`, γ, `Ssolid=cp ln T−R ln p_sat(T)−L(T)/T`; unchanged ground. Для материала `c,i,f,H` и `n=c+γi` разбиваем

```
  S = F + Πs
  F= Σ_j [ cp(c+i) ln T − R(c ln(c/n)+γ i ln(γi/n)) + f Ssolid(T) ]
  Πs= −R Σ_j n_j L_j,  L_j = <ln p>_(mass, layer)
```

`L_l=∫_0^1 ln(Pi+(Ps−Pi)y)dy`, `L_u=ln Pi−1`. Положительные heat capacities (Q123, solid min301.887..), и идеальная gas mixing concavity дают `F''≤0` на affine packet path (temperature implicit H with components). Не утверждаем **вогнутость всей S** при изменении Pi. Thermal derivative `(dH−Σ h_i dm_i)/T`, химический gas mixing входит отдельно; solid sensible и latent закон согласованы с H. T донора постоянна при пропорциональном отборе его массы/H, T получателя монотонна между исходной и донорской при положительных heat capacities; ни одна стадия не может пройти через неподдерживаемый temperature branch, если проверены концы этого разрешённого monotone path. Если solid переносится в открывающийся горячий recipient (>200 K), этот вертикальный limited packet блокируется, без молчаливой экстраполяции: Q129 warm complete-sublimation bridge остаётся отдельной **горизонтальной** фазовой операцией с own entropy audit. В принятых сезонных окнах этой дополнительной вертикальной ветви не понадобилось.

Ключевое сокращение pressure term точное: `σ=n_d/m_d` постоянное для pure donor; `κ=n_r−σ m_r` постоянная аномалия recipient. Часть `σ Σ m_j L_j = (σ/g)∫_0^Ps ln p dp` не меняется при перераспределении границы. Поэтому

```
  Πs' = −R κ L_r'(Pi) Pi'
  L_l'(Pi)= ∫_0^1 (1−y)/(Pi+(Ps−Pi)y)dy
          = [Ps ln(Ps/Pi)−(Ps−Pi)]/(Ps−Pi)^2
  L_u'(Pi)=1/Pi
```

Обе `L_r''<0` (производная интеграла с квадратом в знаменателе), следовательно `Πs'` монотонна на данном пути, знак монотонности определяется κ. Для любого поддерживаемого `[a,b]` гарантированная аналитическая нижняя граница `S' ≥ F'(b)+min(Πs'(a),Πs'(b))`. Если она ≥0 в численной оценке — все точки от a до b допустимы, а не просто конец легко оказался положительным. Если нет — рекурсивно делим слева направо, принимаем только доказанный непрерывный префикс; finite cap 18 уровней / 256 evaluations, unresolved interval не принимаем. Никакого weakening entropy tolerance: numeric direct material S guard остаётся прежний ≥−1e−7 J/(m² K), теперь per band (old Q129 transport guard был global weighted; в Q135 он также неизменён). Доказательная граница не использует допуск `−1e−7`, а требует неотрицательного знака; почти нулевые значения на машинном округлении отмечены как **не физический вывод о знаке**. Отсутствие numerically significant entropy loss ещё не достаточное условие реальной динамики. При неудовлетворении массы/E/геометрии fail closed.

Нетривиальные **частичные** переносы: actual ранее сохранённый Q129 state N270 row12, 75°N, старый finite 43200s bulk request +1.116647772, разрешён только +.977492768 kg/m² (`λ=.875381470`, шесть сертифицированных intervals), ΔS+.003434231. Actual S90 row37, 75°S, +.926533646→+.587598007 (`λ=.634189606`, восемь intervals), ΔS+.000572352. Это isolated larger-request контролы из существующих колонок, не новые исходные планетарные запасы и не применённый 12h timestep эволюции. `packet-controls.py` добавляет ещё 25 независимых actual archived packet запросов разных времени/широт/длительностей (фиксированный RNG), включая нулевые/полные блоки; независимая конечная разность entropy derivative. Предложенная coarse pressure partition может быть физически невыполнимой, тогда не создаём внешний привод, чтобы всё равно достичь .08.

## 3. Связанный фактический solver

Используется реальный вызов `Q129.step` с заменой ровно его `vertical` функции на новый консервативный оператор (в рамках изолированной копии модуля, после вызова восстановлена исходная ссылка; исходный Q129 file неизменён). Всё остальное (Q105 H+actual solar/gray transparent cloud, Q117 tau600/r32µm finite phase/settle, Q123 contact, Q129 warm receiver phase, strict guards, календарь и finite halving) вызывается без переписывания. Как прежде, 18 actual latitude bands, full-sol 88775.244 s, исходные intervals 43198.742358078605 s. Q129 прозрачные cloud particles, без измеренной оптики и particle velocity field. Все считанные состоявшиеся процессы материальной фазы/контакта/переноса имеют свои finite S ledger; external radiation не проверяется как isolated matter entropy. Расчёт Q135 меняет только допустимое количество старого вертикального пакета, **не меняет его энтальпию, фазовый закон, направление, dt guard или события**. Это не новое назначение pressure fraction или внешней энергии.

N337 coarse и fine реальные полные солы и old failure proof; N270 matched предыдущего Q129 (1200/600), S90, краткие ранее не использованные в Q129 начальные Ls235 N75, Ls110 S65 и S142 архивный cap test. Если не пройден guard, сохраняется только accepted prefix, rejected states не вставляются в последовательность. Каждый микрошага сохраняет все состояния, actual seasonal forcing index, все вертикальные raw before/after, все packet mass/H/pV/pressure/entropy, intervals доказательства для каждого принятого λ; full traces на первом/последнем/каждом32-м. Микрошаги без warm bridging и фаза Q129 не реконструировались придуманных зависимостей. Для large vertical archive использован lossless split by disjoint consecutive steps, max 800KB. 

## 4. Численный итог actual окон, без подстановки желаемого результата

8 конфигураций, 5 полных mean solar sol и три 7200s окна, **536 принято, ноль retries**. Ни один исходный Q129 state/результат не переписан. Из общего числа реальных вертикальных band transfers 19 296: 110 zero request, 12 282 full exact Q129, 4 partial, 6900 blocked opening entropy (указание включает почти нейтральные машинно-малые производные), 0 domain/fail. Контроль с крупными actual donor requests выше показывает meaningful finite partial, а четыре очень малые partial в actual шагах не трактуются как измеренная физическая интенсивность (например N270fine step127/V2/75°N, λ=.752216339, d=.01720994→.01294560kg/m², opening dS/dλ≈9.07e−19; численно нулевой entropy path).

| Actual Ls/source | h cap(s) | steps / sec | global P end Pa | ground cap N/S (10¹⁵kg) | airborne CO₂ ice kg | local lower/column EF (effective NC proxy) |
|---|---:|---|---:|---|---:|---|
| N337 Ls337.6071 |1200|74 / 88775.244|612.587955|5.350089/0|2.046987e10|1.611570/1.550545|
| N337 fine |600|148 / 88775.244|612.587559|5.350105/0|1.951999e10|1.625332/1.550575|
| N270 Ls269.9836 |1200|74 / 88775.244|678.537937|2.783704/0|1.241455e11|1.714288/1.665201|
| N270 fine |600|148 / 88775.244|678.534224|2.783848/0|1.155521e11|1.734071/1.665302|
| S90 Ls90.0550 |1200|74 / 88775.244|627.453670|0/4.771603|8.894027e10|1.983271/1.909899|
| N235 heldout Ls234.8500 |1200|6 /7200|683.910745|.931930/1.642696|3.976939e11|1.565668/1.492110|
| S110 heldout Ls109.9971 |1200|6 /7200|582.775773|0/6.510204|8.464699e11|2.016306/1.874797|
| S142 Ls142.3860 |1200|6 /7200|530.916113|0/8.528277|1.812690e11|2.252600/2.162338|

**Ключевой причинный результат:** Q129 stopped at525 s N337.5; с точно тем же initial, calendar, фазой, солнечной радиацией, облачной прозрачностью и нетронутым Q123 получены полные солы coarse+fine. Предложенная/принятая/блокированная gross planet-area weighted mass (kg/m²) N337 `.1416231/.0688689/.0727542`, fine `.1394585/.0727813/.0666772`; no negative local S except rounding ≤3.5e−10 across cases; integrated weighted vertical S gain `.00154148/.00151240 J/(m² K)`. Full N337 min weighted transport stage S **+4.10950e−6**, fine +2.08513e−6 (в отличие от exact rejected old negative). D final отрицательна −1.46e−10/−7.08e−11, не искусственно выравниваем уже stable. Ls polar winter case 85°N blocked not just one trial; many conditional old requested packets inadmissible. Не утверждаем теперь, что old equilibrium fraction обязательно существует в природе или сохраняется под влиянием limiter. Пакеты, которые нарушали бы энтропию, не передаются — bulk relaxation в целом может остановиться до своего условного .08 target. Для физического прогноза нужна работа/механизм/скорость, которой в closed model нет, не дополнительное тепло «потому что solver требует».

Шаговая чувствительность N337 pressure difference coarse/fine −.00039590Pa, ground N cap +1.54062e10kg, final airborne cloud −9.49885e8 kg (−4.640%). N270 dt halving change cloud −6.93%, pressure −.0037134 Pa. Это ограниченные matched solves, не формальная сходимость. **Matched Q129 comparison:** при N270 coarse Q135 P+8.896e−5Pa, cap−3.462e9kg, cloud−.281%; fine P+5.777e−5Pa, cap−2.248e9kg, cloud−1.379%; S90 P−.008580Pa, S cap+3.33893e11kg, cloud −22.139%; S142 P+3.674e−5Pa, S cap−1.430e9kg, cloud−1.000%. Само admissibility условие сильно меняет часть облачных состояний (особенно S90), не только конечную плотность. Нет произвольной стабилизации, даже partial packet имеет полный физический ledger и отклонённую невнесённую массу. В N235/S110 heldout истинные same archive rows, ранее не стартовые окна Q129; новые ресурсы отсутствуют. Все northern paired observation diagnostic клетки остаются 0.

### Наблюдательные остатки — остаётся физический NO-GO

[Q111](../Q-111/README.md) ранее извлечённые наблюдения и разные footprint. Kelly et al. 2006 §32–33 Fig.4a [GRS](https://doi.org/10.1029/2006JE002678): N337.5 max3.48±.17×10¹⁵kg. Q135 N337 actual вход6.12847765e2 Pa, ground N cap около5.34e15 и после сола 5.350089e15 (fine5.350105e15); excess ≥1.70e15 даже близкий observed upper bound. S142.5 GRS6.1±.25 (другой год5.8±.30), Q135 short S142 8.528277e15, не исправление. Атмосферный suspended CO₂ в этих окнах 10¹⁰–10¹¹kg end, на порядки меньше cap excess. Лёд из атмосферы при оседании способен **прибавлять** ground cap, а не произвольно уменьшать его. Нельзя принять global pressure на этом коротком опыте за годовую observed amplitude. [Piqueux et al. 2023](https://doi.org/10.1029/2022JE007332) MCS near-surface NC enrichment inferred, N75/Ls235≈8.5; actual heldout near-source 75°N Q135 lower EF1.565668 end; paired northern constraints (lower6–9, column1–2, height<2000m) не выполнены ни на одной конечной northern icy клетке. [Sprague et al. 2007](https://doi.org/10.1029/2005JE002597) southern winter column Ar proxy≈6; Q135 S90 85°S NC column proxy1.909899, не эквивалентная измеренная смесь/footprint. [Viking 1/2 daily average PDS](https://pds.nasa.gov/ds-view/pds/viewProfile.jsp?dsid=VL1%2FVL2-M-MET-4-DAILY-AVG-PRESSURE-V1.0) локальное station давление, not global loaded pressure. Не сравниваем разнородные наблюдения как одну calibration target, не подгоняли числа и не добавляли новые процессы. **Годичная интеграция не запускалась**, исправление прежнего препятствия на нескольких actual полных солах не доказывает устойчивость во всём году или physical viability. Нужна термодинамически/механически обоснованная динамика вертикальных потоков и разрешённые слои CO₂, cloud opacity и source coupling, прежде чем annual validation. IX полностью неизменна.

## 5. Воспроизведение

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B reproduce.py # exact rejected Q129 trials, corrected restart
python -B packet-controls.py # actual finite partial and heldouts
python -B run.py      # все 8 actual cases; named cases optional
python -B verify.py   # raw, independent pressure/entropy derivative and continuous certificates
```

Суммарный CPU измеренный по семи из восьми расчётов 236.98 s; CPU N270fine **не записан** (первый архивный size assertion после успешной записи всех actual состояний/packet arrays оказался >800k). `recover-archive.py` — точное спасение уже сохранённой полной траектории, не часть обычного запуска. Она подтверждает все h равны first proposed (=нет retries) и losslessly splits полные raw records на 5 disjoint частей, проверяет побайтовое равенство массивов до удаления большой копии. `run.py` теперь автоматически компактует аналогичный результат до утверждения предела. Никаких пропущенных физических стадий или «досчитанного» отчёта, только сохранённый результат. Не выводим недостающий CPU из времени другого случая. Независимый verifier читает оба archive формата (старый один файл / split by step); проверяет SHA256 и каждый actual state, все band packet и proof interval, source hashes; 106 зависимостей без добавления внешних данных. Raw files <800KB; результат не требует публикации одного большого бинарника. В проверке P/T/H восстанавливаются независимым pressure integral (квадратура на выбранных стадиях), entropic certificate independently differentiates full pressure integrals including both dn and dPi, no reuse of Q135's anomaly reduction; exact old full packet parity, blocked identity, physical H/pV/pressure work and signed mass phi, direct step replay. `verification.json` точные метрики: 365 574 независимых проверки, 536 состояний accepted step, 19 296 vertical band packet строк, 12 312 сертифицированных непрерывных интервалов, 30 полных sampled stage replays, 27 archived packet controls, 106 source hashes. Независимый C/NC residual ≤2.502e−12 kg/m², cumulative energy≤4.491e−8 J/m², atmospheric solid≤5.706e−18 kg/m², signed pressure-ground weight≤1.767e−13 Pa, post density≤1.918e−14. Packet physical E≤3.726e−9 J/m², H decomposition≤1.588e−9, independently computed pV/interface work residual≤1.790e−8, mass potential≤1.336e−12. Независимый нижний bound согласуется с сохранённым ≤1.744e−14 J/(m² K); near-zero negative roundoff max7.238e−16, не физический отрицательный путь. Максимальный independently reconstructed local vertical S loss3.492e−10 J/(m² K) (roundoff below original guard); transport/phase/contact accepted guards: zero violations. Все 8 cases включены в аудит, архивный split прочитан/склеен losslessly.

**GO**: ограниченный conservative entropy-certified vertical packet limiter на actual Q129 seasonal-window research solver; old N337 failure eliminated locally + two full N337 sols, paired N270, S90 and heldouts. **NO-GO**: перенос в IX, annual simulation validation/real polar weather, физический закон скорости и pressure fraction, радиационная оптика CO₂, механический vertical dynamics. Все численные допускаемые пути условны, ни один из этих шагов не вводит новых реальных запасов.
