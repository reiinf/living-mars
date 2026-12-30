# Q-99 — конечный массо-тепловой путь CO₂ с ограничением энтропии

**GO: ограниченная физико-математическая проверка конечных донорских путей в фактической двухслойной Q93 колонке. NO-GO: измеренная кинетика сублимации/осаждения, разрешённая влажная конвекция, атмосферная конденсация и IX.**

Q93 показал, что entropy-safe газовый контакт сохраняет C/E/S, но унаследованная Q81 фаза грунта при фиксированном энергетическом пакете hg(Tair) в обе стороны нарушает полную энтропию столба+грунта даже на правильном направлении насыщения. В actual Q93 сезонах 4948/10064/8443 значимых отрицательных фазовых событий; в независимом контрпримере сублимация при Tground147.319K и Tair159.552K переносит энергетический пакет от более холодного грунта с энтальпией более тёплого воздуха, сохраняя первый закон, но ΔS полного учёта−.16771735 J/m²K. Изменяем именно finite phase path и sensible coupling, не подгоняем EF и не добавляем неограниченный источник тепла.

## Постановка и источники

Неизменные Q70/Q75/Q81/Q87/Q93 finite gas C/NC/ground-frost запас, Q11 forcing/MOLA, условные широтные горизонтальные bulk/tracer, двухслойная pressure-coordinate EOS. [Span–Wagner sublimation pressure eq.3.12](https://doi.org/10.1063/1.555991), Q70 наследует идеальный газ и cp=735 J/(kg K), L=R_c T² dlnpsat/dT, hg=cp(T−150), hs=hg−L, cp_s=cp−L'; допустимый frost 85–200 K. На 1001 точке cp_s=301.887…1810.982 J/(kg K)>0 в пределах условной модели. Q93 вывел S_s=cp ln(T/1K)−Rc ln(psat(T)/1Pa)−L/T; химическая совместимость при T и p_sat, dS_s/dT=(cp−L')/T. Не смешиваем с иной энтальпийной константой.

Условный профиль Q81 изотермический в каждом слое (а не сухая/влажная адиабата). Реальная поверхность Ps=G(σl+σu), Pi=Gσu, Pc=Ps Cl/(Cl+γIl). Q70/Q81 sensible coefficient H=.1 W/(m² K) — прежний экспериментальный вход, не универсальная измеренная conductance. [Piqueux et al., 2023](https://doi.org/10.1029/2022JE007332) near-ground EF и независимый [Sprague et al., 2007](https://doi.org/10.1029/2005JE002597) Ar column не synchronous/same species; Q81/Q93 уже показывают несогласование северного приземного EF при подавлении неблагоприятного скачка. Здесь не подгоняем массу или фазу под эти источники.

## Конечный путь с донорской энтальпией

Пусть x — приращение CO₂ frost (kg/m²), положительное при конденсации. После одного замороженного donor path
\[
 m'=m+x,\quad C_l'=C_l-x,\quad U'=U+xh_d,\quad H_l'=H_l-xh_d.
\]
Верхний слой, нижний NC неизменны. Энергия ground U и full column H в Q81 совместно включают внутреннюю/гравитационную энергию isothermal pressure intervals; нельзя дополнительно считать gz. При **конденсации** h_d=hg(Tair_initial); прежняя Q93 линия с фиксированным air T, latent release в грунте. При **сублимации** h_d=hs(Tground_initial); грунт теряет массу с её собственной энтальпией, Tg неизменна на этом конкретном donor path (не imposed thermostat), газ получает низкую совместимую энтальпию и Tair снижается. Это выбор конечного консервативного пути между резервуарами, не микроскопическая модель энергии молекулы в межфазном слое: реальная фаза требует sensible heat/latent energy и возможной межфазной передачи; здесь разделены mass packet и отдельный energy packet. Никакого скрытого тепла, rescale, неограниченной подпитки, подстановки равных температур.

Начальный знак mass direction только к насыщению у поверхности: r=ln(Pc/p_sat(Tg)); положительный — конденсация, отрицательный при наличии m — сублимация. Target condensation берём из точного предыдущего нелинейного корня **только** на condensation line с hg(Tair), target sublimation из аналитического положительного корня Pc=psat(Tg) при фиксированном Tg, с ограничением конечным frost и finite lower gas support. Не перескакиваем насыщение. Если температура газа упирается в нижнюю границу80 K, уменьшаем только допустимую массу donor path, не temperature clamp; exact-zero c и frost остаются отдельно диагностируемой крайне ненасыщенной клеткой при блокированном переносе. Входы float, включая целочисленный frost, чтобы не было тихого усечения прежнего Q81 target.

### Энтропия и эффективная химическая аффинность полной колонки

Нижний σ=C+I, n=C+γI, xc=C/n, верхний вес Pi фиксирован при этой локальной фазе. Точная S_l условного идеального газа:
\[
 S_l=c_p σ\ln T_a-R_c[nL_p+C\ln x_c+γI\ln x_i],
 \quad L_p=\int_0^1\ln(P_i+Gσy)dy
       ={P_s\ln P_s-P_i\ln P_i\over P_s-P_i}-1.
\]
Logs имеют фиксированные 1K,1Pa references, x ln x=0 at zero. При фиксированных H_l и I,
\[
 {\partial S_l\over\partial C}\Big|_H=-{\mu_{\rm eff}\over T_a},\quad
 {\mu_{\rm eff}\over T_a}={h_g(T_a)\over T_a}-c_p\ln T_a
 +R_c[\ln x_c+L_p+(n/σ)(\ln P_s-L_p)].
\]
Выражение в квадратных скобках равно ln Pc +(1−n/σ)(L_p−ln Ps). Поэтому эффективная аффинность целого гидростатического mass interval отличается от поверхностной химической при конечном NC: локальная поверхность и модельная колонка не одно и то же. Для solid+ground Sg=Csoil ln Tg+m s_s(Tg), U=Csoil(Tg−TR)+m hs(Tg), ∂Sg/∂U=1/Tg, ∂Sg/∂m|U=s_s−h_s/Tg=−μs/Tg. Тогда **на данном действительном donor path**, где hd фиксировано в течение finite шага:
\[
 {d(S_l+S_g)\over dx}=h_d(1/T_g-1/T_a)+\mu_{\rm eff}/T_a-\mu_s/T_g.
\]
Это не равняется одному ln(Pc/psat), кроме специальных пределов. В направлении сублимации ориентированный derivative есть минус этот dS/dx; для c=0 предел ln xc→−∞ обрабатывается аналитически. Не вращаем mass direction против насыщения даже если другой путь больше S; при wrong initial affinity явно zero transfer/blocked.

**Почему можно ограничивать путь первым нулём аффинности.** По fixed donor affine path ground D²S=−(hd−hs)^2/[Tg²(Csoil+m cp_s)]≤0. Газовый thermal cp σ ln(T) — вогнутая perspective, mixing term−Rc(C ln xc+γI ln xi) также вогнутый. Для давления n=σ+(γ−1)I,
\[
 (nL_p)''=\int_0^1{Gy\over P_i+Gσy}\left[2-{nGy\over P_i+Gσy}\right]dy>0
\]
при n/σ≤γ<2 и положительном верхнем весе. Поэтому полное S вдоль fixed donor path вогнуто в admitted domain, oriented derivative не возрастает. Если target saturation/exhaustion имеет nonnegative derivative, весь разрешённый finite path допустим. Если derivative меняет знак, bisection ищет первый affinity-zero (36 bounded iterations), выбирает не прошедшую максимум сторону. При adverse initial derivative оставляем unsaturated состояние явно. Фактический EOS, E/C, диапазоны и конечный ΔS≥−1e−7 J/m²K проверяются отдельно. Физической скорости из выбора максимального допустимого finite step не выводим; это **bounded entropy-admissible approach**, не measured kinetic rate. Некоторое нарушение насыщения при конечной температурной/энтропийной допустимости здесь ожидаемо; не маскируем его отсечкой массы или фиксированным p.

### Отдельная конечная sensible передача

Q93 прежний .1*(Ta−Tg) был частью явной радиационной стадии; в Q99 радиация вычисляется с H=0 (все настоящие ASR/OLR/α остаются), после радиации выполняется один (не каждый phase/contact repeat) конечный закрытый sensible step. При неизменных C/I/m и U+H, Q=KΔt[Ta(H−Q)−Tg(U+Q,m)] положительный в грунт. Нелинейный implicit scalar iteration на фактической ground caloric curve, gas capacity cpσ, конечный диапазон T, residual≤2e−6 J/m², hot→cold, без перехода температурного равенства. Не навязываем Tg или Ta; если support не позволяет конечный root, fail-closed/adaptive dt. Обе массы фиксированы, ΔS теплообмена ∫dQ(1/Tg−1/Ta) неотрицательно при данном пути, проверяем actual state difference. Предшествующая Q93 entropy-safe gas adjustment сохраняется exact. Сезонный порядок Q93 half transport/phase/contact → radiation → finite sensible → phase/contact → half transport/phase/contact; локальные внутренние итерации сохраняют C/E, не stepwise повторяют sensible с тем же dt. Actual phase audit Q93 независимо вычисляет пред/post gas+ground S. Условную interface+ground S также записываем, но это не полная фаза у поверхности.

## Проверки kernel

### Четыре независимых Q93 контрпримера

Точный original A,U,M,Csoil из Q93 verification.json, три perturb ΔU−500/+500/+1500 как root-qa, дополнительный independent scalar Brent pre-ground и pressure numerical quadrature. Старый Q93/Q81 phase везде сублимирует и уменьшает **полный** S; новый путь (без добавления sensible heat в эту изолированную phase проверку):
| ΔU J/m² | old ΔS J/m²K | new dm kg/m² | new ΔS J/m²K | residual abs ln(Pc/psat) |
|---:|---:|---:|---:|---:|
|−500|−.16687351|−.212527869|+34.35689290|.00522304|
|0|−.16771735|−.212528058|+34.35689308|.00527632|
|+500|−.16855365|−.212528248|+34.35689327|.00532961|
|+1500|−.17020362|−.212528628|+34.35689365|.00543617|

Все четыре bounded interior, derivative zero, independent central FD at endpoint≤9.32e−5 J/(kg K), аналитический остаток≤2.09e−8; E±7.45e−9 J/m², C≤2.85e−14 kg/m². Грунт остаётся исходной T147.319 K (его собственная hs packet), lower gas остывает до147.28367 K, потому дальнейшая сублимация уже не entropy-favourable при этом пути; residual не выдан за точное насыщение. Отдельная sensible стадия с dt1000s на original state переносит конечное 1211.592 J/m² из более тёплого газа в грунт, ΔS+.62777 J/m²K. 

### Actual heldout Q93 и независимые оракулы

256 фактических клеток финального no-eddy Q93 archive (точные 6 SHA) с независимым случайным perturb U±100kJ/m². 68 фазовых кандидатов, 44 конечных движения, 24 wrong-affinity blocked, 14 interior-limited, 38 frost-bearing residual, max log residual .00717918. Фактические независимые pressure/solid/ground entropy интегралы в verify.py дают min ΔS0, sum+79.84532476, никаких negative full S событий; E≤4.937e−8 J/m², масса≤1.137e−13, ground root≤2.385e−7 J/m². Upper stock/H и lower NC bitwise. Независимые central FD actual affine paths: initial analytic affinity max diff1.5872e−4, endpoint1.1273e−4 J/(kg K), one-sided FD с finite slope больше (не ошибка знака). 
Finite sensible на всех этих 256 actual heldout при Q70 macro dt: массы bitwise, independent min ΔS+4.191e−8 J/m²K, max E9.881e−8 J/m², heat root residual5.107e−10 J/m². 

Boundary: точный c=0, NC2, frost .1 kg/m²/Tg148K, Ta180K — конечное исчерпание frost, ΔS110.3075 J/m²K; c=0 при Ta80K — explicit temp-limit zero transfer, zeroPc frost count1, finite JSON residual over positive Pc only. Bare warm210K c=0 exact unchanged. Frost1e−6 kg exhausted without rescale ΔS.0009937; integer bare m=0, cold135K/air180K actual condensation15.25252008kg/m² на saturation (без прежнего integer truncation), ΔS3391.7510. No phase case stable; equal T sensible bitwise; pure CO₂ (lower NC0), unsupported frost84K и γ≥2 fail-closed. 

## Независимый root QA действительного kernel

Отдельный root-qa.py повторил фазовый отрицательный Q93 state с новыми perturb −1700/−50/+725/+2400 J/m²: старый full ΔS−.1648…−.17166, новый +34.356892…+34.356894 J/m²K; E±7.45e−9 J/m², C≤2.85e−14 kg/m². Повторено на окончательном diagnostic-only источнике (точные SHA root-qa.json), не только на первоначальном source. Вариант pre-diagnostic сохраняется как archived source/hash первого отказа; ни одна physics equation при добавлении диагностического снимка не изменилась. 

## Actual no-eddy: вычислимый частичный сезон, затем строгий отказ

Действительный Q99 run на том же Q93 no-eddy 18×1374×3, Q11 forcing, κbulk=1e7, κtracer=1e6, vertical bulk6h, f=.08 и исходных конечных C/NC. Вместо прежнего phase operator применены именно finite donor path + finite sensible, прежний Q93 entropy-safe gas-contact. **Полный сезон не завершён, не сравниваем его капы/EF с полным Q93.** Первая попытка на исходном финальном ядре fail-closed year1 Ls37.6769, lower C minimum8.88499kg/m². Вторая попытка с diagnostic-only snapshot точно воспроизвела тот же отказ (CPU186.77/168.72s). Сохранили 535 actual завершённых macro rows, Ls251.31738→37.45123 (календарный шов пройден естественно; ~39% первого года), последний accepted state внутри не завершённого macro Ls37.67693. 
- 586 accepted substeps, 547 retries; при остающемся 15071.414s достигаем порога внешнего адаптивного fail h<.01s (следующий rejected half .00718661s). C+frost residual3.610e−12 kg/m², NC1.164e−13, perstep E3.874e−8 J/m², accumulated relative E1.240e−15. 
- Accepted contact19350 row-events (7950 heat-only), no full S losses, min−2.329e−10 J/m²K. Actual phase audit13837 finite events, missing0, tiny79 отдельно, **0** negative full S (min−1.630e−9 roundoff); proxy same-interface+ground отрицателен11057 раз (min−10.522 J/m²K) — ещё раз показывает, что не тот S применённый отдельно может давать неверный знак. Донорский full guard min−9.314e−10, no negative losses. Sensible actual ΔS≥0, max implicit heat residual1.164e−7 J/m². Phase candidates21705, moves13910, affinity blocked1604, interior limited8601, temp limited9858, unsaturated frost10205, frost exhausted1 (счётчики накладываются, не доли планеты); max log residual5.13477. Коррекции не сохраняют точную фазовую комплементарность, это явная цена строгой finite affinity path.
- Точная причина final fail: на **65°N**, последний actual accepted Tg199.99999991994 K, нижний газ149.157749410 K, frost226.828277624 kg/m², Pc912.8910377 Pa против psat155031.30455 Pa, ln ratio−5.134765812. Независимая ориентированная sublimation affinity на pure solid donor path лишь+2.667e−8 J/(kg K) (исчерпано преимущество дальнейшего переноса), нулевой материальный move в повторном локальном тесте. Верхний/нижний газ и энергия сохранены. До U при 200 K у ground только .09248304 J/m². Реальный rejected trial (после частичного фазового изменения frost226.828277599) требует U−71085405.067151815 J/m², тогда как max supported U200−71085405.082823649, т.е. превышает поддерживаемую энтальпию на **.015671834 J/m²**. Даже шаг <.02s достигает границы. Это не сбой Newton, а конечный поддержанный домен и недостаточный физический фазово-тепловой путь: остаётся большой frost при почти 200 K, давление намного ниже насыщения. Не удаляем остаток, не экстраполируем frost curve выше 200 K, не превращаем превышение в фиктивный подвод тепла или температурный clamp. **Fail-closed подтверждён.**

`failure-state.json` сохраняет полный последний принятый state U,A,m,T,Csoil, actual forcing, веса, время, accepted stats и точную причину. `failure-series-manifest.json` + three NPZ <800KB каждый содержат все 535 завершённых macro rows, lossless chunks, исходная хронология (не сортировка Ls). Независимый `failure-qa.py/json` reconstruct actual stocks: C3.529e−12 kg/m²/NC1.047e−13, Ps exact, partial≤2.274e−13 Pa, height≤3.411e−13 m, direct density d≤1.988e−13, ноль inversion выше допуска. Chronological adjacent E max1.554e−8 J/m², cumulative−7.234e−8, frost log residual min−5.12995. Последний accepted row и rejected support независимо повторены root-failure-qa.py/json: room .09248304, rejected excess .015671834 J/m², Pc912.891 vs psat200155031.306 Pa. Это доказательство ограниченного интеграционного результата и препятствия, **не завершённая сезонная модель**.

## Separate local next-path test: фазовая энергия от конечного грунта

Не изменяя Q99 seasonal source, проверяем дополнительный конкретный finite pathway: solid donor h_s(Tg0) плюс latent heat L(Tg0) **явно из конечного грунта**, то есть outgoing vapor packet hd=h_s(Tg0)+L(Tg0)=hg(Tg0), не hg(Tair). Масса и энергия так же affine conserved; дополнительное изъятие latent a*L (a=−dm) из грунта не создаётся, gas получает packet. Это другой физически мотивированный условный путь (весь latent supply от поверхности), не доказано, что реальный поток именно такой; фиксируем исходные Tg/hd и применяем то же направленное достижение насыщения с entropy affinity, finite stock/domain. `latent-path.py/json` использует отдельный scalar Brent root и независимую pressure entropy quadrature, не вызывает этот путь в actual Q99 run.

На точном last accepted **65°N blocker**: начальная ориентированная affinity+1004.985 J/(kg K), конечная сублимация94.131003 kg/m² (entropy-limited root), finite latent55.50646 MJ/m² из грунта, ground T падает до154.06046 K, air T190.94192 K, residual ln(Pc/psat)−.14074818, frost132.697275 kg/m², ΔS полного учёта+49989.209 J/m²K, C/E residual0. Не выйти за 200 K на этом отдельном пути возможно, но мгновенная крупная масса — не реальная скорость и не proof продолжения climate.

На четырёх старых Q93 negative states (ΔU−500/0/+500/+1500) этот alternate отводит finite latent56.806/57.257/57.707/58.608 kJ/m², сублимирует .09424929/.09499675/.09574421/.09723912 kg/m², достигает saturation |ln ratio|≤8e−15, ΔS+0.271395/+0.274002/+0.276616/+0.281865 J/m²K вместо прежних отрицательных; E≤1.491e−8, C≤2.85e−14. Не выбираем произвольно между путями по нужному EF. Следующий исследовательский вопрос: конечная physically justified межфазная энергия/latent heat и sensible transport, какая из сред поставляет тепло, какие скорости/поверхности ограничивают, действительно ли joint path устойчив в полном сезоне. Нельзя считать, что Q99 already resolved это: seasonal pure solid donor path **остановился** на границе поддержки. 

## Воспроизводимость / архив

Из корня репозитория (Python/NumPy/SciPy/Node, фактические Q70/75/81/87/93):
```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python docs/research/Q-99/verify.py
python docs/research/Q-99/model.py
python docs/research/Q-99/pack_partial.py
python docs/research/Q-99/pack_partial.py --verify
python docs/research/Q-99/failure-qa.py
python docs/research/Q-99/latent-path.py
(cd docs/research/Q-99 && python root-qa.py && python root-failure-qa.py)
```
`sources.json` точные SHA final model/phase/dependencies; `results.json` actual fail-closed; pre-diagnostic model/phase/results preserved as exact original numerical variant, diagnostic source differs only logging accepted state/failure. To reproduce old variant use matching phase-pre-diagnostic as phase.py in separate copy, not replace frozen files. `failure-series-manifest.json` confirms lossless SHA raw arrays. Archive columns same Q93 state schema (18 bands each of lowerC/NC,upperC/NC,frost,Tg,Tl,Tu,Ps,Pc,Pu,EFlower,EFupper,EFcolumn,depression,interface height,lower/upper frost deficit, global OLR/ASR), only chronological completed rows, no annual cap summary. 
**Conclusion:** four inherited entropy counterexamples are repaired on proposed finite donor paths and actual partial integration has zero accepted full phase S violations, but pure donor plus finite .1 sensible exchange cannot reach a complete seasonal trajectory within supported frost domain. Local latent-ground path is a concrete next candidate, not an already completed season. Upper atmospheric frost/cloud path still absent. Research only; IX unchanged.

Final independent root-latent-qa.py/json reconstructed the alternate blocker endpoint by direct pressure quadrature, ΔS49989.20897944 J/m²K, finite latent55.50645765 MJ/m², Tsoil154.06046/Tair190.94192 K, C/E residual exactly0. This verifies the separate local experiment, not its integration into a seasonal model.
