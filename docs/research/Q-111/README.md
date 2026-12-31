# Q-111 — почему после численного исправления Q105 не сходятся полярные наблюдения

**GO: количественная диагностика несовместимости при текущих состояниях Q105, конечные matched-window sensitivity tests. NO-GO: физически подтверждённая сезонная модель современного Марса и применение в IX.** Q105 впервые завершил три года, 4122 accepted substeps без retries, 170455 finite phase events без значимых отрицательных полных ΔS. Но это не решило массы полярных отложений CO₂ и высокий северный near-surface NC enrichment. Здесь не обучаем коэффициенты на наблюдениях, не перезапускаем ещё 13 минут базовый трёхлетний сезон, не подгоняем историю и не добавляем газ/лёд. 

## Наблюдательная постановка

Использованы точные ранее извлечённые первичные ориентиры, сохранённые в [Q70](../Q-70/observations.json) и [Q81](../Q-81/observations.json), а также raw Viking (PDS, Q10/carbon/vl_avep.dat). Числа не digitized из неразрешённых карт. Разные Mars years, приборы, latitude/time footprint, виды газа и модели инверсии не являются одним совместным измерением:

- [Kelly et al. 2006 §32–33 Fig.4a](https://doi.org/10.1029/2006JE002678): GRS северная масса 3.48±.17×10¹⁵ kg при Ls337.5°, южные 6.1±.25 и 5.8±.30×10¹⁵ kg при Ls142.5° за разные годы. [Litvak et al. 2007 HEND](https://doi.org/10.1029/2006JE002832): южный максимум около 6.6±.6×10¹⁵ kg при 160°; другая реконструкция. [Prettyman et al. 2009](https://doi.org/10.1029/2008JE003275): нейтронное насыщение и footprint, толстый южный лёд и оценка poleward60° ограничивают сравнение. Не объединяем как независимый единый точный threshold.
- [Viking 1/2 daily average PDS](https://pds.nasa.gov/ds-view/pds/viewProfile.jsp?dsid=VL1%2FVL2-M-MET-4-DAILY-AVG-PRESSURE-V1.0): year2, BB, 0≤flag15≤.001, ≥3 samples / 10° Ls bin; местный pressure, не глобальная масса. Нормируем отдельно на mean station/year. [Smith et al. 2009 Table 5](https://doi.org/10.1029/2008JE003267): независимая радиогравитационная оценка сезонных гармоник uniform Ls, с prior атмосферной модели и геометрией шапок; сравнение amplitudes, не измерение абсолютной газовой массы.
- [Piqueux et al. 2023 §§2.3,4.1 Fig.4–5](https://doi.org/10.1029/2022JE007332): MCS corrected brightness/kinetic frost-temperature с EMARS pressure, inferred near-surface EF (NC mole fraction /0.043) ≈8.7/8.5/8.3/8.0 у 85/75/65/55°N, Ls215/235/245/265, approximate EF uncertainty order1, north topography may bias high. Два слоя lowerEF8, upperEF.8–1.2, columnEF1–2, nominal ~.8km/<2km — conditional geometric interpretation, не непосредственное измерение thickness или mixed flow. [Sprague et al. 2007](https://doi.org/10.1029/2005JE002597): independent GRS **column argon**, south winter EF≈6, без сопоставимого north. Нельзя считать, что Ar=весь NC, или брать GRS column и MCS surface за строго одновременную одну колонку.
- [Hayne et al. MCS 2012](https://doi.org/10.1029/2011JE004040): CO₂ clouds/snowfall в южной зиме — указание на отсутствующий атмосферный фазовый путь; не готовая скорость осаждения для всех широт. В Q105 phase только в грунте. Унаследованная gray optics/heat source не имеет cloud phase/settling. [Span–Wagner CO₂ sublimation](https://doi.org/10.1063/1.555991), Q70 ideal caloric support 85–200K, unchanged.

Наблюдения — constraints/holdouts, не objective fit. Baseline Q105 archive chronological rows, 1374×18, reassembled by byte SHA and actual Q70 forcing; pressure, stocks, temperatures actual, no reconstruction of unknown spatial detail.

## 1. Связь между массой шапок и давлением — точная книга конечного запаса

Q105 final year pressure global P=g[(total CO₂−areaMean frost)+inert], подтверждено exact ledger. У CO₂ frost и газа одна масса; нельзя уменьшить наземную шапку, сохранив одинаковый total atmospheric weight, если CO₂ не попал в **иной** физически обоснованный reservoir.

Условный контрфакт для каждой наблюдаемой фазы по отдельности: сохранить реальный opposite cap (все четыре фазы opposite cap=0), тот же total CO₂/NC, вернуть excess surface frost в атмосферу (газ либо suspended solid с атмосферным весом). Без потерь/нового льда, не последовательность событий. Тогда ΔP=g ΔM/Area, а P в наблюдательной фазе должен измениться:

| phase / источник | actual Q105 cap 10¹⁵kg | наблюдательный ориентир 10¹⁵kg | min excess 10¹⁵kg | actual P Pa | P if excess transferred Pa |
|---|---:|---:|---:|---:|---:|
| N337.5 GRS |5.338321|3.48±.17|1.688321|612.890|656.276–665.013|
| S142.5 GRS |8.530798|6.1±.25|2.180798|530.851|586.893–599.741|
| S142.5 GRS другой год |8.530798|5.8±.30|2.430798|530.851|593.317–608.736|
| S160 HEND |8.731944|6.6±.6|1.531944|525.682|565.050–595.887|

Даже ближайший reported upper-error cap bound требует +43.386 N/+56.041 S Pa; другие годы/инверсия +62.466/+39.367 Pa. Это не новое давление модели, а закон сохранения на данной фазе. Подповерхностный отдельный CO₂ мог бы не создавать давление, но его запас/путь здесь не подтверждены. Нельзя сравнивать эти глобальные числа непосредственно с Viking local station или выдавать исправление одной фазы за сезонную амплитуду.

Independent raw Viking: VL2 28 bins, observed normalized range28.1639%, actual sampled global28.2475%, RMSE.03633; VL1 17 bins, range19.3970% vs global28.0045%, RMSE.02760. Минимум обоих155°. Сходство одного station range не подтверждает cap masses. Дополнительный uniform-Ls gravity holdout (amplitudes ×10¹⁵ kg):
- N observed [1.534,.486,.192,.086], actual [2.72587,.99861,.24614,.15342];
- S observed [3.058,.917,.125,.018], actual [4.39687,1.38487,.24592,.10563];
- Global CO₂ air observed [1.524,1.420,.067,.0537], actual [1.67127,2.38331,.10275,.25202].
Крупные ошибки не исчезают при правильном одном скалярном показателе. Не переводим local pressure fit в доказательство точной массы.

## 2. Состав и плотность — потребность в другом тепловом/селективном пути

Использованы все actual icy rows (frost>1 kg/m²) в четырёх 10° Ls окнах MCS. Для target mole fraction x=EF×.043 и **фиксированных** lower/upper layer masses Sl,Su, actual total NC It, target lower inert mass вычисляется как Il*=Sl x/[γ−(γ−1)x], Iu*=It−Il*. Это тест геометрической/ресурсной возможности, не назначение состава. Затем R_l*/R_u* из той же Q105 EOS; общая давление boundary Pi требует ρl≥ρu, то есть R_l*T_l≤R_u*T_u. При неизменной общей энтальпии воздуха SlTl+SuTu, максимум стабильного T_l равен (SlTl+SuTu)/(Sl+Su R_l*/R_u*). Условный новый equilibrium frost T_f = Tf(Ps*(1−x)). Если одновременно потребовать T_l=T_f, минимальный total air H, сохраняющий density ordering, отличается от фактического на cp[T_f(Sl+Su R_l*/R_u*)−(SlTl+SuTu)]. Это аналитическое necessary condition **в данной two-isothermal-layer geometry и fixed air H**; не измерение реальной турбулентности, не запрет свободной эволюции, не добавляем тепло.

| latitude/Ls | n icy | actual EF mean (max) | approx obs EF | median extra lower NC kg/m² | median decrement actual lower T to stable limit K | median extra air H if Tl=Tf MJ/m² |
|---|---:|---:|---:|---:|---:|---:|
|85°N /215|33|2.253 (3.111)|8.7|3.978|10.273|1.309|
|75°N /235|32|1.525 (1.550)|8.5|4.967|11.236|2.184|
|65°N /245|31|2.066 (2.116)|8.3|4.440|9.747|1.386|
|55°N /265|32|1.544 (1.585)|8.0|4.493|8.405|.489|

Всего 128 actual rows на целевых фазах. Для всех columnEF уже 1–2; species stock позволяет указанную near-surface composition и conditional height<2km (median~660–677m). Но **ни одна** строка при той же температуре обоих газовых слоёв не stable на approximate target EF; все требуют положительного дополнительного air H в условии Tl=target frost T. Аналогичные exact EF6/9 brackets в bounds.json. Условное перераспределение NC без физического источника градиента или охлаждения lower layer было бы произвольным.

Альтернативное чисто selective removal **только** lower CO₂ with fixed lower NC and upper state (без пополнения массы нижнего слоя): требуемый gas C*=γIl(1−x)/x; разница осаждается на поверхность. На тех же строках медианы требуемого удаления12.847/16.456/15.100/15.909 kg/m², local gas weight loss47.663/61.050/56.022/59.024 Pa, условная latent release scale при соответствующем frost-point7.755/9.920/9.102/9.591 MJ/m². Эта гипотеза **добавляет** наземный лёд при уже чрезмерной шапке; к тому же понижает lower mass, после чего inherited bulk возврат к f=.08 приносит новый газ. Это не проделанная phase projection или рекомендация снять заданную массу. Требуется связанный finite vertical transport, phase energetics и более детальный vertical T/composition profile.

Area-integrated actual Q105 NC column diagnostic N75–90°/Ls270 mean1.61725 (range1.60171–1.63273), S75–90°/Ls90 mean1.85290 (1.80448–1.90105). N совпадает с conditional 1.5±.5; независимый S column Ar≈6 нельзя точно сопоставить всему NC, но масштаб несоответствия остаётся. Нельзя искусственно присвоить разные Ar/NC ratios без отдельного видового запаса и переноса.

## 3. Верхняя атмосферная фаза: незакрытая условная энергетика

Actual 2379 из 24732 upper-base rows colder than CO₂ saturation (9.619% row-count, area-weighted time fraction3.3573%). Для inherited **isothermal** pressure profile p∈[0,Pi], local composition constant, bottom CO₂ partial Pu. Fraction layer pressure domain where Pu(z)>psat(Tu) = max(0,1−psat/Pu). Максимум 77.8782% pressure thickness, не географическая площадь; mass of initially gas CO₂ in that pressure portion ≤.996646×10¹⁵kg global snapshot. 

Два условных saturation targets при **фиксированной** Tu: (a) new upper overburden only remaining gas after solids settled, solve g(C+I)C/(C+γI)=psat; (b) original upper overburden fixed if condensed solid suspended, solve Pi*C/(C+γI)=psat. Максимальные по году mass reduction .982205 / 1.932657×10¹⁵kg; ни один путь не был реально совершён, не предполагаем availability полного охлаждения, kinetics, settling, cloud optical changes или feedback на массу. Peak suspended Ls271.2406 costs/returns latent heat scale of 8.09301 MJ/m² global mean if maintaining same Tu (release must be transported away), max base deficit−8.305K. Эти величины не являются активными конденсатами IX.

| exact source Ls near | settled target 10¹⁵kg | suspended target 10¹⁵kg | latent release suspended MJ/m² global |
|---|---:|---:|---:|
|337.5|.174947|.666144|2.7810|
|142.5|.125242|.334674|1.4082|
|160|.001761|.018354|.0770|
|270|.943221|1.932115|8.0898|
|90|.669202|1.042118|4.4005|

При cap peak times suspended target, даже в таком условном isothermal пределе, существенно меньше minimum surface cap excess в разделе 1 (например .666 vs1.688 N, .335 vs2.181 S); не выдаём новую фазу за автоматическое объяснение excess surface mass. Более того, этот potential снимается с **верхнего газа**, а не переносит существующий лёд с поверхности в облака. Упавший снег ещё может увеличить шапку. Но отсутствующий atmospheric phase крупномасштабен при других фазах, а его finite latent release требует нового совместного энергетического пути. Next physical test: finite upper CO₂ condensation/latent energy with resolved source, pressure including suspended mass and settling to existing ground, no new CO₂.

## 4. Actual Q105 matched-window sensitivity protocol

12 predeclared windows (primary N85/N75/cap-N/cap-S/N-column/S-column; holdouts N65/N55/S75/S65/S55/HEND), nearest **actual** chronological archive row. All 18 cells per window, same mass/forcing, next four actual macro (dt43198.742s = total172794.97s ≈1.95 Martian sols) and same radiation, horizontal/vertical exchange, finite phase/sensible and density contact Q105. Starts on the final-year Q105 saved trajectory; same Q105 exact reconstruction compared to next four archived rows, no third-year baseline rerun. No optimizing or choosing controls using holdout outcomes. 

Controls: Q105 baseline H=.1, latent fraction1, no eddy, bulk6h; Q93 matched eddy-mixing 6h/30d same both hemispheres; bulk disabled; zero and 10× sensible H (diagnostic zero vs larger coefficient, not empirically calibrated); finite latent supply fractions 0 (Q99 original solid donor), .5 and1 (Q105 latent surface donor). For .5, vapor enthalpy hs(Tg)+.5L(Tg); finite affine ground bound and additional 80K lower gas sensible-energy bound enforced before trial endpoint, no extrapolation. Pure-solid λ0 uses Q99 kernel unchanged. Fraction just splits packet enthalpy between ground and incoming gas internal energy (not measured latent supply mechanism). λ1 reference bitwise parity. Half-dt control same solar and duration; no-contact case **diagnostic only unstable allowed**, no physical GO. 

The complete actual results and final independent QA follow in the generated report. 

### Final actual result

120 cases: 108 contact-preserving numerical passes + 12 explicitly unstable-allowed diagnostic runs, 528 accepted macro/substeps (half-dt contributes extra substeps), zero retries, CPU98.185s. Independent reconstruction of the actual Q105 baseline 48 macro transitions: max ground U deviation3.577e−7 J/m², gas species2.825e−13 kg/m², Tg difference1.422e−13 K, frost4.548e−13 kg/m². Four-step baseline comparisons really follow the archive, not manually redrawn. In an initial pre-final fractional-latent variant, using the full-latent thermal cap for λ=.5 exceeded the 80 K gas support in six windows even when shrinking h; corrected by the **finite gas enthalpy path cap** (with unchanged Q105 λ1 bitwise parity). No temperature clamp or final result taken from rejected variant.

End surface EF at four N MCS latitude windows:

| scenario | 85N | 75N | 65N holdout | 55N holdout |
|---|---:|---:|---:|---:|
| baseline |2.025|1.531|2.083|1.551|
| eddy6h |1.494|1.503|1.479|1.370|
| eddy30d |2.000|1.530|2.052|1.542|
| bulkOff |2.278|1.543|2.248|1.567|
| sensibleOff |1.535|1.531|1.459|1.569|
| sensible10x |2.025|1.531|2.083|1.543|
| latentSolid |2.025|1.531|2.083|1.551|
| latentHalf |2.025|1.531|2.083|1.551|
| halfDt |1.892|1.514|2.080|1.549|
| noConvDiagnostic **NOT stable** |2.855|2.041|2.147|1.600|

Primary max target-band endpoint EF2.278 and heldout2.248 (all contact-preserving scenarios). Global maximum pre-contact EF across accepted stage states2.930 primary/2.987 heldout; post-contact2.822/2.816. N85 stage max loss by contact1.352 in baseline and1.499 bulkOff; eddy6h dampens composition contrast before contact. With contact disabled the actual noConv diagnostic at N85/N75 yields end density inversion contrast .00163/.00895, worst other columns .056193; even then four-step EF ≪6. Disabling density contact isn't an allowed physical correction. Half-dt N85 end1.892 vs2.025 means short-horizon component-splitting sensitivity is detectable; no formal convergence claim. Neither 6h mixing nor suppressed bulk nor larger/smaller sensible heat nor intermediate surface latent allocation solves the inversion/NC gradient within these windows.

At cap windows, four-step end Q105 baseline N5.355231, S8.560276, South HEND8.713978 ×10¹⁵kg. Relative to same short-duration baseline:
- N cap contact-preserving Δ range [−.001843,+.003643]×10¹⁵kg, maximum lower mass effect −.001843 (eddy6h), corresponding pressure +.0474 Pa. Needed phase correction at reference Ls337.5 has scale≥1.688321×10¹⁵kg, not an extrapolation of our four-step delta.
- S cap Δ range [−.000526,+.003900]×10¹⁵kg, maximum reduction −.000526 (bulkOff); min reference-scale excess2.180798×10¹⁵kg.
- HEND window Δ range [−.003077,+.030517]×10¹⁵kg, pure-solid and half-latent actually increase cap +.030517/+ .027409, global pressure −.7842/−.7044 Pa. Min HEND reference excess1.531944×10¹⁵kg. The short test does not rule out cumulative multi-season feedback, but supplies no justified parameter change to fix both mass and enrichment.

Independent qa.py: **3116 checks**, full state reconstruction over all windows; C and NC residual over entire four macro sequence≤1.570e−13/5.490e−15 kg/m², E≤1.720e−8 J/m², net surface phase mass ledger≤4.752e−13 kg/m² (no hidden phase source), ground energy≤3.577e−7 J/m². Actual contact-preserving endpoint density max5.640e−16; stage phase/contact/separate sensible S minima−4.191e−9/−2.329e−10/0 J/(m² K), within roundoff tolerance. Independent scalar Brent checks on 128 withheld actual upper supersaturation rows: 256 roots vs model endpoint masses≤2.402e−12 kg/m². Additional independent bracketing of target NC and density-neutral heat transfer confirms equations; λ1 matches Q105 for all 12 perturbed actual starting windows. Independent archive checksum verification every array; no validation of atmosphere outside support. "train" field in results means primary grouped diagnosis only, no fitting.

## Reproducibility

From repo root:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python docs/research/Q-111/model.py
    python docs/research/Q-111/bounds.py
    python docs/research/Q-111/qa.py

Window archive 12 NPZ (max <80 kB each), arrays SHA in manifest.json; upper-bound archive independently checks scalar roots and byte SHA in bounds.json. Each window's states = 5 endpoints with U[18], A[18,2,3], frost[18], Tg[18], same initial actual archive row; stage scalar arrays ordered net,dE,dC,dI,phaseSMin,contactSMin,heatSMin,adjustCells,densityPreMax; stage band arrays ordered maximum pre/post EF, max contact EF drop, net phase dm, gross latent ground term. The pressure-bound and cap claims use the Q105 archive, not adjusted states. results.json records actual full experiment controls, duration, and outcomes. sources.json contains exact upstream code/source hashes. Nothing in Q111 alters IX, a canonical parameter, or a climate history. 

**Next scientifically material test:** build finite atmospheric CO₂ ice as a separate stock in upper layers, with pressure and latent bookkeeping, finite heat transport (no fixed-T condensation projection), and justified downward settling to existing ground. Refine the vertical profile rather than arbitrarily impose the compositional gradient or heat source. Then test against independent cap mass and gravity harmonics plus MCS inferred near-surface and column data. Surface caps, NC separation and pressure amplitude cannot be independently tuned within one fixed inventory. Q105 numerical GO retained; Q111 physical validation/IX NO-GO.
