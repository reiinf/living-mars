# Q-16 — причины сезонного CO₂ избытка: точная география, физический бюджет

Исходный HEAD `154f973ec2ef486b5a55a6ce8b92275fce56d199`, опубликованное Q15 и frozen VIII. **Нет новой климатической ветви и изменений канона.** Независимый аудит оспорил первоначальную гипотезу, что прежде всего недостаточно тепла у полюсов. Сначала сравниваем одинаковые сезонные величины, географию и даты, проверяем бюджет самого Q15, а уже потом возможные механизмы. Ни один новый параметр не выбирается по желаемому уменьшению инея или появлению воды.

## 1. Масса — не подмена сезонного запаса постоянным

`mass.json` exact previous Q15 daily CSV SHA `3487edbb3cb79a45beabb4d70c19ca62adefeb16d7a908dde56989ea361b17a0`. Север max5.1093×10¹⁵ kg при Ls340.25°, юг8.6998×10¹⁵ при149.18°. Годовой минимум обеих шапок **0**, а minimum individual 5° belt также 0. То есть вычитание остаточной шапки ничего не исправляет; в настоящем Марсе остаточная южная CO₂ залежь существует, но HEND seasonal signal относится к изменению относительно летнего фона. Мы не придумываем неучтённый запас, чтобы согласовать измерения. Максимум двух шапок не совпадает с максимумом их годовой суммарной амплитуды: min total cap1.82282×10¹⁵ kg, max8.69979; net atmospheric winter swing6.87697×10¹⁵ kg, соответствующий глобальным 7.032303→5.265086 mbar dry. Это объясняет часть различий между проверками pressure/cap; rounding CSV mass ledger <1e−6 mbar. Точная масса из воспроизведённого solver сохраняется гораздо точнее.

Primary [Litvak et al. 2007 HEND](https://doi.org/10.1029/2006JE002832) explicitly S50–90, separately S60–90; [Kelly et al. 2006 GRS](https://doi.org/10.1029/2006JE002678) northern total ~3.5×10¹⁵, exact cumulative northern latitude cutoff unclear, 5° bands for mass not the 7.5° plotted density rings. Поэтому корректируем прежнее приближение всей полусферы где указана реальная маска, не подбираем широту после результата. Пример:

| Сезонная масса, 10¹⁵ kg | Источник и маска | Q15 в наиболее близкие сутки к наблюдению | Δ |
|---|---:|---:|---:|
| HEND S50–90 at Ls160° | 6.6±.6 | 8.640 @160.10 | +2.040 |
| HEND S60–90 at Ls166° | 6.1±.6 | 6.889 @165.98 | +.789 |
| NS S60–90 at Ls165° (secondary within Litvak comparison) | 5.4 | 6.880 @164.90 | +1.480 |
| GRS S40–90 at Ls142.5° (secondary within Litvak comparison) | 6.1 | 8.634 @142.61 | +2.534 |

S50–90 peak model8.661 instead of full S8.700, S60–90 peak6.906, but selecting ≥60 to compare with ≥50 target6.6 falsely improves comparator. HEND S50–60 regional mean peak 164–171 kg/m² (~10–12% measurement uncertainty), model289.47 @Ls140.61; at 70–80 roughly844 vs750; at 80–90 pole core ~974 vs1000–1120, nominally not excess and within broad uncertainty. At S50 at Ls160, model poleward60 contains6.8134, fringe50–60 contains1.8265×10¹⁵ kg. Observed S50 and S60 maxima differ in dates/footprints, their subtraction is only approximate evidence of smaller fringe, not an exact same-day mass measurement. Thus strongest verified relative discrepancy at equatorward/mid belts, not exclusively pole tip.

Neither pressure nor gravity outcome authorizes uniform cap reduction. Peer audit independent [Genova et al 2016](https://www.sciencedirect.com/science/article/pii/S0019103516001287) source Tables3/4, using same distributed model columns: normalized annual C30 amplitude Q15=2.428×10⁻⁹ vs2.883 (Table3) and3.607 (Table4), semiannual .284 vs.383, phase annual difference6.85° on fixed epoch. Equivalent point-pole inversion N3.521/S5.597×10¹⁵ despite greater actual distributed totals. Model can have too much spread-out mass and too little projected polar moment simultaneously; different observational kernels, years and atmospheric correction matter. Do not equate point-pole mass with spatially integrated HEND. Previous Viking2 pressure gate still passes as reported; independent strict Viking1-year2 amplitude range observed19.397% vs Q15 26.375% over 17 matched bins (+6.98pp >6pp gate), despite correlation .994. Year3 unknown telemetry sensitivity separate. There is no global pressure GO.

## 2. Exact same-state local ledger, not inferred hidden heat

`replay-ledger.mjs` traces a **single exact re-run** of the published Q15 common warm opening SHA `329dee0dbe6be4e35dbe63e28202ca0b1de4450dbb51927281af8428c9cfeaa1`, 4-year warm + same 3-year paired Q15. Only observe final converged terms and states on the last year. The rounded outgoing CSV reproduces original SHA **bit-for-bit**; original 687×36 final daily fields preserved, no change to physical equations. Full trace raw SHA `2f8cb7688b69e85943b0b43e0aa532673969bc21de4731e970165ae2e326dc46`; 24,732 local instances, original full soil state, each soil layer storage, density diagnostic under model assumptions. Archive stores compact `replay.json` and `budget.json`, not large raw trace. Q16 solver independent trace-on vs Q15 comparison exact. Q15 SW and Q13 LW remain the same physical operators. No additional H₂O/heat/geological supplies.

Ledger signs: SW and LW net into each storage positive, sensible surface→air positive, convection lower→upper positive, downward conductive flow from top soil into lower layers positive, horizontal heat convergence positive, latent CO₂ positive condensation release. Ground storage whole profile, separate top and deeper; CO₂ sensible storage separate from latent. Region aggregations report whole year, seasons quadrants, polar-dark, frost-present, condensing-only and sublimating-only; selected-area/time means are **not** planetary annual averages. Independent audit recomputed primitive storage and radiation, not trusting reported residual: local max1.519e−6 J/m²/step, global1.704e−5, cumulative −.00204; pressure/mass residual ≤1.995e−12 mbar; meridional net global ~4.16e−16 W/m², phase sensible net1.99e−10. Internal trace local residuals from summed flux ≤1.61e−11 W/m²; total external heat/latentH₂O boundary 0.

**During net condensation**, spherical area-time weighted W/m²:

| Region | Gross cond. 10¹⁵ kg/yr | SWground | LWnetground | heat from deeper soil | sensible heat from air | latent release |
|---|---:|---:|---:|---:|---:|---:|
| S50–90 | 9.161 | +3.551 | −19.261 | +2.633 | +.075 | 12.984 |
| S50–60 | 2.111 | +6.431 | −19.128 | +3.127 | +.281 | 9.269 |
| S60–75 | 4.752 | +2.623 | −19.395 | +2.512 | +.002 | 14.236 |
| S75–90 | 2.299 | +1.148 | −19.163 | +2.132 | −.081 | 15.951 |
| N50–90 | 5.622 | +3.842 | −20.538 | +4.330 | +.081 | 12.278 |

Gross annual condensation 15.1501×10¹⁵ kg, larger than simultaneous peak because opposite poles cycle and some mass recondenses. No net production of CO₂.

For S50–60 condensation: mean surface146.47K, mass-mean lower air150.19K, density diagnostic .01392kg/m³ (ideal gas at .75 local dry pressure; not measured near surface), mean model ice equivalent depth .312m for hypothetical ρ500, not actual observed depth. Net ground surface input−12.456W/m²; whole soil releases3.1334, entire frost sensible storage releases.0535, giving latent9.269. Of soil release, top tiny−.00649 storage, below−3.12687. In this fringe, longwave cooling dominates, conduction is already a source of natural warmth, atmospheric surface sensible is small. A polar >85° patch alone is not where worst discrepancy lies. Annual budget includes lower/upper horizontal and vertical transport separately, and conditional air convergence — it cannot be confused with new heat supplied from outside.

`mechanisms.json` gives a falsifying **magnitude**, not a parameter fit. Model S50–60 area mean peak289.473kg/m² at140.615 vs observed164–171, model active condensing area-weighted 215.441 Earth days. Excess latent-equivalent cooling3.755–3.977W/m² (3.105–4.601 with 12% observation uncertainty). Actual H=.07555W/m²/K, mean mass-mean T_lower−T_surface3.717K, actual sensible heat +.281W/m². At **fixed original** contrast only, supplying this difference via H would require an extra 1.010–1.070W/m²/K (13.37–14.16 times current mean H). Changing H blindly by a factor cannot be justified: coupled temperatures, near-surface inversion, stability and wind change the relation, and lower-layer mass mean is not measured 2m air temperature. This sizing is not a proposed heat source.

## 3. Other isolated peer tests exclude forcing arbitrary new parameters

- Seasonal CO₂ resistance with free gas/phase response does not produce a robust warming effect. Peer ice refinement resolves apparent numerical insulation; finely vented multilayer approaches lumped reference. Peer energy: uncertainty in underlying water ice/thermal inertia may redistribute regional heat, but limited-support S50–60 pure-water lower case only −.153×10¹⁵ kg latent-equivalent, numerical soil refinement +.112, net ~−.04 compared to much larger excess. Opaque CO₂ resistance scenarios can **increase** frost accumulation as stored soil heat has more difficulty reaching freezing surface. This is not a basis for a global switch.
- Peer polar-air observations indicate noncondensable enrichment can depress local CO₂ frost point by 0–4 K; finite-inventory frozen sensitivity gives lower floor ~1.6–2.6 K and reduces gross outgoing surface LW ~1.0–1.7 W/m² in selected fully dark frosted cells, not all year/all S50–60. It does not establish a complete downwelling/spectral/transport mechanism. It points toward explicitly conserving regional CO₂/Ar/N₂ mixture and measuring actual near-surface state, not injecting new gases or imposing enrichment/frost temperatures arbitrarily. No H parameter or opacity adopted from fitted temperature.

**Decision:** no mechanism independently adequate to explain observed geographic excess without harming independent moments/pressure was available this round. No speculative coupled climate candidate run, no active VIII parameter change, no target warming. Verified budget, definition corrections and negative causal tests are concrete progress.

## 4. Next experiment is now geographically concrete

Independent [Giuranna et al 2008, PFS/MEX](https://doi.org/10.1016/j.icarus.2008.05.019): local seasonal south-edge reaches ~40°S at Ls80–90, with Hellas/Argyre topography and pressure affecting stability, longitudinal differences in direct vapor deposition vs snowfall; this is not a zonally averaged frost fraction. Q15 at those Ls has most equatorward center with m>1kg/m² −47.5° (−50…−45 bin). In the same model the mean mass at 50–60 is too large. So "cap extends too far" alone is wrong: the real cap reaches further **locally**, while model spread/depth/phase within belt needs checking. Observations of edge geometry and integrated density are separate.

`subgrid.json` demonstrates useful independently available structure without a new climate run. Published MOLA 0.5° actual grid (SHA `991d406ae23768199d91be16dc2c49b1921428329a4f45ec2bf5418a5a4a8616`), original Q11 pressure scale height10300m conditional correction; re-normalizing within 5° belt leaves its area-mean total pressure exactly unchanged. 24 sectors across S50–60 (2 lat bands×12 longitude 30°) using source documented −180…180°E grid. At Ls160:

| Belt center | pressure pixel P10–P90 / zonal | local frost point ΔTf P10–P90 | 30° sector mean ΔTf range |
|---|---:|---:|---:|
| −52.5° | .830–1.349 | −1.22…+2.02K | −1.16…+3.06K |
| −57.5° | .903–1.137 | −.67…+.85K | −.46…+1.12K |

Maximum sector relative frost point both in **60–90°E** (Hellas region). This is only hydrostatic/topographic sensitivity using model scale height and existing MOLA, not observed local pressure or predicted change in cap mass. It is an actual pressure-threshold spread comparable to NC effects that the zonal single temperature model erases. Neither the direction nor magnitude of future cap correction is assumed.

**Next narrow physical test, before a whole-world rerun:** split S50–60 into those 24 columns, independent spatially resolved ground albedo/thermal-inertia inputs (avoid treating raw TOA apparent albedo as ground), MOLA local pressure, actual diurnal solar incidence and reversible finite phase heat. Begin with frozen Q15 atmospheric pressure/temperature/radiation boundary as a diagnostic; account all condensed/sublimated CO₂ exchange against that prescribed reservoir, no claim of closed whole-world prognosis. Use same area-weighted energy and unchanged initial finite mass and explicitly model coverage/phase of each subcolumn instead of making entire latitude strip hit frost saturation simultaneously. Compare heldout HEND band density/time, PFS local edge/longitudinal differences at actual observed epochs (do not equate any positive mass to instrument detection without threshold), and independent gravity C30 moment; compare diurnal vs daily-mean control with identical inputs. Only after independent combined spatial/seasonal gates improve, develop fully closed zonal species coupling with pressure+latent conservation. Don't choose a mask or optical coefficient solely to match HEND. This tests where frost accumulates, not how much artificial heat would make it disappear. Broader latitudes, density, clouds/snowfall, NC transport and high-pressure extrapolation remain separate.

## Reproduce

From repository root, exact Q15 prior release and Q13/Q14 reference modules present. The only big temporary files are Q15 `verticalSW.csv` (regenerated if absent) and Q16 `local-ledger.json.gz`; neither is duplicated in git.

```sh
node docs/research/Q-15/carbon/climate.mjs > /tmp/q15-climate.json
Q15_CSV=docs/research/Q-15/carbon/verticalSW.csv node docs/research/Q-16/carbon/mass.mjs > /tmp/q16-mass.json
node docs/research/Q-16/carbon/replay-ledger.mjs > /tmp/q16-replay.json
node docs/research/Q-16/carbon/budget.mjs > /tmp/q16-budget.json
Q15_CSV=docs/research/Q-15/carbon/verticalSW.csv node docs/research/Q-16/carbon/mechanisms.mjs > /tmp/q16-mechanisms.json
Q15_CSV=docs/research/Q-15/carbon/verticalSW.csv node docs/research/Q-16/carbon/subgrid.mjs > /tmp/q16-subgrid.json
node --test docs/research/Q-16/carbon/carbon.test.mjs
```

Mechanism script reads verified original budget fixture (plain or gzip) and local exact trace. Set MARS_Q16_ROOT for another exact checkout, Q16_LOCAL_LEDGER if trace is staged elsewhere. All compact JSON results retain source hashes; an exact source replay produces the published Q15 CSV SHA before output of Q16 derived traces. Separate peer audit reproduces independent mass/gravity/pressure and raw-state ledger checks. No science claim based on unreproducible figure manipulation.
