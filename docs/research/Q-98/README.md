# Q98 — cold ice + NaCl brine coexistence fixes local vapor equilibrium

**GO** bounded conditional ice–brine–vapor equilibrium with actual Q92 finite selective route. **NO-GO** activity of cold single-phase brine, eutectic/hydrohalite/halite coexistence with gas, dry concentrated residue, actual pressure-calibrated phase/rate, map or IX. Q92 rejected even genuine cold ice+brine states with active gas. Q98 supplies only the thermodynamically restricted coexistence closure, not a generic cold-brine extrapolation.

## Evidence and restricted thermodynamic identity

Primary [Murphy & Koop 2005](https://doi.org/10.1256/qj.04.94), [article Eq10](https://www.patarnott.com/atms360/pdf_atms360/class2017/VaporPressureIce_SupercooledH20_Murphy.pdf) gives ice/supercooled-water vapor-pressure reference, Eq10 valid 123–332K; Q45 actual ice pressure and raw liquid Eq10 log expression with its small triple-point continuity adjustment are used consistently with Q86. Q45 public liquid phase/enthalpy routine intentionally warm-only: Q98 evaluates **reference pressure only** below melt, not a new supercooled caloric EOS. Actual [Oakes, Bodnar & Simonson 1990](https://doi.org/10.1016/0016-7037(90)90356-P) binary NaCl–H₂O liquidus measured at 1 atm total pressure, eutectic −21.20±.01°C /23.2wt%. Use actual Q46 piecewise liquidus and Q88 conditional phase/enthalpy gauge, nominal liquidus depression aligned to Q80 pure triple T273.16K (+.01K shift). No cold activity fit or local pressure correction.

At true ice+brine equilibrium, chemical potential water in solution equals ice. Ideal vapor, negligible condensed-volume pressure/fugacity corrections: a_w p_sat,pure_liq(T) = p_sat,ice(T). Thus **a_w=p_i/p_l**, not a generic composition curve; salinity and temperature must independently satisfy actual Q46 ice liquidus, all salt dissolved, positive ice and liquid-water stocks, no hydrate/halite. Use *one* vapor pressure p_eq=p_i, not independent ice and brine sinks or multiply p_i by a_w again. Valid within declared equilibrium support only: strictly above eutectic and below ice-free liquidus root, T in [251.9600001,273.159999999]K numerical domain, small strict endpoint margins (not physical precision). As T approaches eutectic from above reference a_w≈.813170 (p_i≈92.059Pa, supercooled p_l≈113.210Pa); 260K .879775 (195.819/222.579Pa), 268.16K .952661, 272.16K .990367. These ratios do not specify unsupported pure cold brine, hydrate vapor or pressure-induced freezing.

Independent moderate cold overlap: actual Q50 Akinfiev activity (only −10…0°C and m≤3; never extrapolate) versus implied ice-curve activity at five actual Q46 liquidus nodes:

| T K | m mol/kg | p_i/p_l | Q50 aw | relative difference |
|---|---:|---:|---:|---:|
|272.16|.291466|.9903668|.9904316|−.00655%|
|271.16|.593033|.9808166|.9807413|+.00768%|
|268.16|1.417003|.9526613|.9541425|−.15524%|
|265.16|2.255997|.9252412|.9261732|−.10063%|
|263.16|2.771741|.9073654|.9081945|−.09128%|

Q50 conditional moderate cold model comparison, not independent pressure-matched measurement or general high-salinity validation. No Q63 warm extrapolation: warm branch still actual Q92 with supported Q63 activity only; pure branch actual Q86; sealed branch actual Q88 including cold hydrate with fixed vapor.

## Finite local equilibrium and real prior transport

Same Q92 rigid gas volume/dry carrier cv/vapor internal u=h−RvT (Q86/Q45 common gauge). For candidate T on ice curve, v=V_g p_i/(Rv T), conditional total W includes vapor. Remaining liquid water l=S(1−x_i(T))/x_i(T), all salt dissolved, stationary ice I=W−v−l>0. Actual Q46 inverse piecewise liquidus to derive T from l; actual Q88 Cell energy (cold liquid sensible Q46 slope anchored Q51), substrate, liquid solution hydro-depth potential and Q86 dry/vapor U. Solve finite U at fixed W/S/dry gas. Root restricted by strictly positive ice before ice-free boundary, not clamping vapor/temperature to unsupported phase. Early T-only inversion failed near trace salt due the actual steep ice liquidus; corrected by solving on dimensionless mobile solvent fraction, deriving T from original Q46 liquidus; no artificial pure-water fallback. Root guards reject any unsupported energy below eutectic/above ice-free, no cold single brine/hydrate/halite or dry salt vapor activity. Direct caloric phase and saturation residual checks. Cold mass bracket uses small positive-ice margin1e−12kg scale at ice-free end, strict energy endpoint (no tolerance cap pretending an unsupported state is supported).

Use actual Q92 selective finite solution route (fresh locally imported research module, scoped local phase dispatcher restored in finally); only new cold phase closure added. Actual Q74 heated ice source, Q69 gravity/head capped finite source release, Q88/Q58 actual native mobile water+salt transfer and carried energy, Q86 gas internal/energy, stationary vapor/ice. Same constant-density mass-equivalent mobile solution proxy, no real brine friction/density or permeability. All base groundwater potential counted once on water+salt at same cell datum, hydro depth on mobile solution only, mechanical dissipation separately conserved, no pressure-driven gas/head or atmosphere migration. Gas/condensate/substrate shared local equilibrium assumed instantaneous, no freezing/sublimation kinetic law, gas volume fixed, no measured pV geometry. All finite water/salt/heat, no external replenishment except stipulated finite source heat bank. Source energy remains actual Q74. Source temperature may change ice/brine phase, but salt never advects in gas. Actual Q92 route unchanged for warm, pure or sealed cells. Unsupported states reject entire scenario with explicit reason, not a false zero-flow result.

## Real small crop and synthetic controls

Same exact Q92 3×3 real MESA crop geometry verified from Q52 archives; artificial 1kg initial water per cell (9kg prewet numerical stock) at260K, source cell finite dissolved/solid NaCl ratio .015110077 Valles / .010028737 Hellas from Q49 conditional ratio, all others pure. Finite 50kg pure ice source270K, substrate10kJ/K, 20MJ external delivered bank/actual Q74 pulses, releases49.350889kg to grid. Receiving C2MJ/K, hypothetical 10m³ rigid local parcel per cell at initial dry15kPa, RH .05/.99 relative to *pure ice* saturation; no measured climate, no actual ice/NaCl footprint. Actual 60s route step, finer30s, source thermal60s. Pure cold and matched sealed/warm regressions.

| Site/case | Net vapor gained kg | Mobile liquid water kg | Ice kg | Gross face water kg | Salt outside source kg |
|---|---:|---:|---:|---:|---:|
| Valles pure cold | .156119 | 0 | 58.194770 | 0 | 0 |
| Valles salted cold dry | .156068 | .191134 | 58.003686 | 2.47975e−10 | 3.19452e−11 |
| Valles salted cold near-sat | .018293 | .191922 | 58.140674 | 2.49878e−10 | 3.20808e−11 |
| Valles salted cold sealed | 0 | .192812 | 58.158077 | 2.51454e−10 | 3.21777e−11 |
| Hellas pure cold | .156119 | 0 | 58.194770 | 0 | 0 |
| Hellas salted cold dry | .156085 | .127025 | 58.067778 | 2.40218e−12 | 3.09194e−13 |
| Hellas salted cold near-sat | .018310 | .127550 | 58.205028 | 2.42071e−12 | 3.10514e−13 |
| Hellas salted cold sealed | 0 | .128144 | 58.222744 | 2.43598e−12 | 3.11444e−13 |

Previously Q92 cold accessible cases rejected; Q98 valid here because actual phase remains coexistence. Cold ice and dilute brine partition can coexist while vapor exchange consumes finite water and temperature changes. Final local aw bounds Valles dry .879595–.954746 / Hellas .879595–.954804. Actual source-off prewet alone gains~.13926kg vapor and retains finite mobile brine; no tagged source attribution. Gross liquid transport Valles ~248ng / Hellas~2.4ng in one hour, not a river or measurable direct site effect. Fine dt60→30 Valles gross W2.479750e−10→2.479741e−10kg, Hellas2.402179e−12→2.401839e−12; tiny numerical rate sensitivity not physical calibration. All warm and cold-sealed fields **bitwise exact Q92**; pure-cold liquid/ice/vapor **exact actual Q86**.

Synthetic 2×3 bed inherited Q92, .3m cells, 0.4kg finite initial water per cell (2.4kg), source6.04403g salt, finite2kg pure heated ice, 1.2MJ bank, 120s thermal10s/route1.5s, cold260K/C100kJ/K, 5m³ dry15kPa parcel:
- Dry RH.05 vapor+.05203455kg, ice4.317041kg, mobile water.030924kg, salt outside source5.631485g; gross salt .010013kg reflects repeated face crossings, not invented stock.
- Near-sat RH.99 vapor+.00694954kg, mobile.031326kg, salt outside5.640866g; sealed vapor0 and mobile.031404kg. Source-off preexisting brine still moves. Pure cold ends no liquid.
- dt1.5→.75s dry gross water .05078276→.05078756kg, salt .01001298→.01002631kg; no accurate physical rate.
- Near melt T270K actual successful cold route after mobile-solvent inverse fix: ice4.175153kg, mobile water .110754kg, vapor+.114094kg, gross water1.170627kg, final cold aw .965523–.999999785. Demonstrates trace-salt solver, not real near-melt footprint.
- Hydrohalite 245K sealed retains actual Q88 salt hydrate6.04403g+bound water3.72621g, no flow; accessible hydrate rejects. Single cold brine, dry salt and isolated insufficient-solvent front reject. No output fields for rejected states; not physical zero-flow conclusion.

27 cases, 23 accepted/4 explicit unsupported. Max actual cold saturation pressure residual1.14e−13Pa; W/S residual4.98e−14kg/3.13e−17kg, aggregate total E≤5.97e−8J, caloric thermal ledger≤1.01e−7J, mechanical≤6.51e−13J. No hidden mobilization.

## Tests and reproduction

3311 own assertions: 220 independent cold known equilibria including near-trace salt and actual Q46 liquidus, direct Q45 pressure ratio, finite coupled E. T exact, liquid/ice≤4.22e−15kg, vapor≤6.94e−18kg, E≤9.32e−10J, aw≤2.23e−16; 15 random actual cold route grids, strict cold single-brine/eutectic/dry/incorrect liquidus guards, archive exact state hashes and raw caloric reconstruction (≤5.59e−8J). Independent root 72 constructed trace-salt/T finite mixed states E exact, stock8.88e−16kg, p exact; root-qa files source3186428940f1aa53cc2e02913f2be3fc21d4a2137cadc9caa69f09c6d71f509a.

    cd docs/research/Q-98
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python run.py
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python verify.py

Actual input SHAs in results; Q92 model04f5d7d1a04ac798d78cbcfce888c6d0432b5d1fc58897dc7117ba799438d16e, Q46 salt model92b72eaa5b9a8407c01bd455f5eb2aa41554688fb24c1532e9192864d1fbc2cc, Q45 thermo0c8d8341e88f29495e0eb8192380fde03bf5c887a02000276d2164a7cf953c47, Q86 model5418a13aa7d921e99923666a3c219deee72ea263a67c53997b54026a6fbc1b2b, Q50 activity source60343c090b8752955cd9b77257b8a901c6921f887f35be2a2ad38c6249b931ed. Compact exact field archive NPZ each <27kB, JSON summaries. Actual research run.py/verify.py executed; user's live GitHub Pages/IX deliberately unchanged, no browser/production deployment or physical lab/terrain validation.
