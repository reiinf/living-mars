# Q-159 — условный фазовый переход верхнего/нижнего CO₂ в contact и radiation

**Research-only.** Q153 conditional fast equilibrium removed lower sensible crossing but stopped at band12 (35°N): upper airborne CO₂ solid, near 200 K, ordinary Q123/Q147 heat contact needs more than allowed solid caloric interval; one rejected trial actually crosses the solid boundary during external radiative heating. Q159 extends the *conditional* equilibrium limit; **finite-rate Q117 tau600 remains unmodified and cannot imply complete evaporation at finite dt** (positive donor remnant (f e^{-dt/\tau})). Do not claim real particle kinetics, actual weather, whole-year stability or IX. Prior Q153 conditional-only branch unchanged and retains exact rejected behavior. Extension only available explicitly `conditional=True,extend=True`.

## Physical method

- New `phase_fixed(A,U,M,C,j)` chooses a complete finite donor conversion c_j'=c_j+f_j, f_j'=0 under exact fixed H_j, no alteration in other layer or ground (C/NC/H/E checks; explicit finite f even when below ULP of gas). Both original solid-bearing and all-gas equilibrium T within old Q117 calorics85..200K; positive heat capacity, positive L contrast imply cooling along continuous sublimation path, x_CO₂ increasing, exact fixed loaded weight pressure integral and declining p_sat(T) imply increasing phase r=ln(x_CO₂)+meanLog(P)−ln p_sat(T). Require endpoint r<−1e−11 and initial<=end within unchanged roundoff. Thus whole fixed-H complete donor path undersaturated, dS/df_subl=−R*r>0; analytic sign even if tiny carried ice produces sub-ULP numerical S. Enforce latent cp*m*(T_e−T)=−f L(T), same actual Q117 latent law, q.check conservation and entropy; hydrostatic shared pressure work Pi Δz partitions E_l/H_l, E_u/H_u, no outside heat. No saturation extrapolation beyond material range. No arbitrary mass cutoff or conversion of supersaturated endpoints. 
- Contact: call actual Q147/Q123 first; all accepted old states untouched. Only failure including `bounded_heat: neutral outside supported spontaneous heat interval` eligible. Test one supported positive-solid layer at a time (if ambiguous or none, reject). Candidate full phase at fixed H first, then actual Q147/Q105 thermal contact to density neutrality, require no packet, Q>0 and converted layer final T≥200K, gas pressure phase-safe Pc≤psat(200), post-neutral unchanged guard. If conversion not needed for crossing, reject. Full phase/contact S separately and combined; internal heat retained, no radiant substitution. Do not invent source heat, unknown contact rate, or extend finite phase rate. Near-constant H thermal path positive heat capacities ensures spontaneous T ordering and dS/dQ=1/Tu−1/Tl≥0.
- Radiation: actual Q129 top-level step remains unchanged. Intercept only third call to its `geometry` (post-RAD), after capturing exact pre-radiation C2 state on second call. Verify the raw H/U update left stock unchanged. Detect actual `H_raw>H(200,gas,f)+1e−6` with f>0 and positive original radiative increment. Resolve supported **pre-RAD** fixed-H complete donor equilibrium for hot layers (never decode an already unsupported hot-solid raw state); then apply the **exact original external radiative H and ground U increments** calculated by Q105 from pre-phase opacity/solar properties. This frozen-coefficient split is conditional, not a new optical model. Require post gas 200..400K and Pc≤psat200, valid full geometry, global C/NC/E and shared-interface work. Any cold, invalid, supersaturated or unsupported source fails. Radiative energy is externally supplied by old watts, not declared to increase material entropy; only the separate closed phase component S is constrained≥−1e−7. 
- Every accepted new conversion has raw supported before-phase, after-phase and actual final states, separate latent/entropy/work/contact or external radiation budgets. Additional lower/upper dm debited from actual Q129 statistics and contact S included once, not double counted. Existing Q153 sensible event accounting preserved. All other Q135 vertical packets, Q117 finite-rate phase away from boundary, H/V transport, old warm projection, radiation and contacts identical. Legacy negative modes tested below.

## Actual rejected traces and controls

Q153 last accepted checkpoint t1167191.0436681225s, global step991, actual forcing index317. Previous conditional branch rejects all five actual final trial h=1200/600/300/150/75s. Extended full strict 18-band steps with same state, same solar, same h pass all five:
    
| h(s) | exact old block | extended phase location | upper ice kg/m² |
|---:|---|---|---:|
|1200|C2 thermal neutral beyond support|C2 35N|5.761300672e−19|
|600|C2 thermal neutral beyond support|C2 35N|7.316020785e−19|
|300|C2 thermal neutral beyond support|C2 35N|8.202308646e−19|
|150|raw post-RAD solid H unsupported|pre-RAD 35N|8.673255173e−19|
|75|C3 thermal neutral beyond support|C3 35N|8.375515118e−19|

Actual 150s raw radiant H exceeds solid H(200) by 7.68997J/m²; extension applies exactly old radiative increment to equilibrium all-gas branch, preserving old external energy/ground heat. Independent audit recomputes Q105 radiative flux from actual full C2 stage, forcing, h and checks exact external flux accounting. Contact Q1200 conditional neutral heat379.4424766J/m², ΔS≈+.00618887 independent; Q75 neutral heat25.48200785J/m², ΔS≈+.00040478. Complete source stocks explicitly recorded, not silently deleted. 

All 16 selected first/last Q153 accepted trajectory full step replays exact byte parity, no extra event. All five Q153 old sensible corrected trials again exact full stage and endpoint byte parity; original Q147 strict finite branch still rejects all five, unchanged. Upper nontrace positive donor .001kg/m² at T199.9976K (heldout) fully sublimates conditionally at fixed H, Te199.993025992K, latent−589.671396595J/m², ΔS+1.233127511, C/NC/E0. Upper donor20kg requires saturated endpoint ⇒ rejected, 1000kg outside material support rejected. These are thermodynamic limits only, not finite-rate evidence.

## Continuous continuation

Starting actual Q153 last accepted state (same original Q141 physical sequence), keep exact elapsed seconds, step and Q105 calendar index/remainder. 18 bands, no reset, actual solar forcing, dt cap1200s, strict=True, halving to min60s. Conditional equilibrium branch always explicitly enabled. Target10 additional SOL; checkpoint after each relative SOL. No accepted state outside supported material domain. 
     
`continue-index.json` reports actual duration, accepted steps and first new guard if one occurs, not planned target. At each step retain actual all band states, scalar phase/heat ledgers, all newly extended phase events including before/equilibrium/after states, selected full actual stages and vertical packets. Independent verifier replays all extension-event steps, checks actual stage donor/recipient at their times and actual radiative pre-state+flux (all affected bands), in addition to independent phase, pressure, physical energy, entropy and chronology. Same Q105 macro archive only for comparison, never resets physical state. Prior Q111 cap excess and effective noncondensable enrichment remain unresolved, not corrected by trace phase completion.

Reproduce from clean copy with prior Q directories:
```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B controls.py
python -B continue.py 10
python -B audit.py
python -B summarize.py
```
If trajectory reaches new failure, use blocker script before audit. Existing running checkpoint resumes from exact prior state, cumulative energy and remaining forcing macro. Each archive <800k, source hashes and manifest. Physical **NO-GO**: conditional fast equilibrium is not finite sublimation kinetics; Q105 frozen opacity coefficients, old vertical contact/rate ceiling and atmospheric two-layer resolution are unvalidated. No IX change.

### Actual complete target

| relative SOL | last completed macro Ls | global P Pa | N ground frost 10¹⁵kg | suspended CO₂ kg |
|---|---:|---:|---:|---:|
|Q153 terminal source|344.770263|611.195875007|5.404260782|4.470246009e9|
|1|345.294262|611.182851311|5.404767588|2.258459535e9|
|2|345.817363|611.186219717|5.404636509|1.548535874e9|
|3|346.339570|611.206007727|5.403866476|9.223214080e8|
|4|346.860885|611.242163784|5.402459495|1.907156207e8|
|5|347.381312|611.297112939|5.400321197|7.904514308e8|
|6|347.900853|611.367829376|5.397569329|7.480320244e8|
|7|348.419513|611.458205224|5.394052432|6.973070192e8|
|8|348.937293|611.564632912|5.389910892|6.476942839e8|
|9|349.454199|611.687183450|5.385141946|5.996964940e8|
|10|349.970232|611.825971037|5.379741149|5.531406919e8|

10 additional full SOLs, 750 accepted steps and **zero retries**. Exact source from Q153 t1167191.0436681225s, idx317 remaining42373.742358078605s. Final t2054943.4836681224s, global step1741; cumulative 23.1477086525 sols from initial Q141 (not one year, conditional branch activated at Q153). First actual new extension event at first C2, band12 upper f5.761300672e−19 kg/m², phase exact latent−3.397274284e−13J/m² (numerical temperature/entropy change below machine precision), then heat379.442476579J/m², contact ΔS+.0061888676, T_lower200.6367398459, upper200.0005715182, D1.7625e−16. Second actual new extension at sol9 local step9 C2 band3=55°S upper f1.837841731e−53kg/m², fixed H phase, thermal contact Q211.70707264 J/m², S+.0025147358, D0. Nine inherited Q147 bounded-heat contacts in sol9 and eleven inherited Q153 lower sensible phase events in sol10; all accepted, no retries. Radiation branch verified by exact prior h150 rejected control and actual Q105 flux, **not an activated event in 10-SOL trajectory**. For that control old raw upper caloric excess +7.68997J/m², valid pre-phase T199.9999301147, same actual radiant H increments [4.997926006,16.699380233] J/m², ground +458.524174541 J/m², post upper200.0000596505K. Physical full energy residual machine precision, no phase heat reservoir. All 10 finite strict negative controls (5 Q147/Q153 lower sensible prior, 5 actual Q153 upper contact/rad) still rejected. No new guard in 10 SOL; no guarantee beyond this endpoint.

Pressure turn upward and cap retreat emerge from unchanged source forcing, not forced fit. On this conditional path checkpoint cap max5.404767588e15 at sol1, falls to5.379741149e15 by sol10, surface mass distinct from airborne. This is still far from original observed north GRS mass 3.48±.17e15 at Ls337.5 (different Ls, cannot treat difference at endpoint as same-time misfit). Q111 observation-based limitations and noncondensable enrichment remain. A diagnostic seasonal continuation is not evidence that the actual polar mass, particle physics or local pressure evolution is correct.

Final independent audit: **25,202 checks**, 750 accepted states, 50 selected full stage replays, 1800 sampled vertical packet checks and 287 continuous proof intervals, all 2 actual extension events (each full step replay and exact stage origin/endpoint), all 9 inherited heat repairs and 11 inherited lower phase events, all 5 previous rejected full-step trials, exact prior parity. Global C/NC3.78009e−12kg/m², cumulative E7.11298e−8J/m², post density6.43989e−16; minimum weighted transport S+5.00534e−5, phase S−9.31323e−10 (roundoff below unchanged material guard), contact S0. Independent extended phase latent residual≤3.66454e−9 J/m² (one last-bit thermal rounding at h75, physically exact latent donor sign stored), phase entropy agreement≤2.329e−10, combined entropy agreement≤6.985e−10, external radiant flux H6.563e−11 and ground1.804e−9. No relaxation of tolerances. 
      
Final macro same Q105 comparator corrected P611.785420745 vs old611.854126901Pa; N cap5.381319128 vs5.378645488e15kg. Final near85N lower/column effective NC EF1.840886/1.412685, paired observed diagnostic=0; observed N75/Ls235 MCS≈8.5 not same season/footprint. Ground phase ledger direct surfaceDm−.171473312 kg/m² planet area (net sublimation), snowfall+.001636108, upper/lower net suspended formation−.001378697/+ .002987672; the two new conditional phase donors independently recorded weighted4.11321e−20kg/m². Not an annual pressure comparison; modern observed cap/enrichment constraints remain unverified.
