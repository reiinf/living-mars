# Q-117 — конечный атмосферный CO₂ frost: скрытая теплота, вес и осаждение

**GO: ограниченная консервативная фазовая схема в фактических Q105/Q111 колонках. NO-GO: полноценная полярная сезонная модель, реальный прогноз выпадения снега, перенос в IX.** В [Q111](../Q-111/README.md) верхний газ при фиксированной исходной T мог бы потерять до 1.933×10¹⁵ kg CO₂ в условную suspended phase; это не физический запас льда без охлаждения и теплопереноса. Здесь введён отдельный finite atmospheric solid reservoir, реально считаем phase dynamics в закрытых локальных колонках. Нового газа, льда, внешнего тепла или радиационной коррекции нет. Q105 reference fields и IX не изменены.

## Наблюдательная постановка и источники

- [Hayne et al. 2012, JGR, 2011JE004040](https://doi.org/10.1029/2011JE004040): спектральные наблюдения MCS южной зимы подтверждают облака CO₂; радиусы порядка 10–100 µm согласуются с многоканальными данными; точный размер/форма и индивидуальная скорость не однозначны. Частицы могут осаждаться за характерное время жизни облака. Нельзя считать весь surface frost атмосферным снегом.
- [Alsaeed & Hayne 2022, JGR, 2022JE007386](https://doi.org/10.1029/2022JE007386): модель снегопада по MCS-derived opacity, не прямое измерение массы всех частиц; три size controls 10,32,64 µm, потому именно эти **условные compact sphere radii** использованы здесь. Не переносим выводы о scavenging H₂O: вводится только исходный CO₂.
- [Stevens et al. 2025, JGR, 2025JE008956](https://doi.org/10.1029/2025JE008956), abstract, §3.4 eq23–26, §4: MCS forward retrieval typical effective radius 46/42 µm юг/север, narrow variance~.002 S; authors explicitly distinguish modeled growth from retrieval. Simplified sphere sedimentation time H/w; individual modeled particle growth up to 10 µm on seconds scale does **not** determine bulk layer relaxation. Их simple slip 1+λ/r сравнен независимо, no fit. 
- [Kuroda et al. 2013 GRL §2](https://doi.org/10.1002/grl.50326): finite Stokes/Kasten settling, conditional compact solid 1600 kg/m³; simulation at actual modern polar atmosphere shows transient waves and lower-layer warm sublimation can control surface deposition. Their 10–50 µm previous size range and simulated deposition shares are not directly measured Q105 vertical velocity. 
- [Laesecke & Muzny 2017, NIST Eq.4/Table2](https://pmc.ncbi.nlm.nih.gov/articles/PMC5514612/): dilute pure CO₂ viscosity correlation (source mPa s converted to Pa s) used exactly as [Q107](../Q-107/README.md); compact crystal density1600 from CO₂ source above (not water ice917). Slip factor follows Q107 Montmessin radius convention, buoyancy included. Low-Re/Mach domain explicitly guarded.
- [Span & Wagner 1996 eq3.12](https://doi.org/10.1063/1.555991), [Q70](../Q-70/README.md), [Q105](../Q-105/README.md): actual inherited sublimation pressure and compatible ideal-gas caloric approximation: cp735 J/(kg K), reference150K, L(T)=R_c T² dln(psat)/dT, hg=cp(T−150), hs=hg−L. Solid support **85–200K**, gas80–400K. Ground capacity from actual source Q105. No imported universal EOS or arbitrary extension near triple point.

Observational references motivate finite sedimentation and size bracket. They do not identify Q105 plume/nucleation concentration, atmospheric temperature profile, cloud amount/replenishment, turbulence, or optical response, and do not determine relaxation time tau for our deep homogeneous layers. No tuning to GRS cap mass/pressure or MCS near-surface NC. Source Q111 actual year3 archive retained with exact byte hashes.

## 1. Расширение фактической гидростатики

Each layer stock A=[gas CO₂ C, NC I, suspended solid CO₂ S, H] in kg/m²,J/m². Ground existing solid M and finite soil enthalpy U. No hidden reserves. Set gas-only effective molecular mass n=C+γI; total supported atmospheric weight sigma=C+I+S. Gas pressure supports particles by assumed dilute suspension/drag, uniform mass ratios in each isothermal layer. Gas volume of solid neglected. Shared pressure Pi=g sigma_u and Ps=g(sigma_l+sigma_u); actual CO₂ gas fraction x=C/n and partial p_CO2=P*x (NOT weight fraction of solid). Pressure scale H_z=R_c n T/(g sigma). 

Total layer enthalpy H=(C+I)hg(T)+S hs(T). Scalar thermodynamic decoder solves finite equation; if S>0, T within85–200K; stable positive caloric slope (Q105). Internal gas+solid energy H−PV, PV=R_c n T. Actual total gas+particle gravitational energy derived by integrating hydrostatic weight over layer:

    z_interface = H_z,l ln(Ps/Pi)
    B = Pi z_interface
    G_l = PV_l − B, G_u = PV_u + B
    E_l = H_l − B, E_u = H_u + B.

Thus physical total energy E_l+E_u+U=H_l+H_u+U (Q105 exact dry limit). At each phase/settling/support state, atmospheric weight, gas fraction, sensible and latent energy are tracked separately. Pressure changes only when atmospheric mass actually moves to/from ground, not merely when gas becomes suspended solid. Independently reconstructed geometry by pressure quadrature. Conditional co-moving suspension in finite layers, not a fully resolved precipitating column with vertical acceleration.

## 2. Finite homogeneous atmospheric phase (not base saturation reset)

Uniform isothermal layer entropy with actual pressure-coordinate mass weighting:
    
    S_g = cp (C+I) ln(T) − R_c n [meanLogP + x ln x + (1−x) ln(1−x)]
    S_s = S [cp ln(T) − R_c ln(psat(T)) − L(T)/T].

For lower meanLogP = ln(Pi)+Ps/(Ps−Pi) ln(Ps/Pi)−1; upper meanLogP = ln(Pi)−1. At constant sigma and H, finite conversion dm>0 from gas to suspended solid has full derivative dS_total/ddm = R_c ln(x exp(meanLogP)/psat(T)); common T increases due latent release, x decreases. Root unique on the supported path if derivative crosses zero, finite stock/domain cap otherwise. Sublimation opposite. The atmosphere-only phase does not change either reservoir size externally or ground enthalpy. Finite rate d_m = d_m,eq (1−exp(−dt/tau)) with tau600 or3600s (explicit sensitivity, **not inferred kinetics**); recompute root at each substep, never jump to Q111 isothermal mass. Exact latent/sensible identity at fixed H:

    cp sigma*(T_new−T_old) = S_new L(T_new) − S_old L(T_old).

Apply positive entropy direction; no negative finite entropy accepted. Nucleation barrier absent in active upper homogeneous operator; no empirical CN abundance. A base-only supersaturated portion can exist even while layer-averaged chemical affinity prohibits whole-layer uniform condensation. For Q105 actual year3 2379/24732 upper base-sup rows, only 929 upper mean-sup; remaining 1450 (60.95% of base-sup rows) blocked by whole-layer criterion. This does **not** say no real clouds there: local phase needs sublayer support, temperature/pressure structure and mixing. Avoid copying upper base saturation over entire homogeneous layer. 

Main experiments permit lower gas phase once an actual falling upper solid seed reaches lower layer (finite seed from same C inventory; explicit conditional trigger, not nucleation microphysics). Both32 additionally allows a lower cloud without such a seed as a distinct scenario. Thus snowfall can exceed upper fall because it includes newly condensed **lower** gas, never created mass. Ground gas exchange off in isolating tests; when coupled, Q105 donor path and H=.1 sensible retained exactly for solid-free case. In mixed state reuse actual partial pressure over total atmospheric weight, finite condensation hg(Tair)/surface-powered sublimation hg(Tground) with full column+ground entropy-affinity bound. Separate sensible heat uses actual finite implicit Q=K dt(Tair_after−Tground_after). No duplicate latent heat or pressure work.

## 3. Finite sedimentation and physical energy transfer

Compact sphere terminal v=(2/9)(1600−rho_g)g r²/μ × [1+Kn(1.246+.42 exp(−.87/Kn))], pure CO₂ proxy rho_g=P/(R_c T), mean free path λ=(μ/P) sqrt(πR_c T/2), Kn=λ/r. Explicit experimental range 100–200K,20–2000Pa,10–64 µm, diameter Reynolds≤.3,Mach≤.01, as limited low-Re calculation not universal. Source viscosity domain100–2000K; selected frost-cloud states modern. At each donor base rate k = v/H_z * P_base/(g sigma) (uniform particle mass fraction, finite bottom flux); amount S(1−exp(−k dt)), bounded donor. Lower→ground leg first, upper→lower second; no teleportation through both in one step. Subsequent finite local phase can grow/evaporate incoming ice; no forced surface deposition. Condensation and sedimentation are separate.

Physical E of transferred solid packet at donor centroid: a[hs(Tsrc)+g z_mean,src]. Exact z_mean from pressure integral. Receiver and source E_l/E_u update by opposite packet energy; when particle reaches ground U receives that packet energy. For upper→lower E'_l=E_l+packet, E'_u=E_u−packet; for lower→ground E'_l=E_l−packet, U'=U+packet, E'_u=E_u. Recompute new sigma/pressure geometry and invert E'_l=H'_l−B(T'_l) with shared total H to recover both air H/T. Lower B(T_l) linear in T_l. This is an explicit conditional centroid-energy allocation, not addition of mgΔz on top of H. Source gravity and receiver centroid potential-drop diagnostics recorded; mechanical dissipation/pressure work not double counted. Total physical E closed, entropy accepted only if nondecreasing. Invalid support/entropy path bounded or rejected; no unsupported large particles silently clamped. No resolved vertical velocity, turbulent support/drag backreaction, atmospheric cloud optical depth or solid-bearing convective adjustment: necessary future work.

## 4. Actual bounded results, no extra resources

16 selected **actual** Q105/year3 rows from Q111 archival trajectory: 8 primary N/S peak/cap/upper-base-only cases, 8 disjoint heldout actual (3 mean-sup,3 base-only,2 dry, fixed RNG11720261231). Existing solid stock at surface; atmospheric solid initially exactly0, same finite C/NC and H. 10 configs each, 2h, dt120s and60s matched refinement, retention fast/slow, fall10/32/64 µm, conditional surface-coupled and both-layer source, exact off control. No external radiation/cooling or horizontal/vertical gas mixing added over these local isolated experiments, because Q105 radiative opacity and convective/mass exchange assume gas only and cannot be carried over silently. Compare causal finite process in fixed actual states, not full weather or snowfall rate over season. 

160 actual cases, 157 completed; three 64µm cases fail closed before first accepted step (N85/N75/holdout mean212, Re .4065/.4281/.3720 outside .3). 10380 accepted finite substeps; CPU25.93s for full window sweep, not device benchmark. All completed finite entropies nondecreasing; no support-limited settling path encountered in these runs. Q111 base-only and no-sup tests exact identity for isolation (18 retain_fast/slow cases); all 16 off bitwise. No new atmospheric phase when residual unsupported or adverse.

### Retention — latent heating, not isothermal mass depletion

| actual column/Ls | upper initial mean log residual | Q111 isothermal suspended target kg/m² | Q117 retained upper ice kg/m² (2h fast) | Tu before→after K | exact latent sensible change kJ/m² |
|---|---:|---:|---:|---|---:|
|85°N 271.2406|.26432|200.5493|.436139|140.888→142.539|264.494|
|75°N 269.9836|.02448|217.7239|.045171|142.974→143.130|27.372|
|85°S 90.0550|.50708|99.4561|.382733|135.274→138.202|233.489|
|75°S 90.0550|.31586|108.8250|.266675|136.918→138.774|162.556|
|Ncap 337.6071|−.41894|177.1270|0|unchanged|0|
|Scap 142.3860|−.32292|78.9075|0|unchanged|0|
|HEND 160.1279|−.98145|16.7363|0|unchanged|0|
|65°S 90.0550|−.24793|108.8139|0|unchanged|0|

Only 7 selected upper mean-sup actual cases grow ice (including heldouts). Heldout fast retained upper .010144/.112646/.227184 kg/m². N85 mean-limited finite condensation is roughly 460× smaller than *same row's* hypothetical Q111 isothermal suspended target; both the pressure-domain and energy constraints differ. Not a calibrated factor for all clouds. N85 slow retained .377117 vs fast .436139; finite heat source exhausts favorable affinity, no forced constant condensation. Ps876.338Pa preserved exactly within floating roundoff for retained N85, gas base partial Pu751.28656→751.17344Pa, Tu warms. Upper pressure weight not manually reduced merely because condensed CO₂ is solid. S85 Ps434.925 stays same, Pu369.86207→369.74877Pa. Closed energy drives much smaller finite conversion than holding T fixed by unspecified cooling.

### Actual finite fall, snow and seed-enabled lower phase

| 32 µm actual source | upper→lower kg/m² | additional lower gas condensation kg/m² | completed lower→ground snow kg/m² | retained upper/lower kg/m² | local atmospheric P change Pa |
|---|---:|---:|---:|---|---:|
|N85|.071201|.188213|.207102|.368456/.052312|−.768349|
|N75|.007294|.174644|.155974|.038467/.025964|−.578663|
|S85|.069658|.096838|.133195|.316283/.033300|−.494155|
|S75|.047696|.096394|.117688|.221237/.026402|−.436623|

The larger downward snow than upper mass is **explicit conversion of finite lower gas**, not hidden upper mass or a permanent external snow source. Upper source includes no seed from nowhere; lower source conditional once actual fall arrives. At N85 r10 lower fallout .040751 vs r32 .207102; S85 r64 supported ground snow .278850 (N85 r64 rejected). Half-dt N85 upperFall .070922 vs .071201, ground snow .207370 vs .207102, changes −.3925%/+.1294%, finite split sensitivity only. Surface-coupled N85 gross snow .206248, direct surface dm−.016994 (sublimation), net ground frost +.189254; S85 gross .132248, direct−.020762. No conflation of surface phase with sedimentation. No spontaneous upper cloud at cap-peak base-only rows; both32 lower-only source may still yield Ncap .0752 and Scap .0360 kg/m² snow in 2h conditional tests. This cannot be treated as mass correction to excessive observed caps, and no global extrapolation of sparse rows.

**Major remaining defect/limitation:** the actual Q105 dry convective neutrality adapter uses only gas; cannot silently apply it with new solid heat capacity/weight. Here diagnostic density at same Pi uses loaded scales. **67 of 157 completed endpoints** have density inversion above tolerance, max4.568%; typical N85 fall32 +4.544%, while retain-only N85 −.964%. Lower condensation releases latent energy and changes species and particle loading; previous stability not guaranteed. Invalidating physical coupled dynamics is a real result. The numerical finite phase books work; the trajectory is not stable climate. Need multiphase convection/vertical structure and actual external heat/transport, not choosing radius by preferred outcome.

## 5. Independent verification and reversal

qa.py: **7566 independent/scalar checks**, 1576 independently decoded raw states, gas/solid pressure-integral entropy and physical potentials (direct integration logarithmic pressure with regularizing substitution at p=0). Max CO₂ ledger6.822e−13 kg/m², NC0, E3.577e−7 J/m² including large ground reservoir; recreated pressure exact, partial residual≤1.137e−13 Pa, T≤1.223e−12K, groundT≤2.388e−12K. Exact three separate solid ledgers (upper condense−fall, lower condense+fall−snow, ground snow+surface direct dm) within4.441e−16/6.431e−13 kg/m², pressure drop from ground mass≤5.031e−13 Pa. Independent actual first-step scalar phase-equilibrium root agreement≤9.160e−16 kg/m² (7 positive mean-sup sources). Exact finite latent sensible identity from raw retention phase states≤2.908e−7 J/m². Existing Q105 dry surface+sensible combined output bitwise and dry hydrostatic E direct quadrature max1.584e−8 J/m², dry entropy≤9.314e−10 J/(m² K).

Independent 28 actual two-leg settling probes: finite expected donor stock from independent drag/rate matches within5.422e−20 kg/m², exact physical E partition≤2.708e−8 J/m², entropy gains. Across actual run archived partition guard≤5.909e−8 J/m², Reynolds≤.272520, no duplicate potential source. Same actual T/P with published simpler slip Stevens2025 (1+λ/r) vs conditional Q107/Kasten-style: 36 domain-valid radius comparisons v ratio1.01108–1.09173 and v.02167–.82356 m/s. Do not equate this agreement between proxy formulae with measured particle speed. Mixed ground surface affinity analytic vs independent finite difference max.00014395 J/(kg K) on 7 suspended actual rows.

Reversal control (conditional isolated thermodynamic perturbation, not proposed direct radiative law): original N85 retained state upper ice .436139 kg/m²; draw 1/10/50 kJ/m² from its **finite actual warm ground reservoir**, transfer energy into colder upper layer without T crossing, then finite phase600s/tau600. Sublimation .001040/.010416/.052085 kg/m², exact latent sensible uptake −.62934/−6.30247/−31.51280 kJ/m², both heat-transfer and phase entropy positive, C/NC residual0, E≤2.981e−8 J/m². There is no perpetual solid or artificial heat. Actual pole windows did not naturally exhibit net lower/upper cloud sublimation because their accepted source columns were mostly cold; this explicitly tests finite reversibility with no new external energy, does not claim natural warming path.

## Reproduce

From repository root:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python docs/research/Q-117/model.py
    python docs/research/Q-117/qa.py

sources.json exact upstream file hashes. 16 separate compressed NPZ source windows, per-array exact hashes in manifest.json; each row two layers [CO₂ gas,NC,solid,H] then U,ground frost. Stage stats ordered by each case's statKeys. Accepted prefix preserved for fail-closed configurations; they are not reported as full cases. Actual source j/i/latitude/Ls and finite soil capacity preserved. Partial checkpoints written per completed source until final manifest; no modifications outside Q117 except Python cache generated by imports. 

**Next scientifically material test:** resolve lower/upper phase-bearing convective adjustment with conservative complete parcel transport (gas species, solid stock, H, latent, geometric work), and/or finer split vertical sublayers with local saturation and finite heat source. Test cold/warmer lower trajectories and particle re-sublimation; then coupled radiation w/ particle opacity, mass loading and feedback. Before full season need liquid/solid transport and physical upper heat/mixing bounds. Q105 numerical season previously GO; Q117 bounded finite closed phase GO only. Physical climate and IX remain NO-GO.
