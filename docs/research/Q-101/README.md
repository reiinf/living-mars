# Q-101 · Влага в двух слоях: сопряжение спектрального тепла и подвижной гидростатики

**LM08, исследование, IX не меняется.** Bridge actual Q95 dry two-layer spectral heat, Q84 hydrostatic rest stocks, Q62/Q67 actual local finite moist column/Q49 phase and Q45 ground. Q66 q8 layout retained (σ,mxyz,H+KE,W,V,L, I=W−V−L); all horizontal momenta zero here. Not two separate one-layer sphere solves: actual common surface/upper interface pressure Pi=gσ_upper, Pbottom=g(σ_l+σ_u), finite coupled donor/phase/pressure, common moving geometry. No horizontal PDE/torque or claim of Q95 rotating moist GCM; when horizontal coupling continues, Q66 shared flux must be extended with paired interface ±Pi h, pressure work and phase solve, not independently applied to each layer's energy.

## Physical ledger and source

Representative base pressure Q62/Q55 adapter: actual overburden P_j used in Q49 stable water-vapor/ice/liquid enthalpy projection, not separate layer gσ proxy. Isothermal, uniformly mixed co-moving condensate weight, not resolved vertical saturation profile or cloud microphysics. Gas pressure integral A=(R_d D+R_v V)T, scale=A/(gσ), lower h=scale_l ln(Pbottom/Pi). U=H−A, G=A+[-Pi h,+Pi h]+gzσ, total E=H+gzσ±Pi h. At fixed stock incoming radiation/heat changes H and phase, hence h; exact moving work W=PmidΔh, mass-potential Φ=hmidΔPi, Δ(Pi h)=W+Φ; layer E changes ΔH±(W+Φ)+gzΔσ. Q62 actual equal-mass counterexchange, finite sampled donor condensate fall, phase projection recalculates both layers with revised overburden; no added second m g Δz heat. Q45 ground exchange held actual lower overburden, then both layers reproject at new pressure. Ground finite surface/deep capacities4e4/2e5, sensible.2, conductive.5 W/m²/K as Q95/Q77; transfer uses existing phase/enthalpy, not arbitrary new heat. No gravity/energy datum injection. External budget only ASR−OLR.

Dry optical limit directly calls actual Q95 layers_lw; trace moist extension uses same actual Q13 rank-table τ, Planck, reflectivity ε=.96 and layer radiative flux network, actual total-weight pressure midpoints (including co-moving condensate), gas molar CO₂ fraction x_dry R_dD/(R_dD+R_vV) for inherited air/self broadening approximation, and dry finite molecule count x_dry D NA/M_mean. Total W/D≤1% guard, not wet/thick validation; water/cloud/dust opacity, CIA/line mixing absent. Q89 modern primary source limits and 500hPa rejected domain unchanged; no new thick calibration. Q95/Q83 same rotating actual Q11 solar and conditional SW .08 air allocated by dry mass/.92 ground, no new SW calibration. Actual opacity midpoint ~15.66–103.92mbar inside table, no extrapolation.

## Finite sample and controls

Dry source-only parity on all 320 actual Q84 rest cells against Q95 heat, no horizontal step. Moist runs on 17 predeclared actual mesh cells selected by extrema dry/water/support/latitude/daylit + fixed RNG, area7.44472352e12m² (~5.14% of sphere), dry mass2.55015655e16kg; Q53 GRS coefficient×0.5m×1600×10% hypothetical accessible water=1.827311552e13kg; unsupported cells zero. Not measured ice/free water or a global extrapolation. Warm initial Tl265.675/Tu280K, cold upper210K, finite initial thermal disequilibrium; unseeded atmosphere W=0, conditional seeded comparator reassigns half of **same** accessible bank to upper layer at stable initial T and P (mostly ice), ground stock correspondingly reduced, no new stock. Rates mix/fall1e−4s⁻¹, k=3e−7, settle1e−5 conditional, not empirical weather. 1h dt300, zero-fall control and half dt150. Peak upper ice field means maximum **post-step** stored value, not initial.

| same sampled area, 1h | lower/upper vapor 10¹²kg | upper ice 10¹²kg | upper→lower ice fall 10¹²kg | surface water 10¹²kg | interface shift m |
|--|--|--:|--:|--:|--|
| warm unseeded |1.12323/.070983|0|0|17.07890|+76.975..130.511|
| cold unseeded |1.09958/.069909|0|0|17.10363|−531.531..−330.047|
| cold half-bank seed |5.05256/2.91093|2.28842|1.81992|8.02121|−603.726..−364.080|
| same seed, fall off |3.67050/2.94449|3.64810|0|8.01002|−580.172..−364.080|
| same seed, dt150 |5.04785/2.90204|2.28975|1.85476|8.03347|−601.198..−363.575|

All initial seeded upper ice8.64255e12kg finite. Cold unseeded upper air warms to224.48..226.27K from210 due conditional mix, no cloud formation despite moisture transfer. Seeded upper ice falls internally, lower final ice/liquid0 and ground settle0; reevaporation, not snowfall. Fall off retains +59.4% upper ice, lower vapor−27.35%. Active seeded vert W−1.05218e19J, Φ−1.29406e17J over selected area, rad W−2.54842e17 and ground W+4.96291e16; all exact paired ledger, no artificial fall heat. Pressure changes solved by actual mass; no actual weather forecast. All endpoints surface T<273K and no liquid. Conditional thermal/transport sensitivity only. dt half fall changes +1.91%, upper ice +.0582%; no convergence theorem.

## QA

Actual dry one-step parity all320: air/surface5.69e−14K, deeper exact, layer heat2.12e−11J/m², work3.48e−8; separate optical independent SciPy interpolation and explicit up/down network 8 actual cells ≤1.137e−13W/m², dry exact Q95 and tiny water1e−10kg/m² continuity≤3.98e−13. Independent actual 137s dt79→58, seed25%, mix3e−5/fall2e−4/k1.5e−7/settle2e−5: global dry/W exact, E−TOA2.7911e−16, local E3.043e−7J/m², interface1.318e−7, finite upper fall1.09417e11kg; no liquid. Actual Q62 pressure pulse max-bank cell120 25.6001574kg/m² finite lower parcel: Pb unchanged, Pi+94.9765839Pa=g parcel, h−411.036m, total H1.49e−8J/m², water0, dry2.274e−13, W−1.33110e6 and Φ+1.81779e6J/m², paired E1.514e−8. No added arbitrary pressure/energy.

Five actual archives,175 arrays,12 source hashes. Independent physical local layer E≤2.63e−7 J/m², dry mass3.19e−12kg/m², water1.34e−15, net global E≤8.15e−17, ground E2.71e−8, vertical mass3.31e−12, radiation2.64e−10J/m², saturation1.27e−15Pa. Root separate actual cell242 cold205K, .31 finite bank seed, 167s three intervals71/59/37 varied lighting, upper ice1.35049→1.31142kg/m², fall.033313, independent total ledger4.66e−16 and interface5.34e−8 J/m² ([root-qa.json](root-qa.json)). Exact deterministic per-case NPZ (<800KB) and independent physical local layer E, saturation, mass/TOA archive QA.

```bash
cd docs/research/Q-101
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B model.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B verify.py
```

GO bounded coupled vertical reference; NO-GO horizontal moist two-layer atmosphere, real precipitation/thick opacity/weather, IX. Next step shared moist two-layer horizontal flux with actual gas pressure integral, paired work, angular and ground/phase flux ledger; don't fuse two separate Q66 solves.
