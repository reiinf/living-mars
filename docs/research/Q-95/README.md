# Q-95 · Два сухих слоя: спектральное тепло, движущаяся граница и вращающийся ветер

**LM08/03, исследование, IX не изменён.** Actual Q84 dry rotating two-layer sphere, Q89/Q13 actual non-gray table, Q83 actual Q11 solar; not Q91 moist sphere, no interlayer mass exchange/cloud/water/salt. Real Q59 MOLA coarse elevations, total dry inventory4.609e17kg normalized once via Q84 hydrostatic rest; actual Q84 geometry (not exact Q59 local masses), lower global fraction .7304138, upper .2695862, Pground6492–17910Pa, Pi3180.442Pa common. Tl265.67475/Tu280K is finite conditional stratified/inverted initial thermal state, no prescribed wind. Ground/deeper slab finite capacities4e4/2e5J/m²/K, initial same Tl, Q77 sensible .2 and conduction .5W/m²/K; no H₂O/phase, no geothermal heat. Dry photons only.

## Primary profile and exact spectral transfer

Reuse Q89 [Takahashi et al. 2023](https://doi.org/10.2151/jmsj.2023-003) fixed clear-sky LBL model source, [data CC BY4.0](https://doi.org/10.34474/data.jmsj.21118705), raw profile.nc and dry flux files already documented/hashed in [Q89](../Q-89/README.md). Modern actual p676.3Pa, Ts250, 95.3%CO₂, prescribed vertical T(p); same black LW. Predeclared pressure fractions .25/.5/.75 and Q84 global .730414; exact pressure-mass weighted T each layer, no fitting. Source modern down39.099981/OLR208.043866W/m². Q89 single spectral down31.642766/OLR214.046520; actual Q95 two-layer at geometry fraction down35.460614/OLR210.330407 (Tl243.128938/Tu221.445990): narrower errors but not full source. Other splits down37.364608/36.780687/35.305799 and OLR212.902648/211.592735/210.226165, tradeoff. Q89 102 layers down38.995738/OLR207.730025 with low-pressure clamp2.97% air mass; all 2-layer source samples no clamps. Independent cross-model fixed profile, not direct observations. 500hPa profile outside Q13 layer-midpoint range → rejected, no extrapolation. Q89 source moisture/SW and Ozak self-broadening correction caveats unchanged.

Actual Q13 compact HITRAN2024 rank nodes (232 gas groups, 400–1800 cm⁻¹, outside transparent), T120–320K/midP.2–200mbar. Per actual layer stock(s_j), homogeneous Q59 xCO₂ .89049266, mean dry molar mass42.4862g/mol, use pbottom=gΣs, pi=g s_upper, midpoints (pb+pi)/2 and pi/2, effective self/air correction inherited Q13, N_j=xCO₂ s_j NA/M/1e4. τ=κN, a=1−exp(−1.66τ). Actual 2-layer up/down flux network with absorption/emission and surface reflection ε=.96; sum LW heat equals −OLR. No CIA, line mixing, CO₂ clouds/dust or moisture; Q13 earlier TES directional radiance modern only. Q83 actual orbit day300 and instantaneous cell-center sun, 3h 35 dawn+35 dusk (approx sampled), no flux rescale. Conditional SW .08 ASR to air by dry mass (not source calibrated), .92 to ground; no slope/shadow, no photon momentum. Dry no-source baseline skips all radiation/contact to match actual Q84 exactly.

## Moving work and rotating frame

Q84 physical rotating-frame E_j=H_j+KE_j+gzs_j+[-Pi h,+Pi h], h=RT_l/g log(pb/pi); H=cpσT. External and internal heat gives finite H increments Q_l,Q_u at fixed stocks/j, T'=T+Q/(cpσ). pi unchanged, source interface pressure work W_src=pi(h'−h), hence ΔE_l=Q_l−W_src and ΔE_u=Q_u+W_src; no duplicate energy or use cv. Actual Q84 dynamic step then separately computes W_dyn at moving mass and pressure. Archive both works separately, ground H/cond signed internal, no extra terrain potential; total rotating E+ground closes to ASR−OLR. Inertial E=E_rot+ΩJ_abs, stationary substrate inertial work Ωτ_terrain, opposite interface torque internal. No artificial angular correction or centrifugal duplicate. Finite dry ground contributes thermal energy only, not atmosphere mass/J.

## Results actual 320 cells, 3h

| case | RMS lower/upper m/s | ground min–max K | interface shift m | TOA net J |
|--|--|--|--|--|
| no-source |1.62e−13/2.01e−13|265.675|≈0|0|
| spectral dt100s |.0310995/.0952852|238.292–292.425|−19.572..+19.656|−2.8733304e20|
| spectral dt50s |.0310332/.0950267|238.330–292.386|−19.565..+19.640|−2.8727166e20|

Wind generated from initially hydrostatic rest by heat/pressure changes. dt half temporal RMS change −.213/−.271%; no spatial order or full-sol validation. Nominal lit/dark ground means262.175/239.777K; lower/upper area mean air ΔT−.1201/−2.0225K. Mean ASR95.85465/OLR279.41040W/m² (warm inverted thermal state, not climate equilibrium). Layer H source−2.70369e19/−1.84708e20J; ground/deeper−7.01501e19/−5.43825e18; W_src−3.56440e18, W_dyn−1.42311e16J (negative compression transfers lower +, upper −). Terrain torque+1.91814e20Nms and paired interface ±1.59577e17; inertial terrain work+1.35958e16J. Effective opacity midpoint15.6553–103.889mbar, all table within bounds but not thick empirical calibration. Ground >273K is dry slab, not liquid water. No observed winds or weather forecast.

## QA and reproduction

```bash
cd docs/research/Q-95
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B benchmark.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B model.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B verify.py
```

Actual Q84 baseline 10800/100 s bitwise same s/T/u packed (exact, not approximate); 1280 negative Ω 137s dt37 remainder and +100km terrain gauge Δσ4.55e−13, ΔT9.66e−13, Δu1.10e−13, ΔTs5.69e−14, Td exact, TOA rel1.30e−16; total E−TOA1.83e−16 and J5.86e−18. Independent 32 Node parity cases ≤4.55e−13W/m² plus 24 additional two-layer non-tabulated x=0/.91/1, ε=.35/.42/1 parity against actual Q13 Node3.98e−13W/m², TOA≤2.28e−13. Independent archive63 arrays/10 source hashes, mass5.31e−17, physical E8.22e−17, per-layer E/work9.59e−17, ground2.57e−18, J3.22e−17, inertial energy6.42e−17, cumulative radiative partition5.71e−9J/m². Root direct negative-Ω nondivisible 137s/37s heldout [QA](root-qa.json): mass4.70e−18, individual E1.15e−17, total E1.74e−17, J5.78e−18, inertial1.57e−17; independent source/dynamic work −2.2533e16/−4.5366e11J. Source-disabled exact Q84 control separately established. Per-case deterministic compressed NPZ<800KB, no live/browser test. GO bounded reference two-layer radiative operator only; NO-GO moist coupled GCM, real climate, canonical IX. Need actual cloud/mass transfer and validated thick spectroscopy, multi-layer SW/temperature structure and observed forcing.
