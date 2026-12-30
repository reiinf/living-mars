# Q-89 · Независимая проверка ИК-границ и спектральный отклик суточной погоды

**LM03/08, исследование, IX не меняется.** Q83 uses one gray atmosphere and constant SW partition. The same OLR does not imply the same available ground heat. Q89 compares both boundaries against an independent primary fixed profile and applies actual finite spectral LW to Q83/Q77/Q66; no new climate source.

## Primary data and refusal of thick extrapolation

Takahashi, Hayashi, Hashimoto, Kuramoto, Ishiwatari (2023), JMSJ 101:39–66, [paper](https://doi.org/10.2151/jmsj.2023-003), §5.1/Fig16/S7–10, [data](https://doi.org/10.34474/data.jmsj.21118705), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Published numerical LBL profile, NOT Mars radiometry. Exact unmodified raw NetCDF names aliased: profile.nc=data_Fig16_Mars_temp_h2o_profiles.nc (id37465261); modern-dry-moist.nc=data_FigS07-S08_Mars_006mb_flux.nc (id37465198); 500hPa-dry-moist.nc=data_FigS09-S10_Mars_500mb_flux.nc (id37465201). Raw SHA in benchmark.json, authors attributed, license retained. Nominal modern6hPa actual ground p676.299988Pa, at Ts250K 95.3% CO₂, rest inert N₂, dry case; prescribed profile 101 layers (Q13 adds tiny top extension), air mass mean237.2835K, identical black LW ε=1. Compare exact source boundary watts:

| same prescribed dry profile | OLR W/m² | downward LW at ground W/m² |
|--|--:|--:|
| published LBL |208.043866|39.099981|
| Q83 gray, air mass mean |216.999522|19.375572|
| actual Q13 spectral, one slab |214.046520|31.642766|
| actual Q13 spectral, 102 layers |207.730025|38.995738|

The near agreement for 102 layers is cross-model not observational validation, top ~2.97% air mass low-pressure table clamped. Source U_surface221.457 vs Q13 exact σ250⁴221.499 (source finite spectral bounds). One slab still errors +6.003/−7.457; gray OLR error+8.956 disguises ground error−19.724. Equivalent passive gray α=(U+D−OLR)/U=.237126, emitting Te232.218K vs air mass mean237.284; cannot infer both solely from OLR. At 500hPa dry source down118.307/OLR132.969 and α=.933794 Te217.414K > mass mean205.065; moist down181.618/OLR114.284 yields α=1.30405, impossible single passive isothermal gray slab to reproduce both boundaries. Q13 one-slab midpoint ~250mbar and full max500.353 exceed200mbar table → explicitly rejected. Source SW air fraction of net ASR dry modern1.43%, moist1.63%, dry500hPa11.82%, moist18.70%; constant Q83 8% not calibrated; held fixed in experiment to isolate LW. No direct source interpolation to current IX range. Literature caution: Ozak et al. (2016) DOI10.1002/2015JE004871 original line-mixing −15K correction is invalid due accidental air-broadening; authors' reply DOI10.1002/2017JE005389 confirms self-broadening corrected effect ~−2K vs χ-factor. Neither is gray calibration or real Mars validation.

## Actual finite spectral stand

Existing Q13 compressed HITRAN2024 rank table, 232 gas k nodes, bands400–1800 cm⁻¹ (outside transparent assumption), T120–320K and effective midlayer P.2–200mbar. Read only opacity.json (no raw lines). Vectorized exact NumPy port of actual non-gray.mjs one-slab: bilinear logκ on logP,T, same 8-point Planck band integrals and integer-K interpolation, τ=κN, absorptance−expm1(−1.66τ), same ε=.96 as Q83 reflection, LW energy partition sum=−OLR. Dry pressure proxy p=gD, pc=xCO₂ p with Q59 homogeneous x, mean dry molar mass42.4862g/mol; no moist broadening or water opacity. Runtime fails outside table midpoint or T, no interpolation beyond domain. Q83 gray raw pc capped100mbar vs Q13 midlayer table interpolation without raw100 cap: differences include pressure dependence/cap as well as spectral form. No CIA, line mixing, CO₂ clouds/dust. Q13 earlier independent TES warm directional radiance at6mbar only (not TOA thick confidence). Q83 320 actual MOLA/GRS bank (hypothetical access), identical finite dry gas and ground water stocks, no initial atmospheric water or wind. Actual Q13 replaces LW only; Q83 SW photons, actual Q77 source, Q45 exchange, Q66 dynamics and wall torque unchanged. No arbitrary heat/polar reservoir. 3h actual day300 rotator sampled 35 dawn +35 dusk, 125 both-end/all-sampled daytime and125 all-sampled dark; not full sol/climate.

## Actual response

At 1h spectral vapor2.29441e13kg (+4.54%) RMS .00600513m/s (+6.87%) vs Q83 gray2.19479e13/.0056193; day/dark ground255.910/248.438K vs254.958/247.353K, net TOA−8.52034e19J vs−8.38514e19, avg OLR259.188 vs256.597W/m². At 3h spectral vapor4.29529e13kg (+8.156%) vs gray3.97140e13, RMS.0417801 (+8.282%) vs .0385845; spectral surface232.791–275.506K vs230.392–271.671; day-lit/dark mean249.2915/235.5485 vs247.3414/232.9333; air264.8004–265.3086 vs264.9471–265.3837. TOA net−2.32834e20 vs−2.22888e20J and avg OLR244.595 vs238.241 W/m². Surface warmer while greater outgoing energy/air cooling: internal LW partition distinct, not simple greenhouse warming. No atmospheric ice/liquid or surface liquid during sampled macrostep trajectories; ground temperature alone does not imply an open pond.

## Reproduction

```bash
cd docs/research/Q-89
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B benchmark.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B model.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B verify.py
```

Primary NetCDF and 32 independent non-tabulated parity inputs vs actual Q13 Node, max3.411e−13W/m². Separate 8 parity controls incl transparent pc=0 and eps.31/1 max2.843e−13; transparent exact energy. Actual Q83 finite operator and deterministic per-case lossless NPZ≤800k, checkpoints; independent D/W/E/J and SW/TOA, guard tests. No browser/runtime IX change. GO bounded radiation operator research; NO-GO thick atmosphere/climate/weather prediction, no physical parameter tuning on an OLR target. Fundamental next: validated pressure/T/composition-dependent opacity incl CIA self-broadening, vertical energy structure Q67, SW/ice/dust effects and independent actual observations.

Step refinement 3 h dt300→150s: vapor4.29529e13→4.26587e13kg (−.685%), RMS .0417801→.0413633m/s (−1.00%), net TOA−2.32834e20→−2.32708e20J; not a convergence theorem. Four cases, 84 lossless arrays, 12 source hashes and 5 rejected domain controls; independent global D/W/E/J ≤8.1245e−17 relative, solar2.043e−9 and partition2.562e−9J/m², exact same initial state and matching SW per same step. Root independent transparent 3 cases exactly zero gas absorption and exact surface loss; actual 211s/137s cold contact heldout ledger≤6.269e−18, no atmospheric ice at this short endpoint, vapor2.43679e12kg, RMS wind5.31044e−5m/s. See [verification](verification.json), [root-qa.py](root-qa.py) and [root-qa.json](root-qa.json).
