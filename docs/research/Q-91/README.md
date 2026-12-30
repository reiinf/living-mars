# Q-91 — Finite source/radiation/horizontal split sensitivity

**GO bounded 320-cell research, NO-GO weather prediction or IX changes.** Actual Q79 locally gas-safe high horizontal transport, Q66 low control, Q77 finite water/thermal exchange, Q89 spectral LW and original Q83 gray LW. This is the Q85 coupled entry extended by explicit operator scheduling, not separately staged post-processing. Same effective MOLA terrain, GRS conditional accessible ground water and Q59 dry mass; all cases wfrac=.1, actual day300 orbit, initially dry atmosphere at rest, same warm (265.67475 K air/ground) or cold-contact (210 K air, 265.67475 K ground) state as Q85. No new stocks, tuning, or arbitrary heating. Units kg, K, m/s, J. Q89 spectral is **dry CO₂ opacity proxy** on actual moist state: no wet/cloud/dust opacity, no vertical structure, no SW calibration. Q89 table limits and actual pressure guards apply. Surface potential and axial solid-wall reaction are included in conserved extensive energy/J books.

R=actual finite radiation (Q89 or Q83), S=actual finite surface exchange + thermal contact, H=actual terrain horizontal Q79/Q66 including local phase projection. RSH, SRH, HRS each calls each operator for entire macrostep h, RSHSR calls R(h/2) S(h/2) H(h) S(h/2) R(h/2). Both half radiation calls use same macro midpoint actual sun/orbit, so integrated incident and absorbed SW equal unsplit forcing for same h. RSHSR is a *palindromic composition*, not a claim of second-order Strang accuracy: individual source and radiation operations are forward finite/Euler updates; settling/phase/donor limits are nonsmooth; source internal ordering and horizontal adaptive acoustic timesteps persist. HRS is also cyclic with a different end operator, not independent evidence of time convergence.

Independent numerical ledger at every accepted H stage, actual low anchor validated and F=LF on ineligible edge, actual frozen S_A only where valid (whole-step active mixed skipped), separate local phase S_p when defined; no global moist/coupled entropy theorem. Radiation and S each closed local mass/energy/J except computed TOA external energy. All cases record per-macro endpoint, cumulative local budgets, per-stage edge/gate/phase checks. No cloud accuracy claim; high correction only on eligible local gas stencils.

## Reproduction and bounded archive

```bash
cd docs/research/Q-91
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B model.py <case IDs from results.json>
python -B assemble.py
python -B verify.py
python -B sensitivity.py
```

All final raw state and accumulated local fields are deterministic lossless NPZ, separate each case, hash/shape in results. Four representative final macrosteps (warm gray case00, cold gray08, cold spectral09, cold spectral palindromic12) store q/s/wall before and after each actual suboperator, integrated face flux, phase changes, terrain torque and gate/correction ledger. The other raw suboperator arrays are not archived (regenerate using actual model); all step diagnostics and final raw fields available. Verify independently with longdouble extensive D/W/E−TOA/J books, solar geometry, radiation partition, source and horizontal integrated scatter. Q85/Q89 matching baseline checks compare exact q0,s0,q,s,z,wall bitwise. Independent heldout root and column peers check actual entry with partial final macrostep, not inferred from summary. No runtime/Pages physics deployment.

## Actual finite results (1 hour)
| case | LW, composition, h | vapor kg | ice kg | RMS wind m/s |
|--:|--|--:|--:|--:|
|00|warm gray RSH 300|2.194669e13|0|.00660614|
|01|warm spectral RSH 300|2.294289e13|0|.00705026|
|02|warm spectral SRH 300|2.336726e13|0|.00675015|
|03|warm spectral HRS 300|2.294289e13|0|.00610511|
|04|warm spectral RSHSR 300|2.279496e13|0|.00644588|
|08|cold gray RSH 300|1.069240e13|8.327242e12|.01526701|
|09|cold spectral RSH 300|1.069336e13|8.076873e12|.01501947|
|10|cold spectral SRH 300|1.075714e13|8.940596e12|.01454308|
|11|cold spectral HRS 300|1.063922e13|8.131018e12|.01258477|
|12|cold spectral RSHSR 300|1.067770e13|8.259943e12|.01321889|
|13|cold spectral RSH 150|1.067827e13|8.045977e12|.01392742|
|14|cold spectral SRH 150|1.071080e13|8.462570e12|.01369929|
|15|cold spectral RSHSR 150|1.067275e13|8.136295e12|.01305488|
|16|cold spectral RSH 75|1.066795e13|8.033165e12|.01334444|
|19|warm spectral low RSH 300|2.294410e13|0|.00600513|

15 completed configs, five others explicitly not run in results (case18 interrupted before completion, no partial result). No atmospheric/surface liquid in sampled final states. Spectral vs gray at coarse warm +4.54% vapor, +6.72% wind; in cold only +0.009% vapor but −3.01% ice, −1.62% wind. Cold SRH/RSH ice difference +10.69% at 300, +5.18% at150. RSHSR/RSH ice difference +2.27% at300, +1.12% at150. Split arrangement materially changes cloud partition and ground thermal budget; does not establish true cloud quantities. Cold h300→150 successive area-weighted endpoint RMS difference (RSH/SRH/RSHSR): surface T .1323/.2111/.06523 K, W .002304/.003809/.001055 kg/m², vector wind .001182/.001032/.000194 m/s. Symmetric smaller in these metrics but ice global difference RSHSR1.2365e11 versus RSH3.0895e10 kg; not uniformly improved. RSH150→75 area RMS surface T .06410 K, W .001139 kg/m², vector wind .0006122 m/s; successive differences approximately halve, not proof of convergence. Refined 75s reference is a finite endpoint, not truth. RSHSR75 incomplete, no inference for this branch. See sensitivity.json all available pairs, including HRS cyclic difference.

All matched old baselines exact bitwise (Q85 warm/cold high gray, Q89 warm spectral low). 852 accepted suboperators, 384 H stages, frozen entropy checked197/skipped187, separate horizontal phase audit122880 valid/0 negative, 98728 high eligible/74072 low edges, exact zero gate violations and prohibited corrections. Independent archived longdouble global D/W/E−TOA/J ≤9.921e−17 relative; sample source3.141e−16, H3.425e−16, wall2.004e−16; solar direct cumulative6.985e−10 J/m², radiation formula5.821e−11 J/m². Column independent actual cold spectral RSHSR 211s/137s: exact half schedule including partial last 74s, endpoint chains exact, longdouble global ≤8.294e−18, source3.496e−16/H2.915e−16, wall1.107e−16. Root actual heldout cold .07,1577s/211s, 40 subops, ledger2.948e−17, high5688/low1512, S_A8 valid/7 skipped, S_p4800, vapor1.00733e13 ice1.73719e12 wind.00174381. All production cases and heldouts actual frozen source SHA 2d653e9198263b5c02d9cf7c3fa34126cc26199e81e1d84db3a411f6c408d98d. No modification to Q89/Q85/Q79, no canonical use.
