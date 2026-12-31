# Q-157 — global variable-gas kinetic continuation beyond the 35µm radius guard

**Research-only numerical bridge.** Actual Q151 full-sphere transport transaction with one privately substituted radius/drag evaluator. Q146 prognostic V/I, actual six IX dry species, Q121 variable R/cp horizontal/vertical geometry, actual Q45 finite ground transfer, Q137 activation/growth, and finite Q138/Q139 number remain. No instant atmospheric stable-phase projection or additional mass/energy/nuclei. Actual Q133 clear-gas optics only, with true independent CO2 molecule column and effective pressure rank. Q144 coupled column_flux itself admits r<=35µm and uses fixed-mixture gas tau; standalone Mie can go higher but not this coupled path. No extrapolated cloud radiation or duplicate Q150 broadband calculation. Cloud optics/cold ice shape/drag empirical validation and IX transfer NO-GO.

## Variable-gas drag property model
Actual dry species column masses give R_d=ΣCi Ri/ΣCi, cp_d=ΣCi cpi/ΣCi. Include actual **vapour** in gas mass and caloric sum, exclude condensed ice: R_g=(ΣCi Ri+Rv V)/(ΣCi+V); cp_g=(ΣCi cpi+cpv V)/(ΣCi+V). Layer-base pressure is actual supported loading Q121 hydrostatic geometry; gas density rho=P/(R_g T). Use true mixture gamma=cp_g/(cp_g-R_g) for sound speed, lambda=mu/P sqrt(pi R_g T/2) for conditional mean-free-path. Viscosity is still actual Q107 dilute pure CO2 NIST correlation, **not** known mixture viscosity. Explicit conditional admission: dry CO2 mole .88–.98, no unidentified other, all dry mole fractions within Q127 envelope, vapour mole <=.01, R_g within 5% reference R, positive cp_g>R_g. Actual tested CO2 ~.885–.896; .88 is only a numerical scenario admission, not calibration. Outside envelope rejects; no composition clipping. The exact Q155 Loth mobility/slip normalized root solves finite terminal force with this density and mean free path. Kn here radius convention inherited Q107; KnD diameter convention used in Loth formula. Guard T155–310K, P20–20000Pa, minimum r=.1µm, Kn_d<=1, Re<=10, Ma<=.01; no arbitrary upper radius. No high-Kn/free molecular continuation. Terminal time diagnostic from Q155, no resolved fall acceleration. Use actual Q151 upper/lower geometry factors and donor ice H+horizontal KE/momentum, count moves proportionally to withdrawn ice; ground sink finite. Q146 tiny orphan threshold <=1e-12kg/m² remains explicit with no invented count, immobile orphan residual; larger unsupported ice fails.

## Matched full320-cell test
Actual Q146 age158.84863 above-threshold conditional seed and same separate Q101 finite bank (not actual IX atmospheric water), original heterogeneous dry species. Exact source opening and original Q83 forcing records for first 200s, extended to 500s at100s. Paired Q151 fixed 3µm rate and no-nucleus finite/fixed controls; original Q151 dynamic branch reproduced transactional rejection.

| At time | Original Q151 dynamic | New variable-gas finite Re |
|---|---|---|
|100s|28.5179165µm accepted|same physical state exactly|
|200s|37.6809127µm at cell257 upper, rejected input unchanged|37.6809113µm same cell/layer accepted|
|300/400/500s|not computed|44.5663/50.2419/55.1151µm accepted|

At actual new 200s formerly rejected candidate: T213.221413K, pressure4699.908403Pa, R_g196.014674J/kg/K, cp_g769.236716J/kg/K, rho0.112452727kg/m³, viscosity1.078684e-5Pa s, v0.0988885657m/s, Re0.07769144, Kn_d0.007803207, Mach0.000417559, relaxation0.026202916s; force balance within roundoff. At500s maximum radius55.11514µm, across all finite steps max Re=.2346151, Mach=.000862676, Kn_d=.198326, terminal relaxation=.0531671s, force residual1.34e-15. R_g ~195.323–196.096, distinct from fixed pure CO2. Global evolution not fitted to previous rejection.

Over identical500s:
- New finite-Re upper-to-lower ice transfer37,547,316kg vs fixed274,423kg (~136.8×).
- Ice crossing ground58,423.678kg vs fixed178.032kg (~328.2×); ground count4.311424e14 vs2.907134e12.
- Final suspended ice22,288,307,949kg vs22,346,683,883kg. These numbers reflect artificial finite stress bank and kinetic source, not a meteorological forecast, nor surviving snow mass. Ground water may evaporate; lineage not tracked.
- Zero-nuclei pair exact throughout 500s: no ice, count, settling. Total dry species/water/energy/absolute J/number conserved. 21 accepted full320-cell stages plus one legacy rejection.

## Artifacts and replay
cross35.npz holds the actual newly accepted 200s state and terminal diagnostics. Other sampled archives only last stage of each trajectory (six NPZ total), complete hashes/digests and exact forcing records in results. Independent QA replays accepted and rejected candidates from exact upstream opening, checks independently solved dimensional terminal force, true variable density/gamma/Kn/rate, actual donor H+KE, phase/number and all species face packets, local and global stock/TOA/terrain budgets. Explicit mixture and dimensionless counterexamples fail closed. No mutation of original models, no IX or runtime change.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B experiment.py
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B verify.py

Final independent replay: 2,986,493 assertions, seven additional explicit scope rejections and the actual legacy rejection. Maximum local ground energy cancellation discrepancy 1.68977e-7 J/m² on ~1e9 J/m² operands, bounded by 8 ulps of originals plus 1e-8 J/m²; conserved global relative residual <=3.56e-17, number <=1.67e-17. Maximum sampled orphan ice 9.60948e-13 kg/m², unchanged and immobile under Q146 threshold. Package 12 files, ~2.84MB aggregate, max individual NPZ656026B, all source hashes verified.
