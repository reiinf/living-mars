# Q-115 · Переменная смесь сухих газов: EOS, давление, конечная работа и состав

**LM08. Research only; IX unchanged.** Actual read-only [Q103](../Q-103/README.md) canonical constituent stocks, [Q109](../Q-109/README.md) common two-layer pressure-coordinate init, [Q113](../Q-113/README.md) constituent transport and [Q84](../Q-84/README.md) shared geometry/pressure/rotation. Q113 deliberately kept R fixed; Q115 extends it to composition-dependent pressure integral and energy. This is a new bounded dry extension, not a claim that Q84 is already variable-mixture, or a full moist weather model.

## Finite mixture and conditional caloric model

Six IX column constituents C_i in kg/m²; molar masses from actual src/atmosphere.js and Q103: CO₂44.0095, N₂28.0134, Ar39.948, O₂31.9988, CO28.0101, other40 g/mol. The latter is merely an unresolved bookkeeping proxy, zero on actual used snapshots; model rejects any nonzero other rather than assign an unknown caloric property. Existing gas rearranged only, not made or destroyed; no chemistry, diffusion, water source, vertical exchange, degassing, heating or O₂ intervention.

R_i=R*/M_i. Calorically perfect **conditional** cp_i/R_i=(4,3.5,2.5,3.5,3.5) identified species: 3.5 ideal rigid diatom and 2.5 ideal monatomic equipartition, CO₂ 4 as an illustrative effective vibration-bearing proxy, not a verified primary heat-capacity fit. Explicit sensitivity spanning CO₂ factors 3.5/4/4.5, without asserting these bound all real temperatures/pressures. This is not a measured thermochemical reference, excludes cp(T), nonideal EOS, vibrational nonequilibrium, phase and chemical heat. Restrict numerical temperature 155–310K as inherited Q84, reject all unsupported states; future empirical coefficient fit remains necessary.

Define σ=ΣC_i, A_R=ΣR_i C_i, C_P=Σcp_i C_i. R_mix=A_R/σ, cp_mix=C_P/σ. Common Pb=g(σ_l+σ_u), Pi=gσ_u, h=(A_R,l/(gσ_l))*T_l ln(Pb/Pi). Integrated layer pressure Π=A_R T; H=C_P T, K=σ|u|²/2; E=H+K+g z σ ± Pi h (minus lower, plus upper). Energy convention same as Q84. Use **actual Q84/Q78/Q73** geometric forces, transport, scatter, arc torque, absolute J functions; same one common mass/pressure/advective E face algorithm as Q84, generalized here rather than calling unchanged Q84.step and pretending it supports nonuniform R/cp. Actual Q113 split_once consumes these very same signed F once, with donor mass not mole fractions and all species aggregate bounded. Q115 rejects mismatched total mass, no post-normalization. E flux uses donor's actual E (thus its own mixture enthalpy) plus original Q84 face pressure term. The pressure force includes actual local Π, common top/interface/ground pressures and terrain. After transport, compute new A_R,C_P and solve the paired midpoint work together with the new mixture; never retain old fixed R in the interface energy solve. Same lower solve as Q84 with β=R_mix,l/g ln(Pb/Pi), C_P,l replacing σ cp, upper temperature receives opposite interface W. Absolute J/terrain torque and E_in=E_rot+ΩJ preserved. This is bounded finite numerical accounting, not an entropy theorem or generally well-balanced reconstruction.

## Discriminating initial states and physical limitations

Use actual Q109 current effective terrain and 5km above max-z interface (not observed vertical profile), actual dry constituent stock and uniform T_IX. Redistribute indigenous gases with actual Q113 conservative initializer: finite N₂/Ar/O₂/CO variations .06/.04/.70/.15 of their own availability, opposite CO₂, conserving cell total σ and every global layer species separately. No global T inference from O₂, no new gas. Variable current R_mix spans195.322564–196.088490 vs homogeneous195.704690 J/kg/K, cp_mix767.312275–769.342055 vs homogeneous768.349334. At same temperature, initial column pressure integrals now differ with composition. **Do not assume Q109 fixed-R hydrostatic reference is still steady**. Under these conditional initial gradients and heat model, actual dry motion occurs (not observed winds or validated spatial segregation). Compared to uniform composition the same T/σ/u and per-layer global stocks also give opening total E equal within float roundoff (9.50245028343e22 J); a genuine discriminating feedback on previously passive same-energy matched fields.

Construct independent analytic alternative equilibrium at local T=T_IX R_ref/R_mix so RT everywhere identical to original. This is mathematical rest, not canonical temperature or equal-energy perturbation; it changes opening E by +4.15673e16J, T266.08853–267.13196K instead of266.61036. Shows a bounded well-balanced family exists, but forcing that T daily would be fabricating heat. A general variable-mixture stratified balancing reference is unresolved; refuse to mix the fixed-R reference with arbitrary variable composition and call it equilibrium.

## Actual full MOLA mesh results

9 actual 320-cell runs, no source terms. Initial rest unless stated; current age158.8486302083; heldout137.125, nondivisible 217s with71/71/71/4; no weather interpretation. The true equal-coefficients limit deliberately uses same R and cp for every constituent (still distinct finite species), current nonzero initial velocity (Q113 U8.5 and −5.1) and compares actual Q84.run final state with Q115. Agreement to float-ordering roundoff σ1.819e−12kg/m², T5.116e−13K, velocity1.492e−13m/s. Not bitwise claim.

| scenario | seconds / dt | RMS lower/upper wind m/s |
|--|--|--|
| genesis uniform |600/100|4.71e−15/8.74e−15|
| current uniform |600/100|6.75e−15/1.20e−14|
| current heterogeneous same T |600/100|.0080273116/.0298365871|
| current heterogeneous matched RT (different energy) |600/100|7.67e−15/1.65e−14|
| equal-gas moving Q84 limit |600/100|4.95444/2.97361|
| same heterogeneous same T dt half |600/50|.0080274728/.0298385272|
| heterogeneous heldout age137.125 |217/71|.002902388/.010712435|
| same heterogeneous cp_CO2/R=3.5 |600/100|.008026796/.029835090|
| same heterogeneous cp_CO2/R=4.5 |600/100|.008027722/.029837780|

Current heterogeneous max initial force path residual 54747.6 Pa·m vs matched RT <=8.61e−8 (Π in Pa·m); T evolves266.60911–266.61146K. Different heat-capacity proxies change opening thermal energy (8.40306e22/9.50245e22/1.06018e23J) but short motion weakly sensitive here; does not justify proxy accuracy or energy comparability across caloric models. dt half upper change0.0065%; only one refinement, not convergence theorem. Current 600s actual MOLA pair from final accepted step: layer upper edge286 cell181→183, z_eff −4601.976/−4837.791m, signed mass6.00748197e7kg/s, 100s packet6.00748197e9kg total including 42780.34kg O₂, signed energy1.82211772e15J, fraction donor1.12111e−5. Large values reflect large planetary cells, not local river or gas release. This is isolated packet audit extracted from actual mesh step (not independent closed two-cell flow forecast); same packet leaves donor/enters receiver, exact pair species/energy algebra, other zero.

## Audit / decision

Independent verifier replays 9 archived cases using a positive retained donor + incoming packet operator (not original signed split), separate stage mass, stage local E from shared FE and antisymmetric moving work, reconstruct end state from species R/cp, E and absolute J/terrain torque and actual isolated MOLA pair. 417 checks; independent canonical species3.36e−16, per-layer species2.17e−17, common face species8.52e−16, stage replay6.30e−16, paired work5.35e−16, global E7.57e−17, absolute J2.14e−17, inertial energy6.37e−17 relative; interface torque pair exactly zero. Four actual rejected invalid controls (bad dt, acoustic overstep, unsupported temperature, nonzero unknown other). 27 deterministic lossless NPZ split state/flux/stage; largest637385 bytes <800KB; source and archive SHA recorded. No claim mobile runtime.

**GO:** bounded dry variable-mixture interface and finite constituent/EOS feedback, current same-energy composition sensitivity, exact-limit Q84 roundoff parity, explicit restricted alternative equilibrium. **NO-GO:** atmospheric physical validation, primary empirical cp(T), arbitrary variable-mixture equilibrium/entropy, species thermal separation or vertical profile, moist/cloud/chemical/radiation mixture feedback, real weather or IX update. Next fit/calibrate temperature-dependent species enthalpy reference and phase/mixture EOS; verify pressure force and entropy for genuinely stratified/nonuniform mixtures and vertical exchange; only then couple to common-moist solver. Do not select temperature or redistribution in canon to preserve O₂. Existing IX remains intact.

Reproduce from repo root:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B docs/research/Q-115/model.py
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B docs/research/Q-115/verify.py

