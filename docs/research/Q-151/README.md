# Q-151 — variable-species kinetic atmosphere with conditional particle-size-dependent settling

Research-only extension of actual Q146 frozen prognostic V/I, Q121 variable dry species EOS and finite shared mass/energy/absolute J transport. Actual Q127/Q45 surface exchange retains equilibrium surface but frozen air phases. Q133 clear-gas optics intentionally ignores cloud opacity and dust; not Q150 broadband and not empirically validated. Actual Q138/Q137 finite kinetic activation/growth only changes V/I at the end of the physical operator sequence. No instant stable Q49 phase adjustment.

Like Q145, compute outer ice-mantled particle radius from actual I and active count (0.8µm core, spherical 917 kg/m³ ice). Recompute after mixing (for upper fall), after heat (for lower ground settlement), before and after microphysics. Use actual variable-mixture temperature, base pressure and mass-height factors (ΣCi Ri, ΣCi cp_i and actual vapour), but original Q107 pure-CO2 viscosity/slip/low-Re/Mach proxy. Reject |R_dry/R_reference−1|>5% in an ice-bearing cell. This is bounded numerical sensitivity, not experimentally validated mixture viscosity. Actual finite packet withdrawal 1−exp(−rate dt) carries donor ice enthalpy plus kinetic energy and momentum; active count follows same fraction. Ground count stays in a finite immobile sink; no resuspension. Horizontal face transport shares exact Q121 bulk mass donor and species separately. Empty active cores are recycled only when ice is exactly zero. The inherited Q146 deactivation tolerance can leave positive residual ice with no active core <=1e-12 kg/m² (not necessarily floating-point roundoff). It is archived as orphanIce and left intact/immobile (no particle invented or water erased); greater mass is rejected. Independent replay found up to 8.1935e-13 kg/m² in the held trajectory, an explicit unresolved microphysics bookkeeping limitation. Fixed control retains prescribed 3µm rate except this tiny orphan guard, which alters archived q by only ~8.7e-19 and s by ~1.15e-11 in held case (dry/species and counts exact).

Dynamic radius must satisfy Q107 0.1–35µm, 155–310K, 20–20000Pa, Re/Mach guards. Check endpoint as well as operator inputs. An out-of-domain candidate is rejected transactionally; no radius clipping, no extrapolated drag, no partial advancement. No extra dust mass/enthalpy/opacity; Q146 1ppm hypothetical core dilution guard retained. Causal radius growth is conditional on artificial finite nucleus and seed scenarios, not actual Martian cloud predictions.

## Matched full320-cell experiments
Actual Q146 openings/durations, including heterogeneous dry IX stocks at ages137.125 and158.84863; inherited finite Q101 bank and finite artificial vapour seed, no new water or energy. Six trajectories, fixed versus dynamic for each. Held 0.05 accommodation (67+67+39s):
- Fixed fall 2185.2027kg, dynamic 35153.5467kg (~16.1×); fixed surface ice settlement 0.572498kg versus8.286844kg (~14.47×).
- Final suspended ice 718090708.47kg versus718030008.37kg; radii up to 18.9815µm.
- Ground count fixed 3.02677e11, dynamic 1.84706e12. These are model-wide totals; not modern observations.
- Actual heterogeneous R_dry 195.3038–196.0674 J/kg/K, cp_dry 767.263–769.287 J/kg/K. All shared physical ledgers and number conserved at numerical precision.

Above-threshold fast pair: both accept 100s identically, max 28.5179µm. Fixed 200s control continues (diagnosed max radius 37.6808µm but uses conditional fixed drag); dynamic next candidate fails at postmicro cell257 upper, r=37.6809127µm, T213.2214K,P4699.9084Pa; previous accepted state unchanged. This is a genuine nonlinear coupling limitation, not a forecast or a reason to clip radius. Zero-nucleus fixed/dynamic pair at 200s exactly match, zero ice/count/settlement. 13 accepted full320-cell stages plus one rejected candidate.

## Artifacts
Results include exact upstream stage hashes, per-stage physical digests, guarded failure and per-stage weighted flux totals. Only final accepted stage per trajectory archived (6 sampled NPZ, no all-step replication); every stage replays from upstream Q146 opening and exact record. Independent verifier replays all accepted and rejected candidates and checks scalar Q107 slip/viscosity/terminal rate after independent frozen temperature and variable pressure/geometry, donor enthalpy/KE, ice/number packets, all constituent and number face fluxes, global stocks/energy/J/number; source hashes and sampled archives exact. Units: I kg/m², number #/m², r m, pressure Pa, rate 1/s, face mass kg/s and face number #/s.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B experiment.py
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B verify.py

No IX/main runtime or upstream files changed; empirical/cloud/long-duration transfer NO-GO.

Final independent verifier: 2,029,090 assertions, exact full-step replays and one reproducible transactional guard. Maximum scaled difference 2.35305e-8 (independent work/packet-scale tolerance); no unaccounted global stock drift.
