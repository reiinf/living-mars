# Q-187 — finite mantle event lifetime and timestep refinement on actual variable-species continuation

**Conditional numerical research, no IX.** Exact Q181 clear/cloud accepted state t800 (dry species, authoritative V_hi/V_lo/I, surface water high/low, eligible count high/low), no reseed, same Q83 absolute midpoint through t1000. Actual Q175 explicit split EOS, Q121 shared constituent/energy/absolute J faces and moving pressure work, Q157/Q179 variable-gas terminal drag, Q178 finite-only nonzero representative optical policy, Q133 actual species CO2 rank, finite Q45 surface exchange. The actual live trajectory remains research only. Two 100s vs four 50s steps with refreshed current-state radiation each step; same horizon/calendar, not held radiative forcing. Separate clear and cloud source openings already evolved along their Q181 branch; compare timestep/method *within* each branch.

## Q185-inspired event subflow

Baseline BE uses Q175 explicit finite mantle implicit backward-Euler source, including growth and complete sublimation predicate. Event method privately substitutes only the existing-mantle negative-flux subflow: integrate Q185 normalized mantle-thickness radius ODE (RK45 rtol2e−8, atol2e−10 in normalized thickness). Compute positive thickness x0=I/[coef (r²+rr0+r0²)] with coef=4πρN/3, rather than subtract r−r0 that can round to zero for tiny positive ice. For normalized y=x/x0, radius r=r0+x0*y, explicit I(y)=coef*x0*y*(r²+rr0+r0²), RHS dy/dt=f(I)/(3coef r² x0). Frozen actual total water transported as explicit V_hi/V_lo/I and exact compensated phase addition, H fixed and true actual R/cp, local base pressure. Terminate on descending root y=0, release full active count only on complete mantle depletion; no arbitrary threshold, no integer rounding, no stable projection overwrite. Internal RK evaluation is confined to physical mantle interval; accepted endpoint strictly checked. Growth remains the same Q175 finite BE root and Q137/AIDA activation. No simultaneous vertical residence-time resolution. Event source is at same end-of-step location as Q175 to isolate source-method effect; Q185 half-step ordering and frozen heat was different and not falsely claimed identical. Event time is the local phase-suboperator clock, not a physical falling trajectory time.

Independent verifier checks actual completed event times against direct dimensional mass/time integral for selected finite complete mantles (earliest/largest and largest mass), not the old BE threshold; all actual full steps re-run and finite stocks, enthalpy/latent conversion and complete count release checked. Actual Q181 optical finite conditional moment budget remains ≤2e−5 per column, no empirical table, same actual species rank, direct Q167 fallback, no radius clipping. Q179 variable support retained; no closure beyond strict dimensionless limits.

## Interpretation

Two step sizes do not prove time convergence; large changes in cumulative ground crossing can coexist with extremely tight water/energy conservation. Ground arrival is not identifiable surviving snowfall, especially with simultaneously much larger ground vapour loss. Clear-vs-cloud similarity in timestep sensitivity suggests water transport/source splitting rather than cloud opacity alone, but no fixed-heat isolating experiment (radiation refreshed at each actual midpoint), no exact attribution to a single process or forecast. No arbitrary parameter tuning.

## Replay
Actual Q181 opening digests and exact absolute forcing records, final sampled physical/optical NPZ per paired trajectory; all per-step physical digests, pressure and temperature ranges, flux/energy/water/number diagnostics. Independent scalar explicit EOS and donor/rank/phase checks reused from Q181/Q175 with new finite event lifetime quadrature, exact bounded optical depth accounting/direct representative sampled heldouts. All packages independent; no previous research files modified.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B experiment.py
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B verify.py

Pinned Q144 cache setup as in Q169/Q181. No raw publisher data redistributed.

## Actual results, 800–1000s

| branch/method/dt | final airborne ice kg | aggregate upper→lower kg | ground ice arrival kg | finite complete mantle events | net TOA J |
|---|---:|---:|---:|---:|---:|
|clear BE100|51,447,375,511.98|182,950,740.22|640,022.01|210|−3.124781321e18|
|clear BE50|51,444,278,605.32|193,443,957.33|505,486.79|400|−3.119712347e18|
|cloud BE100|51,446,558,568.88|182,950,318.62|640,652.87|208|−3.110172449e18|
|cloud BE50|51,443,455,829.61|193,443,667.05|506,168.21|397|−3.104857466e18|
|cloud event100|51,439,301,965.95|182,949,025.04|716,650.17|231|−3.110172432e18|
|cloud event50|51,439,530,755.91|193,442,614.22|573,566.03|422|−3.104857017e18|

- Halving dt in cloud BE decreases ground crossing 20.99%, increases fall 5.74%, changes final airborne ice only −0.00603%, ground vapour loss from62.3087e9 to61.9022e9kg (~−0.652%), net TOA +5.315e15J less loss (~.171%). Clear BE has very similar −21.02% ground crossing and +5.74% fall, −.00602% final I and +5.069e15J net TOA. Strongly scale-dependent response, not simply cloud radiation. Actual solar and cloud/clear heat refresh at each midpoint; no held-source claim.
- Event method at identical dt100/50 increases cumulative ground crossing relative to BE about11.86/13.31%; the event source is *after* physical transport, so first-step crossing is exactly same as BE, feedback appears on later steps. Event dt50 vs100 still decreases crossing ~19.96% while final airborne ice changes only +.000445%. Event source alone does not remove transport/time splitting. Difference in TOA between methods at dt100 =1.67e10J, tiny compared with 5.315e15J dt effect. No claim that Q185 local half-step result should have the same sign as this global one-end-source splitting.
- Event lifetime spans about.000214–99.8614s at dt100 and .000214–49.8417s at dt50. These are local operator clocks; large count-release sensitivity persists. Ground vapor loss ~61.9–62.3 billion kg versus ice arrival 0.506–0.717 million kg; arrival is not identifiable snow mass. No size/drag guard tripped, actual maximum radius about72.59µm, Re~.514, Mach~.00144, Kn_d<.335. Pressure and temperature evolved, actual final cloud T190.605–264.460K, Pb~6690–18368Pa, actual variable pressure ranks retained.
- All six paired trajectories finish horizon; 18 accepted full320-cell stages. Final sampled files separate optical and physical arrays (no giant concatenation).

Final independent replay: 2,976,926 assertions across two disjoint replay batches (including repeated source hash checks), all18 stages exact per physical digest. 24 independent actual event lifetime integrals; max absolute time difference3.46541e−6s. 57 direct actual optical representative checks, max moment-depth discrepancy1.21933e−10 and utilization6.414e−6 of declared row bound. Global relative continuation residual≤1.434e−17, cumulative water≤1.462e−18 and count≤8.003e−18. To reproduce the recorded batch count, set Q187_CASES=clear100,clear50,cloud100,cloud50,event100 and Q187_VERIFY_OUT=/tmp/part1.json for the first verify call, then Q187_CASES=event50 and Q187_VERIFY_OUT=/tmp/part2.json for the second; run python -B merge_verification.py /tmp/part1.json /tmp/part2.json. Default verify.py also replays all cases in one process (repeated metadata checks counted only once). Package 20 files ~4.84MB aggregate, max individual archive719685B (<800k), 29 exact source hashes. No actual unsupported pressure/radius guard encountered.
