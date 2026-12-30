# Q-54 · Independent bounded correction and actual high-order QA

Research only, exact Q49/Q45 physical closure, no canonical IX/world changes. Separate independent recipe and actual Q54 candidate; no proof of general time/space entropy stability or arbitrary-state positivity. Initial audited Q54 source SHA256 `14480c6051c516c2e6f7298a9b6aed2ebf67af27b0f3981ecd4fee1ce35ab00b`. Final exact source `3869351d704011bd73f47e1f497baf375a38d4d3336296fa07f27e43d621a470` adds actual low-anchor projection/decoder acceptance before α; all final-source artifacts identify their source.

## Independent conservative correction recipe

Use canonical extensive coordinates z=(d,v,i,l,J,K,E0), E0=E−href*W, K=north tangent momentum, total σ=d+v+i+l, W=v+i+l. East momentum is affine in σ,J at fixed cell geometry; kinetic energy is a convex perspective of tangent momentum and σ. Do not select correction norms in reference-dependent energy coordinates.

For an already admissible actual Q49 low-order flux F0, conservative high candidate FH, delta=FH−F0, choose one shared θ_e for **all** extensive flux columns (species, common energy and momentum). Gross outgoing per species from a cell is sum over its incident oriented edges, not signed net outflow. For old stock m_j and cell area A:
```
budget = A*m_j/dt
remaining = budget − sum out(F0)
sum out(F0+θ delta) ≤ sum out(F0) + sum θ max(oriented delta,0)
```
Choose ratios min(1,remaining/positive_extra_sum), then θ_e=min over relevant adjacent species constraints. Exact zero stocks with outgoing high correction force θ=0; no inventory floor. All edge corrections retain antisymmetric conservative scatter. This independent bound is deliberately more restrictive than production Q54's convex interpolation of out(FH)−out(F0); both are valid upper bounds, but neither proves invariant energy domain.

After species bounds, test **complete assembled candidate** per cell: finite positive dry, nonnegative independently represented constituent stocks; stable finite equilibrium thermal H range at specified Tmin/Tmax from actual σ,W and canonical E0. This admissible set is not assumed convex; mixed I/L raw states do not receive metastable temperatures. Actual production equilibrium and quantities must both accept. A separate raw candidate test showed the analytic enthalpy range alone can pass while production Q49 rejects a near-endpoint inversion residual, so the operational finite solver check is essential. On failed cells reduce correction θ only on incident edges, recheck all cells; bounded fallback sets those incident corrections to zero, never rescales state. Neighbor compensation may change, so repeat finite elimination, fail closed if low-order anchor itself cannot be decoded. No hidden mass, energy or entropy adjustment.

`limiter.py`, `limiter_tests.py`, `limiter-results.json`: 48 deliberately adverse **synthetic proposed flux corrections on actual Q49 low-order anchors** (80/320 cells, dry, empty-water, cold all ice, warm zero liquid, sharp cold/warm triple crossing, genuine mixed triple; four independent mass/E/J/K stress directions). These are not new physical flows or Q54 production runtime. All 48 returned admissible actual projected states. 20 forced exact zero θ on some face; 36 required local branch check/backtracking; maximum9 rounds. Two forced immediate zero-incident fallback controls (sharp cross-triple energy-only 80/320) each required2 finite elimination rounds, confirming fallback actually executes. Global conservative correction residual ≤3.399e−17, maximum gross donor ratio0.99842383, min independent species exactly zero. Canonical energy coordinate reconstructed across ±2312345.67 and ±1e8 J/kg water reference shifts with max relative representation error8.651e−15; not exact arbitrary floating reference invariance at arbitrarily enormous offsets.

## Actual independent shared flux and phase audit

`actual_qa.py`, `actual-results.jsonl`: 11 actual Q54 high-order trajectories on 80/320 cells with 100 accepted Euler steps, no retries. Includes dry frozen, cold all-ice active, mixed local empty water/vapor, warm mixed-local-zero liquid frozen, tiny water 1e−20 without flooring, sharp cold/warm front, genuine mixed triple, and a labelled purely conditional 200 W/m² finite heating control near TM. Every accepted callback supplies actual low, high, alpha, final shared flux, old/raw/final. Independently validate the same alpha in each reported column and direct `np.add.at` scatter for M,E0,W,V,J,d,I,L, including heat and reported J source, and independent absolute J from local tangent momenta. Canonicalize public callback energy before audit. Exact postprojection conserved σ,m,E,W and V/L phase delta. Independently invert sampled projected states with Q49 phase-QA oracle, separate from actual phase decoder.

Maximum common face interpolation residual1.462e−16; independent per-column scatter4.325e−14; independent oracle T≤6.249e−12K and phase relative6.332e−14. No actual zero donor outgoing. Max gross donor ratio0.698689 in this suite (not a universal bound); the separately implemented donor formula bounds gross, not just net. Raw dependent residual I in frozen warm q8 can be ±roundoff: the strict stored-coordinate independent scatter counting residual I produces 737 negative values, minimum−7.816e−14 kg/m². These are **not hidden physical negative ice**: `warm_residual.py/json` separately confirms actual thermodynamic physical ice maximum=0 exactly, ice face flux=0 exactly, independent update from physical I=0 gives exactly zero in all 12 warm 80/320 frozen accepted stages. Stored q8 redundant I=(W−V)−L spans −7.816e−14…+8.882e−14 kg/m². Reported explicitly; no literal nonnegative represented residual claim.

Independent pressure entropy after phase is evaluated only if raw stable thermal state has defined T (separate oracle), not on unsupported mixed raw states. Observed minimum local valid raw S_p delta −1.155e−14 J/(kg K) consistent with arithmetic; frozen warm mixed-zero sample S_A increments positive. These are bounded valid-cell diagnostics, not phase-global/transport entropy theorem. Q47/Q49 already demonstrated total S_A can decrease during legitimate S_p-positive phase change; do not aggregate S_A through phase as a universal Lyapunov function.

### Actual gauge heldouts

For selected actual 80/320 empty-water, warm mixed-zero condensate and tiny-water cases, compare identical physical state and ±2312345.67, ±1e8 J/kg added water reference, canonicalize returned E. Maximum component-normalized difference1.282e−8, physical wind Δ1.538e−8 m/s, water Δ1.194e−8 kg/m² across valid tests. Previous Q47 warm mixed-local-zero high-order gauge failure did **not** recur: warm frozen 320 cells, six steps/600s, all refs, max wind6.087e−13 m/s, water≤1.706e−13 kg/m². Canonical gauge numerically resolves that heldout to small finite precision; not bitwise universal reference invariance. Large reference shifts lose some stored binary64 precision.

## Independent physically meaningful fidelity: analytic balanced rotating contact

`fidelity.py`, `fidelity-results.jsonl` compare actual Q49 low, Q54 low, Q54 high and Q43 high to a continuum exact solution in overlap all-vapour frozen domain. Let latitude c²=1−z², zonal solid-body u=U e_z×r, constant R_eff at reference water fraction f0; choose balanced σ=170 exp(A c²), A=(U²/2+ΩRU)/(R_eff T0), P=σ R_eff T0. Initial f=f0+amplitude*x, actual T=P/(Rd d+Rv v) (not passive tracer); v=W and liquid=ice=0. Physical pressure and total mass depend only on latitude, composition and T rotate with U; exact f(t)=f0+amplitude(x cos(Ut/R)+y sin(Ut/R)). All measured moisture sits in actual conserved water species/enthalpy, not external tracer callbacks. Q43 all-vapour enthalpy shift adjusted by constant water gauge so same physical starting state. Frozen control, no phase cycling or heat. No universal convergence order claim.

12/12 actual controls. Q54_low reproduces exact Q49 bitwise in all three mesh/time cases. Value table: variance retained ratio (%) / exact mean absolute mixing-fraction error.

| mesh / horizon | Q49 | Q54 high | Q43 high |
|---|---:|---:|---:|
|80 / 1 sol|1.433 / 5.28910e−5|84.4170 / 5.03012e−6|84.4469 / 4.98503e−6|
|320 / 1 sol|11.7992 / 3.93781e−5|98.2942 / 4.91767e−7|98.2915 / 4.83774e−7|
|1280 / 0.25 sol|76.4949 / 7.56562e−6|99.9496 / 7.91073e−8|99.9477 / 7.87279e−8|

At 320, actual Q54 high exact L1 improves by 80.07× over Q49, close to actual Q43 high. At 1280 quarter sol, 95.64× lower L1. Different horizon at 1280 prevents claiming spatial convergence rate from these rows. RMS wind error 320 high3.40993e−6 m/s versus Q43 high2.54523e−4 (74.64× smaller), but Q49 low still 1.54933e−9 m/s: improved composition fidelity increases that balanced wind perturbation relative to low. Initial-source local measurement at 320: Q54 high CPU5.30s vs Q49 low1.25s; Q43 high4.67s. Final exact-source CPU appears in fidelity-results.jsonl; not a browser benchmark. Do not claim universal stability, acoustic accuracy or desktop/mobile cost from one smooth contact test.

## Genuine actual frozen-entropy negative control remains

`entropy_controls.py`, `entropy-results.json`: same prior Q41 all-vapour constant-composition 1280-cell perturbation (fixed fw=.0002, U=20 m/s, T=210 K, balanced σ perturbed 1% in x; 3600 s; no heat, drag, phase). Independent Q45 frozen S_A computed using longdouble, not reported flux margin. Actual final Q54 high **decreases** entropy:
- default dt ΔS_A=−4.984194329e−6 J/(kg K), all 45 steps negative, minimum −1.350887508e−7;
- dt cap30s ΔS_A=−1.061959225e−6, 110 of120 steps negative, minimum −1.704862509e−8.

Actual Q54 low gives +1.327693854e−4 / +1.363807301e−4 J/(kg K), no negative steps. Step refinement reduces high-order loss but does not prove a satisfactory fully-discrete method. Final explicit actual low-anchor projection fix leaves this counterexample unchanged. Prior source exact result preserved separately `entropy-pre-anchor-results.json`. Thus **NO-GO for universal entropy-stability or canonical deployment** solely on spatial fidelity/gauge/finite donor tests. Need a genuine temporal/entropy constraint that respects mixed phase domain and doesn't replace missing thermodynamics with a global correction. Do not equate exact E/W/J books with entropy guarantees.

## Final-source low-anchor acceptance

Final Q54 core SHA256 `3869351d704011bd73f47e1f497baf375a38d4d3336296fa07f27e43d621a470` now explicitly projects/decodes the actual low raw candidate **before** applying any antidiffusion, retries dt if low anchor unsupported, and uses already validated low result for α=0. Independent final exact-source `actual-results.jsonl` reran all 11/100 steps, zero retries, unchanged high metrics reported above. New independent actual low_raw scatter ≤2.904e−14, σ,m,E,W exact through low phase, independent sampled low_final phase relative≤5.929e−14. This addresses the previous nuance where a valid high candidate could bypass a separate unused-low phase check. All actual candidates still bounded rather than corrected by global clipping. The high-order entropy negative control remains.

## Reproduce

From Q-54/qa, NumPy:
```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B limiter_tests.py > limiter-results.json
python -B actual_qa.py > actual-results.jsonl
python -B warm_residual.py > warm-residual-results.json
python -B fidelity.py > fidelity-results.jsonl
python -B entropy_controls.py > entropy-results.json
```
Artifacts record actual source identities, inputs, accepted/rejected paths and physical units. Exclude __pycache__ from archive. No network or browser/live-state changes.
