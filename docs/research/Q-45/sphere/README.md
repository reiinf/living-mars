# Q-45 · Frozen-mixture area-entropy-compatible spherical transport

Research-only candidate, flat sphere, constant-caloric **Q39 moist EOS** and Q43 active species conventions. This is separate from the new nonlinear thermochemical Q45 sibling. It does not yet implement that EOS's enthalpy/entropy secants and cannot establish one theorem for horizontal + phase + vertical processes.

## Derivation and implementation

Use local conservative coordinates (D,V,I,J,K,E), with σ=D+V+I, K=σu_n, J=R c σ(u_e+ΩR c), where c=cos(latitude). The actual public state remains Q39 (σ,σu_xyz,E,W,V). For frozen species, S_A=Σ_j c_j m_j log(T/Tref)−Σ_g R_j m_j log(m_j/(1 kg/m²)); m=(D,V,I), R_i=0. Its gradient in the conservative coordinates is

w_j=c_j(log(T/Tref)−1)−R_j(log m_j+1)+(|u|²/2+ΩR c² U−h_j)/T,
w_J=−U/(R T), w_K=−u_n/T, w_E=1/T, U=u_e/c,

where h=(0,Lv0+href,href) and the mass-independent unit reference is implicit in log m_j. Global absence of a species is a constrained face dimension, correction zero in that dimension. A cellwise zero vapor beside positive vapor is not interior to the finite-gradient domain, explicitly rejected without adding an epsilon mass; ice has no gas-density logarithm. Active phase projection may also enter such a boundary. This limitation precludes a universal wet-front solver.

Q43 planar EC pair is used on every shared Q41 spherical edge quadrature point. Frozen species fluxes F_d,F_v use logarithmic density means times mean normal velocity; F_i uses arithmetic mean. F=ΣF_j, P*=mean(R_d D+R_v V)/mean(β), β=1/T, common tangent momentum F mean(u)+P*n. Energy flux uses ΣF_j(c_j/logmean(β)+h_j)+F (u_L·u_R)/2+P*mean(u)·n. Transform east momentum to absolute J at the shared face. Low LLF dissipation uses actual quadrature reference conservative states. High candidate reconstructs B,U,V_n,logT and all three species fractions with common component limiter across local faces, then reevaluates face EOS and EC+LLF.

Metric identity: each cell constructs frozen local composition density reference σ(z)=σ_cell exp(A(c(z)²−c_cell²)), A=(U²/2+ΩR U)/(Rmix T). Entropy potential with positive S gradient is −Rmix σ u·n. Its local zonal integral is evaluated as the negative Rmix U R times the difference of the same cell-anchored endpoint primitive. Shared edges close at identical vertices, hence the cell zonal sum telescopes independent of quadrature error. Meridional primitive is −Rmix V_n ∫σ n_n, and local meridional metric source is Rmix T∫σ n_n; w_K times the source cancels exactly the meridional potential in the entropy identity. J has **no local source** in this operator. Variables reconstructed in the actual tangent east/north directions and all shared fluxes evaluated in the edge frame.

A pointwise planar EC relation is not by itself enough on a sphere: the difference between the cell entropy jump dotted with integrated EC flux and the edge endpoint potential target is corrected locally along scaled jump direction, only above a physical-scale roundoff tolerance. Species scales are zero at zero inventories, so no geometric correction enters an empty constituent dimension. Fail if correction is >10% of characteristic flux or unresolved near equal variables. The low-order LLF reference is checked against cell gradient; if it violates the face inequality, use EC anchor on that face (no global entropy adjustment). High-order correction uses one convex coefficient to enforce the same inequality per face measured with cell variables. Accepted flux gives sum of shared face entropy margins plus exact metric cancellation. No global correction, mass clipping, rescaling or hidden heat.

This is a **semidiscrete frozen-area-entropy result within admitted states and floating-point tolerance**. SSPRK2 plus ice equilibrium uses Q43 phase/source steps and gross donor guard at every accepted stage; a finite explicit step does not automatically preserve entropy. Q39's empirical saturation law need not preserve S_A or thermodynamically consistent entropy. The nonlinear Q45 EOS would require species-specific enthalpy secants of (β h_j−s_j^0) wrt β rather than c_j/logmean(β)+h_j. Current area-entropy does not equal physical base-pressure/vertical mixed entropy. No claims beyond this bounded numerical stand.

## Reproduction

From this directory, `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python test.py > results.jsonl`, then `python more.py > more.jsonl` with same env. Source imports actual Q41 geometry/Q43 EOS/Q43 independent area entropy oracle. Test independently accumulates all seven common flux ledger components, including absolute J, from accepted raw Euler stages; root independent holdouts separately verify actual S_A directional derivative.

## Results (results.jsonl)

- Six 80-cell 3600s equilibrium controls (dry, fixed all-vapor, fixed vapor+ice, high and low) agree with effective Q41 dry solver after subtracting mixture reference enthalpy within 6.69e−12 normalized. This is numerical agreement, not bit-identical implementation.
- Prior constant-composition all-vapor Q41/Q43 fully-discrete negative entropy at 1280/3600 s: −1.15656e−7 J/(kg·K) (Q43). Q45 high now gives **+2.605356e−6** default dt, **+2.605262e−6** cap30s. Crucially, a raw Euler stage in these runs still has negative area entropy increment (−1.32908e−7 default, −1.62417e−8 cap30); the full SSPRK2 outcome is positive but not a fully-discrete theorem. Near-equilibrium roundoff entropy ±5.5e−17 J/(kg·K) also retained, not clipped.
- 80-cell active cloudy 7200s retains variance low 80.19%, high 91.77%; Q43 high 89.20%. Smooth unsaturated active one-sol high variance 84.75% (80 cells), 98.26% (320 cells) vs Q43 84.91%, 98.35%; low 1.69% and 12.71%. Therefore common Q45 high retains almost all prior composition transport fidelity on these tests, at increased CPU cost (~8.27s vs Q43 ~3.16s in 320-cell one-sol run including audit overhead only for Q45 comparison). Variance is a diagnostic not independently exact advective trajectory.
- Across 3670 accepted Euler stages, maximum normalized actual entropy derivative vs summed face margins discrepancy 3.03e−18, zonal telescoping 1.61e−16, meridional source cancellation 3.54e−21, stage mass/species/E/absolute-J ledger 4.56e−16. Worst normalized negative face margin −5.671e−14, maximum EC face error 5.685e−14 (within prescribed physical-scale rounding tolerance), maximum local correction 7.526e−5 relative to characteristic flux. Mixed exact-zero vapor rejected explicitly; no generic empty-cell fallback masquerading as entropy proof.

## Acoustic fidelity and extended rotation (more.jsonl)

Compare an adiabatic small-amplitude (1e−5) l=1 acoustic wave with analytic constant-composition frozen mixture linearization, rotation=0, W/σ=V/σ=2e−4. At 1280 cells, high Q45 normalized T error 0.014872, wind error 0.027447 versus Q43 0.0024542 and 0.0062562: **6.06× and 4.39× worse**. Q45 low T/wind .05640/.09157; high Q45 improves low but not prior Q43. High Q45 raw acoustic CPU ~5.03s vs Q43 ~1.94s. The old Q41 dry acoustic deficiency therefore persists; this is a reason NOT to replace Q43 universally.

Extended smooth active rotation:
| Case | variance ratio Q45 / Q43 | approx constant-rotation L1 Q45 / Q43 | CPU s Q45 / Q43 |
|---|---:|---:|---:|
| 320 / 3 sols | .949376 / .951971 | 1.93405e−8 / 1.91238e−8 | 31.96 / 9.69 |
| 1280 / 0.25 sol | .999315 / .999495 | 1.12907e−9 / 1.09554e−9 | 12.63 / 4.34 |

Tiny mixture perturbation still feeds back into dynamics: constant-rotation L1 is approximate, not exact active PDE error. Q45 audit callback overhead included in rotation timings unlike Q43; not a front-end estimate. Across both short and long callback suites 7356 accepted Euler stages, same max normalized derivative identity3.03e−18/source3.54e−21/zonal1.61e−16/common ledger4.56e−16. Worst margin −5.676e−14, EC error5.685e−14. The low-order reference LLF anchor *actually* violated tolerance on 69,789 stage-faces, including 17,770 on 320/3sol and 27,408 on 1280/.25sol; the implemented local replacement by EC anchor preserved face inequality on these tests, but may weaken positivity. This count is stage-face events, not distinct cells or failures. Accepted stages retained valid stocks, but no universal invariant-domain property.

## Energy reference covariance challenge and correction

Initial exact source SHA-256 `f82d670cdbd10e3a633aff8201f5b885ef085e72afe53ce4a58ba0e53cfe973d` projected correction direction in caller gauge. On 10 positive heterogeneous random heldouts seed 2026123045, +7 MJ/kg water enthalpy reference shift with E shifted consistently, direct corrected-back RHS differed by up to 2.463e−9 normalized, face 3.166e−8 normalized, energy RHS2.577e−7 J/(m² s). Cause is noncovariant projection metric, not a phase difference. Fixed projection in canonical E'=E−href(V+I) coordinates: w'_V,I=w_V,I+href w_E; then convert correction E flux back by +href(F_V+F_I). This preserves entropy dot product algebraically; no global energy shift. Characteristic correction bound evaluated canonically. Raw floating-point tolerance still uses caller flux scale, so not an exact arbitrary-gauge machine-arithmetic proof.

New exact source SHA-256 `3bf9742919688ca7a146a6c0f27579b7878a2c8d836f5ecd035bc4e74f190ebf`; reconstruct previous source via reverse `gauge-fix.diff`. `python gauge.py > gauge.jsonl` tests final source: max RHS3.065e−13 normalized, flux9.213e−12, water RHS1.356e−20 kg/(m² s), E RHS4.912e−11 J/(m² s) corrected back. Finite-gauge trajectory tests and exact-zero/phase boundary still open. These direct heldouts are not longer gauge trajectory guarantees.

**Disposition:** bounded research GO; general replacement NO-GO due noninterior vapor handling, acoustic error and cost, raw Euler counterexamples, and absence of one unified nonlinear caloric/phase/vertical/geographic proof. No IX change.

Final source reran both suites after gauge correction: `final-results.jsonl` (18 records) and `final-more.jsonl` (13 records), every non-CPU field exactly equal to earlier default-gauge records (`verification.json`). Thus all numerical summaries above apply to final source; CPU estimates reflect prior executor load and are not guarantees.

Extra `python sharp.py > sharp.jsonl` on final source: 80-cell two-hour positive-composition discontinuities with fractions 1e−10/4e−6 at 210K and 1e−8/5e−5 at 188K, low/high all passed with active phase. High minimum V remained positive 1.75495e−8 and 1.83654e−6 kg/m² respectively. Full-stage area entropy increments +1.61287e−4 and +0.172334 J/(kg·K) (includes old phase operation, not a phase-entropy proof). Exact-zero local vapor boundary remains rejected.
