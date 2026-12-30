# Q-43 · Independent mixture entropy audit

Research only, using the published Q39/Q41 hydrostatic column and the Q43 active high-order prototype. No model parameters changed and no transfer to IX.

## Frozen-composition conservation and entropy pair

For the existing extensive state q=(σ,m_x,m_y,m_z,E,w,v), set d=σ−w, i=w−v, R=Rd d+Rv v, C=cpd d+cpv v+ci i, H=E−|m|²/(2σ)−Lv0 v−href w, T=H/C, Π=RT. Here R and C are *extensive column coefficients*, not specific gas constants. The following is an exact entropy pair for the **frozen-composition column Euler law**, not an assertion about all physical Mars atmospheric entropy:

S_A = C ln(T/Tref) − Rd d ln(d/d*) − Rv v ln(v/v*), d*=v*=1 kg/m².

Under smooth conservative flow with individually advected d,v,i, material species columns satisfy Dd/Dt=−d div u etc. The internal-energy law is DH/Dt=−(H+Π)div u; hence DT/Dt=−RT/C div u. Combining these identities yields ∂S_A/∂t+div(u S_A)=0. The thermally consistent entropy is gauge-invariant under E→E+href*w when the internal H subtraction updates too. Reference temperatures/densities and fixed species entropy constants cancel in frozen closed-system entropy differences.

The positive physical entropy S_A is concave in conservative variables on d>0, v,i≥0, H>0: H is concave because kinetic energy is a convex perspective, while C ln(H/C) is an increasing concave perspective of log; the additional −x ln x terms are concave. Zero species is treated by continuity (0 ln 0=0), **not** by flooring a logarithm. Its finite gradient is defined only for v>0; direct entropy values can test exact zero.

The interior gradient in independent species coordinates d,v,i is g_k=ck[ln(T/Tref)−1]+(|u|²/2−h_k)/T−Rk[ln(qk/q*)+1], with h_d=0, h_v=Lv0+href, h_i=href and R_i=0. In q coordinates the derivatives are (g_d,−u/T,1/T,g_i−g_d,g_v−g_i). For planar normal flux F, negative mathematical entropy η=−S_A has flux −u_n S_A and entropy potential ∇η·F−Fη=R u_n. Metric geometry and source require **additional cancellation** on the sphere; planar identity alone proves no discrete spherical property.

Using independent longdouble arithmetic and 500 arbitrary convex blends including exact zeros, the smallest midpoint Jensen gap is +0.69258 J/(m² K); independently evaluated potential identity maximum absolute residual 1.97e−13. This is diagnostic evidence in support of the analytic identity, not proof by random sampling.

### Admissible local correction

A conservative high-order correction may share one coefficient θ per face for **all** extensive fluxes (species, mass, momentum/absolute J, E). With a known admissible low-order updated anchor q_L and convex invariant set, choose face/cell combinations such that d>0,v,i≥0 and H>0. A condition on a lower local entropy bound S_min is S_A(q_L+θ δq)≥S_min with 0≤θ≤1. Since S_A is concave, when S_A(q_L)≥S_min the permitted θ set includes a closed interval beginning at zero; a common minimum of the two neighboring admissible coefficients is sufficient for a *single* paired correction. For simultaneous multi-face corrections, use a convex decomposition with per-face anchors/weights or sequentially update the certified state, not independent pair limits that ignore cumulative changes. To impose the existing cold T limits, derive explicit constraints: H−Tmin C≥0 superlevel is convex; Tmax C−H≥0 is not generally convex (because H concave), so explicitly validate upper T separately. Similarly, a global summed entropy bound needs an actually proven entropy-stable low-order update with matched geometry/source and time integration. Q41 donor-like reconstruction is not such an anchor: the all-vapour negative entropy counterexample was independently reproduced below. No numerical guard is a proof for arbitrary phase-changing full steps.

## Thermodynamic base-pressure variant and empirical phase limitation

The existing saturated base closure uses p_b=gσ, p_d=p_b Rd*d/R, p_v=p_b Rv*v/R. A corresponding ideal partial-pressure entropy candidate is

S_p = C ln(T/Tref) − Rd d ln(p_d/pref) − Rv v ln(p_v/pref) + (Ls/Tref) v,

where pref is the Murphy–Koop pressure at Tref. The two entropy functions differ by a homogeneous-in-composition term under pure frozen species advection; both obey smooth entropy transport, but S_p is not necessarily concave. Holding d,v,T constant and adding only suspended ice increases σ, leaving R fixed. The term −R ln σ is then strictly convex; actual midpoint entropy gap for d=1,v=.01,i=0↔1 kg/m², T=200K is −11.238 J/(m² K). Thus S_p cannot be naively used for the convex-limiter argument.

At fixed σ,w,E,m and varying v, exact derivative

∂S_p/∂v = Rv ln(p_sat*(T)/p_v)

follows from the ideal mixture cancellation ∂[-Σ Rk qk ln(p_k/pref)]/∂v=−Rv ln(p_v/pref). The saturation curve compatible with Q39 constant cp,ci,Ls reference is

ln[p_sat*(T)/pref] = ((cpv−ci) ln(T/Tref) + Lv0(1/Tref−1/T))/Rv.

Murphy & Koop (2005), *Review of the vapour pressures of ice and supercooled water for atmospheric applications*, [original article](https://doi.org/10.1256/qj.04.94), equation 7, uses a more detailed temperature dependence; the actual published Q39 empirical pressure is from that expression. With the constant-coefficient model, the compatible/empirical ratio ranges −1.867% to +3.936% relative deviation over 155–250K (951 points). No arbitrary retuning of cp or fitted pressure was introduced. A near-saturation test initializes p_v at geometric mean between the two curves, same finite σ=170, w=2 kg/m², with vapour plus ice. Actual Q39 phase update drives to empirical equality at fixed E,w; pressure entropy diagnostic decreases in 12 of 13 valid tests excluding the exactly anchored 180K control, up to −0.03098 J/(m² K) at 230K. The 240/249.9 K proposed tests are outside the chosen finite water availability and are excluded by explicit constructibility check, not hidden. This is a genuine inconsistency of **this conditional entropy and phase closure**, not a claim that atmospheric physical entropy decreases. Need consistent temperature-dependent caloric functions (or consistently simplified saturation and validation), plus a physically justified vertical phase entropy model; neither can be replaced by a global entropy correction. S_A is likewise not valid as a phase entropy proof.

## Actual independent numerical audit

`verification.json` includes the 1280-cell all-vapour Q41 counterexample at T=210 K, fixed water composition .0002, rotating equilibrium plus 1% zonal mass perturbation, no heat or drag. Independent S_A change is −1.1565563e−7 (default timestep) and −1.1560728e−7 J/(kg K) (cap30). S_p agrees to longdouble cancellation scale, and all vapour stays all vapour; this is a genuine negative numerical entropy even under frozen composition. See source and complete outputs.

`audit_active.py`, `active-audit.json` audit actual Q43 high-order active solver source by SHA. Explicit independent edge scatter using np.add.at checks all 7 extensive stages (M,E,W,V,J,d,i), independent absolute J formula, and exact energy-reference covariance under href perturbation. Source identity and observations in JSON; see final report below.

Reproduction from this directory, NumPy:
```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B verify.py > verification.json
python -B audit_active.py > active-audit.json
```

## Derived frozen planar entropy-conservative candidate

For positive gas species d,v, β=1/T, arithmetic means {·}, logarithmic means (·)^log, n unit face normal, choose

- F_d=d^log {u_n}; F_v=v^log {u_n}; F_i={i}{u_n}; F_σ=F_d+F_v+F_i.
- p*={R}/{β}, F_m=F_σ{u}+p* n.
- F_E=Σ_k(c_k/β^log+h_k)F_k+(.5 u_L·u_R)F_σ+p*{u_n}.

Use jumps [βu]={β}[u]+{u}[β] and [β|u|²/2]={β}{u}·[u]+{K}[β], [ln a]=[a]/a^log. In Δ∇η·F all thermal β-jump terms cancel by F_E, velocity jumps reduce to p*{β}[u_n]={R}[u_n], species density jumps yield {u_n}[R], so the identity is exactly [R u_n]. The ice arithmetic mean is permitted because R_i=0. Subtracting a nonnegative scalar times the conservative jump on the planar face gives a nonnegative Tadmor dissipation because η=−S_A is convex. This is a **frozen planar interior** construction, not a phase-consistent or full time/positivity proof. Gas vacuum/zero species requires a continuous-value treatment and separate positivity control. There is no state flooring, and logmean returns zero in the limiting zero-species branch rather than producing a fictitious derivative.

`planar_verify.py`, `planar-result.json` independently test the exact derived jump identity with 1000 positive-gas/zero-or-positive ice pairs over widely varying masses, temperatures, velocities and gauge. Max normalized jump residual 4.89e−19; identical-state flux error 5.04e−18; gauge shift relative 7.09e−19; minimum convexity dissipation 9.276 > 0. Longdouble calculation is used. **Not inserted into Q43 actual spherical solver**: absolute-J/metric source and local well-balanced quadrature must be rederived to retain entropy cancellation, then active phase thermodynamic compatibility must be resolved. This is a concrete independent candidate for the next geometric integration rather than tuning diffusivity to the single Q41 counterexample.

## Actual Q43 active high-order source audit (first immutable snapshot)

At SHA-256 `a843df184901c9626ee908ef672413986132f02db2b8cd78e2d70c765346a12b`, 12 independent random heldouts (80/320 cells, frozen/active alternating, sharp empty-water and zero individual phases, T 185–224 K, 400 s at cap100) passed all 96 actual accepted stages. Maximum per-component independently scattered stage residual 3.84e−16; masses nonnegative including exact zeros. All these rough-field frozen-stage S_A differences positive. Whole-step S_A may decrease with active phase (case7 −0.301 J/(kg K)); S_A is not a phase-entropy diagnostic. Actual Q43 all-vapour negative entropy counterexample remained −1.1565564e−7 (default) and −1.1560726e−7 (cap30) J/(kg K). Four actual dry or fixed dilute mixture comparisons (80/320, 800 s) against exact Q41 showed bitwise dry matches and maximum fixed dilute .00005 all-vapour state component error 4.76e−13.

Common water reference +2312345.67 J/kg produced maximum component-normalized state discrepancy 3.354e−7 on frozen case10, 7.98e−8 on case0, although most cases stay close to roundoff. Thus universal gauge covariance at 1e−13 precision is not claimed. Source algebra is covariant but discrete limiter/near-tie sensitivity can break numerical equivalence. The result remains a bounded test, not a phase conclusion. Budget residuals remain near rounding. Distinguish from the independently derived exact planar flux (not inserted).

To reproduce planar checks additionally run `python -B planar_verify.py > planar-result.json`. All files here are research-only and use no external runtime network.
Gauge discrepancy localization for first source snapshot is archived in `gauge_diagnostic.py`, `gauge-diagnostic.json`: case10 diverges in stage2 of step4, final water/vapour max absolute difference 3.3540e−7 kg/m², max temperature 6.434e−8 K and wind 7.529e−7 m/s. Case0 diverges in step3 stage1, final water max difference 6.703e−8 kg/m², wind 1.330e−7 m/s. The scale of these errors is small but they are not merely a near-zero denominator artifact. Root cause requires a source-level reconstruction audit; a near-zero residual species influencing common slope limiter is a hypothesis, not verified here.
