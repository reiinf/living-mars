# Q-45 · Mutually consistent saturation and caloric closure

Research-only finite hydrostatic-column enthalpy closure, not a local ideal-gas internal energy EOS or geographical Mars forecast. Q39's conditional base pressure `p_b=gσ`, dry/vapour gas mixture pressure and suspended ice weight are retained. The model still cannot represent resolved vertical saturation, supersaturation nucleation kinetics, CO₂ ice, saline water activity, capillarity, or pressure-dependent melting. No stocks or IX changed.

## Thermodynamic construction

Q43 showed that the Q39 combination of constant cp_d, cp_v=1871.5, cp_i=1500 J/(kg K), latent reference 2.834 MJ/kg, and an empirical temperature-dependent saturation curve was not exactly mutually consistent. It could project toward lower pressure-based ideal-mixture entropy in a finite closed parcel. We keep the original dry and vapour heat capacities, but derive condensate enthalpy and heat capacity from the saturation curve rather than keeping an incompatible constant cp_i.

Murphy & Koop (2005), original [article / DOI](https://doi.org/10.1256/qj.04.94), equation 7 for ice and equation 10 for liquid, use observational and thermodynamic information to obtain vapour pressure fits. In this **ideal gas / negligible condensed specific volume approximation**, let `f(T)=ln p*(T)` with p* in Pa. Then
```
L(T)=Rv T² f'(T)
h_v(T)=cp_v T+h_v0+href
h_c(T)=h_v(T)-L(T)
cp_c(T)=cp_v-Rv[2T f'(T)+T² f''(T)]
s_v^0(T)=cp_v ln(T/Tref)+L_ice(Tref)/Tref
s_c(T)=s_v^0(T)-Rv ln(p*(T)/p_ref)-L(T)/T
p_ref=p*_ice(Tref)
```
These imply dh_c/dT=cp_c=T ds_c/dT. The chemical potential difference at vapour partial pressure p_v is `g_v−g_c=Rv T ln(p_v/p*)`. The formula fixes thermodynamic consistency with the chosen saturation fit; it is **not** the complete IAPWS EOS. The water ideal gas constant remains 461.5, Tref=180K, and h_i(180)=270000+href J/kg to preserve the old ice reference. L_ice(180)=2825675.814468; h_v0=2758805.814468 (different from Q39). An arbitrary common href changes all water phase enthalpies equally and leaves temperature/phase unchanged only if E is shifted by href*w. Do not mix new EOS with old Q39 E without rebuilding states at fixed T/masses; the difference is not a universal common gauge because the old latent difference also changes.

For ice, exact derivative simplifies to `L=Rv(5723.265+3.53068T−0.00728332T²)`; h_i is quadratic, allowing a cancellation-resistant positive analytic inversion of the mixture H(T). For liquid the MK tanh expression is differentiated analytically; the minute constant log-pressure shift +4.1138271456e−8 matches the ice curve at the 273.16K triple point. This changes neither derivatives nor L(T). Both give 611.657068806842 Pa at TM, with derived L_f=333158.9293 J/kg and Δs_f=1219.64757 J/(kg K), not a new measured property. Cold 7-component q stays within 155–250K by default (can request bounded ice domain to 273.16K). It cannot represent liquid: guard rejects a warm upper domain. Pure stable liquid branch allowed only 273.16–310K; no metastable liquid extrapolation is being authorized. Warm function `warm_equilibrium(s,w,H,p)` is a separate scalar finite parcel solver requiring p.Tmin<TM<p.Tmax. H excludes kinetic energy; at TM if both condensed components possible, partition ice/liquid by enthalpy lever. If p_b or finite vapour partial pressure is insufficient, the entire finite water inventory remains vapour. No water manufactured. Warm column integration is a separate Q45 package; no warm spherical transport here.

## Independent physical comparisons

- The article [Feistel & Wagner 2006](https://doi.org/10.1063/1.2183324), Table 13 (0 Pa), 12 independent reference heat-capacity values at 160–270K (not tuned to our closure), compares cp_i to a Gibbs function developed using experimental datasets. Maximum relative error 1.87% for derived cp_i vs 27.66% for old 1500 constant. This is a comparator to an established reference correlation, not fresh measurements. [Original table](https://teos-10.org/pubs/Feistel_and_Wagner_2006.pdf).
- [IAPWS SR6-08(2011)](https://iapws.org/technical-guidance/release/LiquidWater), [release PDF](https://iapws.org/public/documents/fKF3T/LiquidWater.pdf), Eq.1 and Tables 1/2, stable liquid at 0.1 MPa, independently computed cp reference; table 8 verification at 298.15K reproduced 4181.44618 J/(kg K). Our derivative cp is 4104.518 at that T and underestimates by 0.66–4.25% over the tested 273.16–310 K values (310 K 4001.673 vs 4179.223). This is an accuracy limit of fixed cp_v plus curvature of an empirical saturation fit; differentiating a fit twice can magnify modeling residuals. Pressure approximation is separate from measurement error. No high-precision liquid calorimetry claim; a better independent cp_v(T) + consistent pressure/volume Gibbs model may be preferable later, rather than choosing an inconsistent cp_l or silently forcing pressure equality.

The MK equation itself is retained for saturation; no additional data fitting. Numerics are conditional pure H₂O: real brines and heterogeneous surface nucleation require separate thermodynamics.

## Fixed-stock phase entropy proof and actual verification

For the cold closed parcel at fixed `σ,w,E,m`, with v varying and i=w−v, use `C(T)=Σ_j m_j cp_j(T)>0`. As H fixed, dT/dv=−L(T)/C(T)<0. Let `S_p=Σ_j m_j s_j^0−Rd d ln(p_d/pref)−Rv v ln(p_v/pref)`, with pressure-dependent correction for gases only and zero mass contribution by continuous limit. The entropy derivative after cancellation of the pressure-mixing derivatives is dS_p/dv=Rv ln[p*(T)/p_v]. During variation of v, p_v increases and T decreases, hence this derivative is strictly decreasing; it diverges positively as v→0 for w>0. The root at p_v=p* maximizes S_p on the accessible feasible interval; if finite w provides no such root, all-vapour boundary maximizes it. The enthalpy of saturated candidate versus T is strictly increasing because cp>0 and L dv_sat/dT≥0, so bounded bisection works. The solver rejects a phase equilibrium outside the supplied T bracket, with no arbitrary energy/mass addition. This proof is **local phase at fixed column extensive quantities**, not global concavity across arbitrary suspended ice loads or any spherical flux theorem.

`verification.json`: previous Q43 midpoint-pressure heldouts recreated at same initial T, mass and vapour pressure, with new consistent enthalpy. The former 12 negative phase entropy points all become positive (largest +0.01037 J/(m² K) at 230K), 180K reference unchanged. Same two impossible finite inventory constructions at 240 and 249.9 K documented. 300 random 155–250K cold parcel tests (including exact zero and all-vapour boundaries) accepted, 31034 feasible fixed-E vapour alternatives none exceeded equilibrium entropy, no negative projection entropy, maximum saturation/undersaturated-boundary defect 3.36e−14, reconstructed energy relative residual 4.32e−16, gauge relative ≤7.61e−15, phase idempotence exact. Analytic dh=T ds and Clapeyron identities independent finite-difference residual ≤2.55e−11 relative, chemical potential equality ≤4.55e−13 J/kg. 32 warm finite parcels include all-vapour controls and mixed triple plateau at high enough **conditional** column p and water fraction; max relative E residual 1.86e−16. Six invalid-domain inputs rejected. These are finite-stock verification cases, not a Mars surface weather prediction.

## Nonlinear caloric frozen-area entropy flux candidate

Generalize Q43 S_A by replacing constant cp scaling with the standard entropies `S_A=Σ M_j s_j^0(T)−Rd d ln(d/d*)−Rv v ln(v/v*)`. Smooth frozen Euler still conserves S_A since D H/Dt=−(H+Π)div u and TdS=dh. Positive cp makes thermal entropy in extensive states concave: at fixed thermal H=E−K, `S_thermal(H,M)=inf_beta{beta H+Σ M_j[s_j^0(T)−beta h_j(T)]}` (β=1/T), infimum of affine functions, monotone in H. K is a convex perspective, so subtracting it preserves composition concavity where defined. The area gas mixing terms are concave. This is distinct from base-pressure entropy, which need not be concave across changing suspended-ice loading. The strict upper bound T≤Tmax still needs an independent guard when used for flux limiting.

For the Q43 planar entropy-conservative pair, change species enthalpy coefficient to the secant `[β h_j−s_j^0]/[β]`, the interval mean of h_j in β since d(βh_j−s_j^0)/dβ=h_j by dh=T ds. For analytic quadratic h_i=A T+B T²+c, this is exactly A/β_log+B T_L T_R+c. No subtraction of nearly equal large entropy values. Gas density logmeans, arithmetic ice, p*={R}/{β}, F_m=F_mass{u}+p*n; energy F_E=Σ h_sec,j F_j+0.5(u_L·u_R)F_mass+p*{u_n}. Same proof Δ∇η·F=Δ(R u_n) for η=−S_A. Actual nonlinear `planar.py` and 1000 independent positive-vapour/zero-or-positive ice pairs give maximum relative entropy jump residual 1.94e−16, consistent flux 2.20e−18, gauge 6.71e−19; all Jensen samples positive, min 0.00218 J/(m² K). No general time integrator, vacua or curved metric proof. This nonlinear flux is **not inserted in actual Q45 sphere**, which deliberately retains Q39 constant caloric EOS.

## Independent review of the Q45 old-caloric spherical path

`review_sphere.py`, `sphere-review.json`: recorded final source SHA-256 `3bf9742919688ca7a146a6c0f27579b7878a2c8d836f5ecd035bc4e74f190ebf`, 24 independent smooth/rough dry/all-vapour/mixed positive-vapour heldouts on 80/320/1280 cells, both high/low operators = 48 actual RHS cases. Independent longdouble Q43 frozen-area gradient dot actual RHS vs local staged pair entropy sum relative identity ≤2.38e−18; min normalized observed derivative 4.10e−8 (nonstationary cases). Mixed exact-zero vapour correctly rejected (finite entropy gradient absent). This is semidiscrete and uses **old** constant-caloric phase. Its actual old fixed-stock p-entropy negative control at 230K remains −0.03097975 J/(m² K); the new nonlinear EOS corrects that independent phase problem but both implementations have yet to be coupled. No full-step entropy theorem or real Mars prediction. Independent water-gauge shift +2312345.67 J/kg on all 48 final RHS/face pairs yielded characteristic-normalized actual flux difference ≤4.44e−11 and component-normalized RHS ≤1.65e−8 (floor 1e−10). A nearly zero energy face difference was 0.01428 J/s against max energy flux 2.259e14 J/s, so universal per-component roundoff covariance is not claimed.

## Reproduce

From this directory, NumPy:
```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B verify.py > verification.json
python -B reference_compare.py > reference-result.json
python -B planar_verify.py > planar-result.json
python -B review_sphere.py > sphere-review.json
```
The last script imports actual Q45 spherical source and the prior published independent Q43 audit; other scripts are local. No browser live-state or IX source changes.
