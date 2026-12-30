# Q62 — hydrostatic pressure-coordinate energy, replacing fixed Q55 positions

Research-only **GO** for a two-layer hydrostatic energy identity and finite local source/transport experiment; **NO-GO** for calibrated weather, geographic assignment, actual cloud heights, or canonical IX. The actual Q49 stable mixed-phase saturation/enthalpy routine and actual Q45 finite ground/deep/material exchange remain the local physics. No wet optical scheme is invoked. No horizontal solver is claimed fused.

## Hydrostatic geometry and energy

For each box, total weight determines bottom and top pressures: (p_{b,j}=g\sum_{k\ge j}\sigma_k\), (p_{t,j}=p_{b,j+1}\), free top (p_{t,top}=0\). Within that box assume horizontally static, isothermal, uniformly mixed ideal dry/vapor gas with condensate negligible volume but supported weight. The gas-volume scale includes actual dry/vapor stocks, not the Q55 fixed dry scale:
```text
R_j = (R_d D_j + R_v V_j)/σ_j
ℓ_j = R_j T_j/g
z(p) = z_b + ℓ_j ln(p_b/p)
A_j = ∫ p dz = R_j T_j σ_j
G_j = ∫ g z dm = A_j + p_b z_b − p_t z_t
U_j = H_j − A_j
E_j = U_j + G_j = H_j + p_b z_b − p_t z_t.
```
The last two equalities use the ideal gas conversion from integrated enthalpy H (including sensible and latent Q49 phases) to internal energy U; negligible condensed volume and no horizontal/vertical kinetic energy. The interlayer interface (z_i=\ell_0\ln(p_{b,0}/p_{t,0})\) evolves after every mass/thermal step. The formal free-top isothermal tail has infinite geometric extent but finite pressure integral, mass, geopotential and mean position (top (p z\to0)). This is an analytical hydrostatic column assumption, **not** an actual upper-atmosphere height, exosphere, atmospheric escape model, or a proposed climate grid. Real temperature/profile, condensation distribution and transport within each layer unresolved. Saturation is the existing Q55 layer-base pressure quadrature, not spatially integrated local saturation; effective g used only as adapter to earlier saturation EOS, actual gravity remains 3.71. Current dry composition R=188.92 J/kg/K inherited; not recomputed IX composition.

Consequently **the total hydrostatic column energy is the sum of H**, because internal interface terms telescope and bottom (z_b=0). Q55's old (H+g\sigma z_{fixed}\) book cannot be used unchanged: it would count pressure-volume and gravity twice for this hydrostatic enthalpy convention.

Finite moving-interface accounting follows exactly:
```text
Δ(p_i z_i) = p_i,mid Δz_i + z_i,mid Δp_i
ΔE_upper = ΔH_upper + pressure_work + mass_geopotential
ΔE_lower = ΔH_lower − pressure_work − mass_geopotential
Δp_i = g Δσ_upper
```
The first term represents pressure work when the lower layer expands/contracts; the second is geopotential accompanying signed mass through the moving interface. Both are evaluated from the actual pre/post hydrostatic states, with no arbitrary clipping. They cancel across the closed interface. The equal mass two-way donor mixing, finite condensate fallout and ground source are steps on the shared extensive H and mass/species book. The downward condensate carries its actual phase enthalpy. Unlike Q55, an extra (mg(z_{upper}-z_{lower})) heat source is **not** added to H, because H already includes the hydrostatic energy integral; this would inject net energy. The descent path, droplet velocity/drag and dissipation partition inside each layer are not resolved. External upper cooling is prescribed 80 W/m² (not radiation); internal sensible/soil conduction transfers retained from Q55 opposite signs, source Q45 pressure ratio held only during each finite source step then recomputed.

## Actual tests

Initial all-vapor 25/5 kg/m², 285/245 K, dry weights 60:40 at total pressure 16111.3 Pa, upper 6418.55 Pa, ground 2 kg/m² at 285 K, deep 280 K; same conditional stocks and **initial enthalpy** as Q55. Initial evolving hydrostatic interface 13.54088 km, mean positions 5.74631 /26.06875 km; these are finite model pressure geometry, not measured cloud altitudes. Q55 comparator uses same stocks and H but its old H+fixed-G energy book is not equal to Q62's physical hydrostatic energy (no claim of same total E across incompatible conventions). Both use identical exchange coefficients, prescribed cooling and time. The 6 h stand is deliberately conditional, not a reconstruction of current IX regional profile.

The pressure pulse transfers an actual finite 50 kg/m² parcel from lower to upper with donor species and H, no added mass or heat. Upper pressure rises 185.5 Pa; interface geometrical displacement and signed pressure work follow the new stocks/phase. A separate +5 MJ/m² lower heat pulse at unchanged mass/pressure tests true expansion work, increasing upper physical E without altering upper H. Independent quadrature of the hydrostatic potential integral checks actual source parameters and these two perturbations. Closed dry/wet and gauge shift controls verify bounded conservation.


| Six-hour conditional case | Lower/upper T K | Upper ice g/m² | Ice transferred down g/m² | Interface m |
|---|---:|---:|---:|---:|
| Q62 dt150 |284.25091/244.93525|90.677|97.773|13511.162|
| Q62 dt300 |284.25253/244.93526|91.868|96.577|13511.227|
| Q62 no fall dt300 |284.39518/244.93557|187.578|0|13516.499|
| Q62 no cooling dt300 |284.40451/245.85711|0|0|13516.942|
| Q62 no ground material exchange dt300 |284.29364/244.92831|90.419|94.799|13507.004|
| Q55 fixed geometry, same initial H dt300 |284.25497/244.93526|91.865|96.576|13356.474 (fixed reference)|

First positive upper ice at accepted 4350 s in dt150. Upper condensate transferred down reevaporates in warm lower box; zero atmospheric ice/liquid reaches ground. Ground loses 580.566 g/m² and freezes to 267.75703K; finite remaining 1.41943 kg/m². Conditional cooling phase increment 262.405 g/m² net over cooling substeps, distinct from physical fall. During dt150 total signed interlayer work into upper −190743.89 J/m²; falling condensate substep work −34659.44 J/m² and mass-geopotential −4905.18 J/m² (both opposite into lower). These are not new external energy. Q55 and Q62 closely agree here because the finite uncalibrated water stock is small; Q62 improves energy meaning and evolving pressure geometry, not an asserted large weather shift.

For physical-energy comparison, both starting states with the same H and same hydrostatic pressure/thermal profile have identical physical energy evaluated as Q62 U+G: 1.0201044456 GJ/m² including surface/deep. Q55's old fixed-position book instead starts at 1.1058336433 GJ/m² (85.7291977 MJ/m² more); on that book it is conservative, but this **is not the same physical energy convention**. Independent Q55 final enthalpy reconstruction from T, dry, vapor, ice and liquid plus ground/deep states evaluated by the hydrostatic integral exposes its old approximately +4785.57 J/m² surplus after the known cooling, equal to the Q55 extra gravitational fall heating. Q62 closes the physical-energy ledger without this extra source. This is a same-physical-energy starting state comparison under a single hydrostatic interpretation, not artificially lowering Q55's initial temperature to equalize its incompatible numerical ledger.

50kg/m² parcel pulse: actual pressure +185.5 Pa upper, interface −419.189m, upper interlayer work −2.729463 MJ/m² and mass geopotential +2.472954 MJ/m²; signed budget residual 1.19e−7 J/m². Heat pulse +5 MJ/m² lower H: unchanged pressure, interface +121.908m, upper H unchanged while physical upper E increases +782473.63 J/m², lower physical E increases 4217526.37 J/m². Independent numerical integration of G agrees within 5.96e−8 J/m². This tests adjustment as well as weighting. It is not a forecast of the actual speed of hydrostatic adjustment; it is instantaneous closure.

Refinement dt600→300 vs300→150: airT .003343→.001614 K, W 2.392→1.191g/m², ice2.385→1.191g/m², interface z .13615→.06544m. dt150 dry/water/energy residual ≤2.73e−12kg/m² /4.62e−14kg/m² /1.07e−6J/m², interface layer ledger ≤1.77e−7J/m². Closed dry/wet exact zero residual. H gauge +800kJ/kg matched 1800s gives T difference5.68e−14K, W0, z≤1.10e−11m, G≤8.94e−8J/m². Guard rejects invalid dimension, nonfinite, negative/nonpositive dry mass and nonzero momentum. A local homogeneous phase box evaluated at p_base does not imply upper-tail saturation; near p→0 a uniform phase fraction may be inconsistent locally, so its vertical condensation profile remains unresolved.

## Next / reproduction

Q61 terrain dry horizontal work is separate. A real pressure-coordinate horizontal operator must account for pressure work, common finite geopotential flux, terrain reference, layer mass movement and moist equilibrium jointly; one cannot run the one-slab Q49 solver independently on both boxes. The current source/checkpoint uses stationary horizontal mass positions and no atmospheric kinetic energy or resolved force. Future tests include resting layered columns at varied terrain, lateral mass-pressure coupling, conservative adaptive layers, and saturation quadrature validation; no climate timescale or mobile runtime established.

From the repo root, actual research entry point:
```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python docs/research/Q-62/experiment.py
```
`results.json` contains 8 actual Q62 cases, actual previously published Q55 solver rerun with matched initial H, direct pressure and heating pulse checks, independent quadrature, common gauge, refinement and exact source SHA. Existing references Q55/Q49/Q45, Murphy & Koop (2005) DOI 10.1256/qj.04.94. No modification to user-facing Mars simulation.
