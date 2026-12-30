# Q55 — finite two-level atmosphere and ground (research only)

**GO as a constrained vertical mass/enthalpy experiment. NO-GO for weather, precipitation, real altitudes, geographic fields, or canonical IX.** This is not a two-level general circulation model. Q49's actual nonlinear stable mixed-phase equilibrium is called for every atmospheric projection; Q45's actual water/material interface and ground/deep enthalpy state are called at the lower boundary. The earlier horizontally integrated column is not relabelled as a cloud layer.

## Equations and domain

Two finite boxes with state ((\sigma,H,W,V,L)), dependent ice (I=W-V-L), dry mass (D=\sigma-W), zero horizontal/vertical kinetic energy, and actual pressure representative at each layer **base** (p_j=g\sum_{k\ge j}\sigma_k). Top pressure is zero. This is a one-sided pressure quadrature, not a local pressure-height field. The initial weights split dry mass 60:40 and use a prescribed stable 285/245 K temperature gradient. The Q49 equilibrium solver sees the layer base pressure via (g_{adapter}=p_j/\sigma_j), rederived as weights change; this is solely an adapter for its integrated saturation expression and never the physical gravitational acceleration. Q45 ground interface sees the lower/base total overburden; its ratio is frozen within the individual exchange substep and rederived afterward. The finite-step pressure approximation is included in refinement tests. Dry R=188.92 J/kg/K, cp=735 J/kg/K are inherited research constants, not dynamically derived IX composition.

The low and high representative energy positions are fixed (z_0=0) and (z_1=R_d T_{low,0}\log(p_{low,0}/p_{high,0})/g) from a dry, isothermal lower-layer hydrostatic reference: 13.356 km in this case. This is a bookkeeping altitude, not a calculated observed cloud altitude. The mass-weighted hydrostatic pressure constraint is checked every stored sample. No evolving geometry, vertical acceleration, resolved pressure work, convection, entrainment, drag or precipitation microphysics is claimed.

* Counter-exchange samples an equal finite whole-parcel mass from each layer, (f=\min(\sigma_0,\sigma_1)(1-e^{-k_m\Delta t})). Its net mass in each box is zero; each sampled enthalpy and species packet is exchanged, then projected at fixed new total energy. Opposite equal gravitational mass transport cancels locally in the selected fixed-position book; no vertical KE is inferred.
* Upper condensate alone transfers downward by (I/L\,(1-e^{-k_f\Delta t})). Donor loses actual phase enthalpy from Q45 stable caloric functions; receiver gains same enthalpy **plus** (mg(z_1-z_0)), exactly offsetting lost gravitational stock. Receiver may evaporate the transferred ice; no assertion of falling snow reaching ground.
* External upper cooling of (80\,W/m^2) is explicitly prescribed (not a wet-radiation solver or a real measured flux). Pure water, finite source. Q45 material exchange (k=3\times10^{-7}\,kg/(m^2sPa)), lower settling (10^{-5}s^{-1}), conditional interbox exchange (10^{-6}s^{-1}), upper settling (10^{-4}s^{-1}). Surface/deep capacities 40/200 kJ/(m² K); finite internal sensible H=.2(Ts−Tlow), conductive G=.5(Ts−Td), opposite signs in air/ground/deep. No calibration for actual IX.
* Energy inventory (\sum_j(H_j+g\sigma_jz_j)+H_s+H_d), dry and water inventories likewise finite. H is the inherited column enthalpy convention (not a local total internal energy PDE). The only external term is specified upper cooling. No horizontal momentum in this stand.

Both one-box comparisons preserve the same 4312.66846 kg/m² dry, 32 kg/m² water (30 atmosphere + 2 ground), and 1.105833643 GJ/m² total modeled energy. One collapses to z=0 with potential converted into enthalpy; another keeps the mass-weighted height, hence same total atmospheric enthalpy and GPE initially, handles net surface mass exchange cost (g\Delta\sigma z) from the ground energy, and uses the same source. The latter is a centered energy-box comparison, not a physical vertical surface model; both use the same total external cooling and finite stocks, neither resolves a temperature profile. In particular a warm one-box collapse is not evidence that the actual atmosphere would homogenize that way.

## Actual six-hour runs (dt=150 s, controls dt=300 s)

Initial pressure 16111.3/6418.55 Pa, lower/upper all vapor 25/5 kg/m² at 285/245 K, ground water 2 kg/m² at 285 K, deep 280 K. In the actual two-box run the first positive upper ice appears at accepted 4350 s (1.234 g/m²), the final lower/upper temperatures are 284.25339/244.93526 K; upper ice remains 90.674 g/m². Conditional transfer from upper box to lower totals 97.772 g/m² ice, with 4844.85 J/m² released gravitational energy. Upward net vapor from sampled parcels 253.996 g/m². Summed *net* ice projection increments due to the prescribed cooling substep are 262.405 g/m², not a separately added water source. Lower ice re-evaporates, none measured at ground. Surface evaporates 580.567 g/m² of finite initial stock and freezes; remaining 1.41943 kg/m², 267.75705 K.

| Actual case | Tair K (low/high or single) | Upper ice final g/m² | Upper-to-low ice g/m² | Surface water kg/m² / T K |
|---|---:|---:|---:|---:|
| two-box dt150 |284.253 / 244.935|90.674|97.772|1.41943 /267.757|
| two-box dt300 |284.255 / 244.935|91.865|96.576|1.41872 /267.757|
| one-box collapsed, matched energy |295.154|0|0|1.33661 /264.433|
| one-box centroid, matched enthalpy and energy |268.625|0|0|1.37642 /264.178|
| no exchange between boxes except settling |284.741 /244.261|126.901|149.256|1.42053 /267.882|
| no upper settling |284.395 /244.936|187.578|0|1.41807 /267.722|
| no ground mass exchange |284.296 /244.928|90.417|94.798|2.0 /284.037|
| no external cooling |284.405 /245.857|0|0|1.41807 /267.722|

Both one-box cases miss cold upper condensate despite equal aggregate stocks/energy: reduced phase/temperature representation matters. A no-cooling two-box run produces no ice; no-fall stores more ice; no-ground-mass-exchange still condenses aloft, so cloud formation is not invented by a surface water addition. **No ground precipitation is predicted.** The coefficients are conditional choices, not a droplet radius, terminal-velocity law, height-integrated opacity or geographic forecast.

Refinement dt600→300 vs300→150 gives max W difference 2.392→1.191 g/m², ice 2.385→1.191 g/m², air T .003283→.001584 K, surface water1.402→.708 g/m². Dry and wet closed zero-forcing controls show exact zero aggregate residual and no thermal drift. Across all cases absolute residuals remain near floating precision (full dt150 ≤3.64e−12 dry, ≤4.62e−14 water kg/m², ≤9.54e−7 J/m²; local ≤4.77e−7 J/m²). Independent direct upper donor analytic check at initially saturated stock 1.24905 kg/m² gave transfer36.915 g/m², GPE1829.231 J/m², mass error2.04e−15 kg/m², enthalpy error0; weight residual0; common enthalpy gauge +800kJ/kg gives temperature difference5.68e−14 K, W difference0 in 1800s matched complete run.

## Why Q49 horizontal transport is not stacked here

Q49's single-slab spherical pressure-gradient and reconstruction assume the slab's own hydrostatic weight (g\sigma), not the sum of overlying layers coupled through pressure-coordinate interfaces. Independent Q49 copies would use wrong overburden in the lower saturation closure, and adding the above adapter to its horizontal pressure-force operator would not supply missing interlayer thickness, vertical pressure work or boundary geopotential accounting. The present proof uses the **actual Q49 phase solver**, not its horizontal operator. Next: define mass/pressure-coordinate layer states, conservative hydrostatic thickness and coupled pressure-gradient work; test resting stratified hydrostatic columns, lateral mass and moisture convergence in a multilayer mesh, then couple to the Q45 source. Existing finite horizontal Q49 results remain valid in their single-slab domain.

## Reproduce

From repository root:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python docs/research/Q-55/experiment.py
```

`results.json` contains all 11 cases, complete budgets/time histories, independent heldout transfer and gauge checks, exact source hashes. Existing thermodynamic refs: Q45 Murphy & Koop (2005), DOI 10.1256/qj.04.94; Q49 stable mixed-phase latent/enthalpy and finite triple lever; Q45 actual ground material exchange. No wet optical model invoked, no new fitted observational physics, no canonical state mutation.

## Additional independent review

[Independent reviewer](peer-review.md) executed 919 checks on all archived budgets, actual source hashes, hydrostatic base pressures, independently reconstructed H+GPE and phase books; independent maximum whole-book E residual1.91e−6 J/m², W4.62e−14 kg/m², dry3.64e−12 kg/m². A distinct warm saturated upper-liquid heldout after finite fallout transferred 10.92847kg/m² from its existing liquid donor with correct enthalpy and gravitational energy (not the cold-ice original). Alternative centroid at z1700m independently balanced ground mass lifting energy. This is bounded two-box research only, not a fully vertically resolved dynamical atmosphere.

The reviewer flagged a minor missing nonfinite-duration guard. Added `not np.isfinite(seconds)`; all final 11 numerical scenario records and audit values were **exactly unchanged** on rerun (only source SHA in results updated), peer review 919 reproduced unchanged. New [3 invalid duration controls](duration_guard.py) reject NaN, Inf and negative time. Final column SHA256 `85a76885408afade7b9787376b01e70cd27918f227be1d95c8377fec7cd486a6`.
