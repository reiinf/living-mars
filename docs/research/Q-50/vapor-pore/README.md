# Q50: finite pore-water vapor, NaCl phase and hydraulic feedback

**GO** conditional numerical stand. **NO-GO** kinetic rate, atmosphere/pore transfer calibration, geological inference, live IX. Q48 cold pore hydraulics becomes responsive to locally generated vapor pressure; it is not prescribed as an atmospheric pressure. No gas pathway between cells or atmosphere, no replenishment, no Henry, no carbon reactions. Sealed ideal gas only (the vented Q48 boundary would require explicit open H2O/inert mass, enthalpy and work, not an infinite vapor source). Input liquid/ice access is a scenario choice, not inferred from permeability.

## Sources and narrow support

* N. N. Akinfiev, M. V. Mironenko, S. A. Grant, *Thermodynamic Properties of NaCl Solutions at Subzero Temperatures*, J. Solution Chem. 30, 1065–1080, Dec 2001 (copyright 2002), [DOI](https://doi.org/10.1023/A:1014445917207), [author copy](https://www.researchgate.net/publication/226193918_Thermodynamic_Properties_of_NaCl_Solutions_at_Subzero_Temperatures). Equations 2 and activity definition p.1077; Table I Aphi and Table II beta0, beta1, C. The source fits combined thermodynamic experiments and independently reconstructs liquidus (not measurements of vapor pressure in Mars regolith); measured apparent heat capacity ranges 0.2–6 mol/kg and measured volumetric range 0.08–6 mol/kg. Table I uses pure-water limiting slope; Table II pressure standard model at 1 bar. Extracted rows, unscaled:

| Celsius | Aphi | beta0 | beta1 | C |
|---:|---:|---:|---:|---:|
| 0 | .3764 | .04957 | .2465 | .002567 |
| −5 | .3737 | .04164 | .2366 | .003135 |
| −10 | .3709 | .03218 | .2240 | .003825 |

Linearly interpolate within these three printed rows only. phi=1−Aphi*sqrt(m)/(1+1.2sqrt(m))+m(beta0+beta1 exp(−2sqrt(m)))+2C m²; aw=exp(−2m phi/55.50837). Guard m=0..3 mol/kg and T=−10..0°C even if ice coexists; no extrapolation to concentrated or hydrate-bearing solution. The 3m restriction is conservative Q50 selection, not the physical solubility. At −5°C m1, aw=.9677415. Reference parameterization is applied conditionally without fitted low-pressure corrections. No pressure-specific validation; at 10 kPa difference vs 1 bar the scale of a pure-liquid Poynting correction ~18e−6 m³/mol*90kPa/(RT)=0.00072 in log fugacity, not a proof that all activity/model corrections are small. Pc !=0 rejected on active vapor branch (no Kelvin geometry). Pure ice only extends to Q48 lower limit −35°C.
* D. M. Murphy and T. Koop 2005, *Review of the vapour pressures of ice and supercooled water for atmospheric applications*, QJRMS 131, 1539–1565 [DOI](https://doi.org/10.1256/qj.04.94), [author manuscript archive](https://zenodo.org/records/1236243); eqs 7 and 10 for ice and supercooled liquid, SI Pa and K. The liquid curve is a thermodynamic reference reconstruction, not direct aqueous-NaCl vapor pressure. No claiming the pressure data identify transport coefficients. We use 2.5008 MJ/kg near melting for vaporization enthalpy as rounded reference only. Ideal rigid nonlinear H2O Cv=3R is a transparent heat-capacity approximation, ignores vibrational increments. Fixed reference internal-energy offset U0=Lv0 Mw−R T0 (neglect liquid pV). Q46 frozen phase energy is likewise conditional; do not identify an exact salt-solution chemical potential/enthalpy potential from the piecewise model.

Q48's empirical liquidus and new activity source may differ slightly. At supported ice/brine coexistence, water chemical potential equals ice, so select ice saturation pressure exactly. For single-phase brine, use aw*p_liq. Direct independent check at −5 and −10°C of source-derived liquidus activity against p_ice/p_liq is within 1% in this domain. If branch discontinuity prevents an equilibrium root, reject instead of smoothing. Dry pure-water packet with insufficient stock has Pv≤Psat exactly by exhausting its condensed stock; no nucleation delay assumed; dry salt/hydrate exposure is unsupported and rejected. The hydrate volume and hydraulic closure remain Q48; unsupported active vapor states stop the solve rather than pretending hydrate cannot absorb/desorb.

## Operator and conservation

Actual imported Q48 `step` uses each cell's fixed-composition gas packet with pressure (n_i+n_v)RT/Vvoid. The mixture implements Q42 Gas interface: effective Cv=(n_i Cv_i+n_v Cv_v)/(n_i+n_v), constant during that substep, adiabatic T' = T(Vold/Vnew)^(R/Cv). U=n_i Cv_i T+n_v[U0+Cv_v(T−T0)]. This carries water vapor latent reference through all Q48 gas-volume work; for fixed composition the reference cancels in work. Gas energy is not a new external heat source.

Next, on explicitly accessible surfaces, local equilibrium solves finite water Wtot=Wcond+Mw nv and combined internal energy Econd+Ugas at common temperature, using actual Q46 phase inversion via Q48 `Pore.state` and the actual phase volume (ice, hydrate, halite plus liquid). Total pore volume fixed; external work zero. Gas internal energy gains are condensed energy losses and vice versa; no duplicate latent subtraction. Recompute partial pressure and total pressure, then apply next real hydraulic step. Temperature equality and instantaneous vapor equilibrium are conditional fast-interface limits, not rates. No path to atmosphere. Disable exchange and the dry gas analogue gives identical actual Q48 trajectory for a nonzero head and thermal conduction; inactive access does not even thermalize the gas. No water and no vapor gives exact no-op. Water-vapor equilibrium upper bracket bounds pv by 612 Pa, volume by pore V and T by 238.15K, or finite total water. Endpoint candidate may leave supported domain even when a solution exists; this is a conservative rejection, not a claim no solution exists. Q48 source's pressure/flow and volume reserve guards still apply.

Geometry: 5 L conditional pores, initial W 1 and .5 kg, salt .04 and .025 kg, −2 and −7°C, substrate heat capacity 10kJ/K each, liquid throat radius .4mm, length .1m, viscosity .004Pa s conditional as Q48, one tube, vulnerable fraction .1; initial dry inert head 10kPa in each. Receiver ice volume .312945 L (computed phase), larger than .2L vulnerable volume when set .04 => blocked hydraulic path even if vapor access is allowed. No real throat geometry assumed.

## Results (900 s at dt15 s)

| Conditional benchmark | Signed net stream water (g) |
|---|---:|
| No access to either gas (dry Q48) | 0 |
| Both interfaces accessible | .538243 |
| Source only accessible | 1.558775 |
| Tube count zero | 0 |
| Ice-blocked vulnerable fraction .04 | 0 |
| Both, dt7.5 s | .542715 |
| Reversed cells | −.538243 |
| Both, initial inert 3 kPa | .541393 |
| Both, K=5 W/K conductive link | .456469 |
| Initial receiver Pv700 Pa (not same total initial head) | .503296 |

Start equal gas pressure and no liquid pressure difference in dry case. Evaporation at both sites gives different saturation pressures because temperature and phase differ. After active exchange, the warmer source has higher pressure while colder receiver gas has lower pressure; after 900 s total P10514.547/10339.739 Pa, vapor partial P516.066/338.320 Pa. Therefore finite hydraulic flow appears in this conditional stand even without an initially imposed dry head. This does not imply continuous transport: finite sealed gas compresses, heat and phase redistribute and coupling can reverse. First time step runs the hydraulic operator before vapor exchange, convergence visible (refinement +0.83%). No forecast inferred.

Separate local controls:
* 1 kg water + .04kg NaCl, −2°C, Pv0: +16.4193mg vapor, −38.9445J condensed internal energy.
* 1 kg + .08kg NaCl −5°C mixed ice/brine, initial Pv800Pa: −12.7422mg vapor (condenses), +30.1710J condensed energy.
* Pure ice −15°C, dry gas: +5.42321mg vapor; −12.7658J condensed E.
* Initially dry pure-water site −15°C, Pv500Pa: 14.0443mg frozen deposit; +33.0591J condensed E.
* Pure ice stock .1mg −8°C evaporates entirely, gas Pv2.447Pa remains below saturation ~309.97Pa, finite stock respected.

Fresh IX context age149.658005 at 2026-12-30 17:02UTC: Valles 12.25595°C /15867.55Pa / Wliq7.94172kg m⁻² salt .12; Hellas 13.70488°C /18376Pa / Wliq23.93123 salt .24; Olympus −17.66971°C /2938.76Pa / Wliq.095627918 salt .025, ice1.886026. First two warm outside cold model; Olympus ~4.47 mol/kg conditional dissolved salt proxy above selected bound and temperature below brine range. **None are supported for direct application.** Scenario 3kPa only tests lower pressure head; not Olympus pore pressure, not regional permeability. Air pressure is not automatically trapped gas pressure. No vapor diffusion between cells, no vent mass/energy boundary, rate, nucleation threshold, capillary vapor activity, pressure correction, low-temperature/high-m salt solution or hydrohalite vapor equilibrium validation. These are next evidence gates.

## Reproduction
From this directory:
```
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python run.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python verify.py
```
Imports archived Q48/Q46/Q42 code, requires scipy. Results archive full initial/final states and selected trajectories, signed mass and mechanical/thermal/vapor ledger. 2356 independent assertions reconstruct SI state, phase and total stocks/energy, vapor pressures, source table rows, equal-head/no access and cut/ice closure, actual Q48 dry nonzero-flow interface equality, direction symmetry, active guard, refinement. Max absolute water residual 2.22e−16kg, salt 2.78e−17kg, inert 0 mol, total E4.66e−10 J, standalone exchange E9.87e−12J, independent void8.67e−19m³, vapor equilibrium7.28e−12Pa, dry Q48 E/T/flow exactly equal. Phase E inverse worst 2.53e−8J. Results and code research-only, no IX integration.
