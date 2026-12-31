# Q-182 — actual two-layer atmospheric receiver, no separate 0.1 m stand

**Research only / IX unchanged.** Q176 showed reversible finite counterdiffusion in a closed small chamber, but did not return its water to an evolving atmospheric column. Here the exact Q170 terminal fine cell is continued with the **actual Q164 two-layer atmospheric/ground model** for 12 hours. The receiver is the existing lower column itself; no permanent 0.1 m chamber, external water, dry-gas replenishment, or thermostat.

## Finite source and thermal/pressure coupling

Source is one exact Q170 archive/cell/end state per experiment, with TES day or night thermal conductivity already inherited from Q158. Actual MOLA area, radius (from archived spherical moment arm), elevation, atmosphere, top and deep substrate enthalpies, one top pore-layer water mass and volume. Other pore layers and outside regional cells are **inactive** in this narrow local continuation, not another active source. No claim of global horizontal transport.

At opening, carve actual dry and vapor mass from the existing lower q8 at its archived model pressure and temperature into the actual pore void. Condensed phase Q170/Q51 is re-expressed in Q45 finite internal energy at its same archived T and phase; the original difference of caloric gauge/load plus opening gas H−U is retained as a **fixed** offset, not heat. Initial gas momentum is removed exactly once, relative axial reaction added to existing Q45 ground J. Same common geopotential datum applies to pore and atmosphere; the old Q170 pore bed/capillary offsets remain inactive. No new stock. The opening re-map is checked against the exact old selected condensed stock and column; a local experiment, not a reconstruction of evolved whole-world totals.

Per macro step (1200 s, 600 s refinement) run the original Q164 operators: Q114 vertical mixing/fall, Q126/Q132 spectral/solar heating with actual continuing Q11 absolute clock, TES multilayer substrate conduction, original Q45 ground settling/deposition/evaporation. Then advance the rigid pore U, dry CO₂ and water via microsteps (10 s or 5 s) with existing Q170 pore thermal conductance, subtracting heat once from finite surface enthalpy. Saturation/ice/liquid/vapor partition and void expansion solved by Q45 EOS, implemented scalar-equivalent to Q176 and checked independently against it. Accepted surface path is cold; if warm root unsupported it rejects rather than forcing phase. Both heat and signed water transfer can change with actual state.

Conditional Q20 F molecular or B Bosanquet coefficient extrapolation, using actual top-layer overlap half-depth as **hypothetical** path and assumed Q170 projected contact fraction once, without extra porosity factor. Equimolar counterdiffusion: vapor outward dm, dry return dm·Rv/R; vapor and dry enthalpies upwind, incoming pore gas relative KE in finite energy ledger, gas emitted from terrain at rest, reaction axial momentum to existing ground J. Actual finite q8 updated and pressure phase projected; Q114 lower/upper pressure-work products audited separately. No independent physical torque, Darcy flow, thermal transpiration, new pore-gas pressure-flow coefficient, measured hydraulic permeability, or field vent.

Ambient intensive state lagged within each macro only. Current finite gas stock checked per microstep; reject >0.1% macro net change in ambient constituent, vapor donor crossing, unsupported pore expansion or gas vapor mole fraction >2%, pressure mismatch >10%. Strict measured-only branch rejects actual ~18.7 kPa and cold T outside Q20 Hudson lab support ([Q20](../Q-20/README.md), 294–5899 Pa/248.4–261.3 K). Therefore **conditional sensitivity** even when numerical checks pass; not a field rate or predicted depletion. A zero-connected pathway remains a real alternative.

## Results (per actual fine-cell m², not a planet extrapolation)

| Law / source | Accepted duration | Gross outward kg/m² | Gross inward kg/m² | Net outward kg/m² |
|---|---:|---:|---:|---:|
| Sealed same day source | 43200 s | 0 | 0 | 0 |
| F same day source | 43200 s | 4.46713e−6 | 1.18670e−6 | +3.28043e−6 |
| B same day source | 43200 s | 7.00805e−6 | 2.08404e−6 | +4.92401e−6 |
| F refined first 21600 s | 21600 s | see results | see results | +4.50001e−6 |
| F coarse same 21600 s prefix | 21600 s | see archive | see archive | +4.46606e−6 |
| Night heldout F | 43200 s | 0 | 6.29315e−6 | −6.29315e−6 |
| Night heldout sealed | 43200 s | 0 | 0 | 0 |
| Strict measured | 0 (rejected) | 0 | 0 | 0 |

Flux reverses in the same actual day chronology; net outward is smaller than gross evaporation. Refined 6h net differs ~0.76%. Actual surface ground water starts 2.27384e−5 kg/m²; sealed end 0.001623498; F end 0.001623599. Actual atmosphere water starts 0.188801531 kg/m²; sealed end 0.187200772; F end 0.187203951. The much larger ongoing ground deposition comes primarily from **prior atmospheric stock** (not pore vent): F additional surface water vs sealed ~1.0081e−7 kg/m². Actual pore ice remains ~1.984124 kg/m²; no liquid or river. Pressure mismatch in day F <1.78%, but pressure and ice temperatures remain far outside measured Q20 regime. The night case is an independent actual archive/cell, not additive. See exact final results and strict rejection in `results.json`.

`F.npz` and peers archive every accepted macro (all q/s/td/y, raw gas packet state, actual original Q164 pre-contact receiver, pressure work, phase root, 34-column history). Columns: t, TOA; heat to pore, signed vapor, dry return, signed vapor H, signed dry H, gross out/in, dt; pore phase T,V,I,L,void,pdry,pvap; soil T,L; pore pressure min/max/mismatch; exposed ground fall/evap/deposition; four per-step and four cumulative D/W/E/J residuals; microstep count. All units SI. Independent verifier audits actual source lineage, exact Q176 phase inverse, mass/energy/J, both pressure-work factors and independent native Q164 replays at first/last macro. 
```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B experiment.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B verify.py
```
Research GO for the finite reversible column control only; **NO-GO geographic vent, runtime or IX**.
