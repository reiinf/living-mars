# Q-188 — an initial finite sensible-heat reservoir in physical joules

**Research only / IX unchanged.** No conversion of the existing global `remainingHeatDegreeEq` into joules, no artificial constant geothermal flux, no later rescue. This is a separate opening counterfactual using an already existing trial fine water-column state. One finite initially hot solid slab is declared once and then exchanges heat by conduction. It cannot regenerate energy. The old global source is not activated or added to this ledger.

## Primary anchors and what they do NOT establish

* [Horvath et al. (2021), Icarus 365:114499, §4.2 author preprint](https://arxiv.org/pdf/2011.05956), pp. 26–28: the possible Cerberus Fossae pyroclastic deposit occupies 221 km² and six thickness/area estimates span 1.1–2.8×10⁷ m³. These are modeled deposit dimensions, not source magma volume, depth or temperature. Derive mean analogue thickness **0.049774–0.126697 m** only. The actual simulated impact/heat release is unknown. This is not a geographic Cerberus deposition, no claim of present eruption, nor any claim an actual heat pipe connects Cerberus to Hellas.
* [Grott et al. (2021), JGR Planets](https://doi.org/10.1029/2021JE006861): direct InSight cold-soil conductivity 0.039±0.002 W/(m K), measured over roughly 0.03–0.37 m; c=630 J/(kg K) is an adopted value. Not measured at hot-source T, and not a measurement of the Hellas/Cerberus material.
* [Robertson and Kerr (2012), JGR Solid Earth, author copy](https://openresearch-repository.anu.edu.au/bitstreams/fdebe0e0-833e-4a65-b198-e9969b9e834a/download), Q02B comparison: 1200 J/(kg K) used as conditional scale for lava. No latent heat or magma crystallization modeled.
* Q02B conditional density range 1000–3000 kg/m³, c=630–1200, initial excess ΔT=200–1000 K. For a **hypothetical** body with full analogue volume, `ρ V c ΔT` gives 1.386×10¹⁵–1.008×10¹⁷ J. No measured actual impact energy, no probability interval, no guarantee this hot-body configuration exists. Q02C thermal wave response distinguishes finite-conductive penetration from a prescribed boundary step. Q158/Q164 TES local conductivity and volumetric heat capacity are separately conditional, not extra source properties.

## Geometry and finite conduction

Use actual Q182 opening from Q170 final single fine cell, exact q8 moving local two-layer atmosphere, Q45 surface phase, deep TES multilayer thermal state and existing finite pore water. Other cells/pore layers excluded, no GRS bank duplicated. Actual cell is Hellas (night heldout another cell); numerical source placement is a local **control**, not an inferred real thermal map. The hypothetical contact footprint is 10% of one actual cell, not 221 km². Source volume `f A (V_analog/A_analog)` and material mass `ρ V_local`; total physical excess energy `ρ V_local c ΔT`. No equal distribution over Mars.

The slab lies immediately below the existing deepest Q164 layer; source thickness is divided into 4 or 8 equal finite layers with capacities per receiver m² `f ρ c dz`. The cool-side half-cell thickness and actual conditional TES λ set one resistance; source-side half-cell thickness and declared cold-soil analogue k set the other. Shared contact `K=f/(½ dz_ground/λ+½ dz_source/k)`; internal slab `K=f k/dz_source`. Bottom insulated (no deep external supply). Homogenized across the same receiving coarse cell, not an actual subpixel temperature map. Source material is an inert sensible-only conditional solid, no latent heat, melt migration, chemistry or radiative loss directly from slab; constant k/c deliberately not validated at hot temperatures. In particular high control temperatures are outside cold-soil measurements and not claimed physically accurate.

Backward Euler simultaneous finite conductive network of actual deepest layer and all source layers, shared oriented face heat `dt K(T_right,new−T_left,new)`; every receiver gain equals source loss. Maximum principle, exact capacities and finite energy; no thermostat or prescribed release duration. Substrate temperature outside original Q45 domain rejects before updating. Source may absorb heat if colder than adjacent ground; no positive-flux clipping. At each step pass source-updated actual substrate to unmodified Q182 native sequence: actual Q164/Q126/Q132 spectral/solar clock, Q114 vertical exchange and settling, Q45 surface moisture and TES layers, finite Q182 sealed pore thermal/phase evolution. Source is the only opening heat alternative (besides the same prior trial states); no extra water, CO₂, gas, momentum or impact event. Sealed pore gas isolates heat mechanism, so no extrapolated Q20 vent rate drives results. No horizontal sphere update.

All reported heat is physical SI: per actual cell m² and cell-integrated joules separately. Total energy ledger includes source absolute sensible energy at fixed common reference plus original Q182 fixed pore gauge; only original actual TOA is external after opening. Source excess remaining is computed relative to its frozen opening cold-bottom T reference (not a hard valve or energy floor). No geothermal background prescribed. Separate isolated-hot control retains a large initial heat stock but zero connection; must equal truly zero source exactly in actual atmosphere/soil/pore.

## Reproduction and QA

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B experiment.py --group a
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B experiment.py --group b
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B experiment.py --group c
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B verify.py
```
Sources frozen by parent archive hashes. Each NPZ holds all accepted states, every conductive flux and original receiver state. Independent QA solves geometry/capacity formulas, verifies each conductive face, energy and D/W/J residuals separately, Q176 independent phase reference, replays original Q182 at first/last macro, exact first 12 h parity against Q182 sealed, and exact isolated-versus-none. No production publication or IX integration.

## Result: energy in the source is not heat already delivered to water

Matched 88,775-s (one Martian sol) runs, same initial available water, no tuning for liquid. Numbers below are cell-integrated physical J; the actual area is 857,899 m², hypothetical connected footprint 85,790 m² in the day controls.

| Initial control | Initial excess J | Conducted into substrate J | Remaining excess J | Maximum bottom-layer K | Final surface K |
|---|---:|---:|---:|---:|---:|
| None | 0 | 0 | 0 | 190.9891 | 208.73833 |
| Large hot isolated | 3.91295e13 | 0 | 3.91295e13 | 190.9891 | 208.73833 |
| Small, ρ1000/c630/ΔT200 | 5.38031e11 | 4.69986e11 | 6.80452e10 | 197.9757 | 208.77363 |
| Large same material and ΔT | 1.36953e12 | 6.20247e11 | 7.49286e11 | 201.0509 | 208.77452 |
| Large hot, ρ3000/c1200/ΔT1000 | 3.91295e13 | 5.22280e12 | 3.39067e13 | 279.1030 | 208.99544 |

Small source geometry is 4,270 m³ actual conditional source body; large is 10,869 m³. Only about 87.35% of the small source excess is transferred over one sol; merely 13.35% for large-hot. Even the intentionally extreme hot source heats bottom to ~279 K, **not the existing top pore ice or exposed surface to melting**. Final pore T in none/small/large-hot is 208.750/208.775/208.930 K, no liquid. The large source's final surface is only +0.257 K versus no source. This separates initial energy, delivery rate, finite receiving capacity, and physical local transport. Larger volume does not deliver heat in proportion to its initial stock over the first sol. Nothing here proves how long such a body could physically remain hot, or can create a planet-wide climate shift.

Small refined (8 source layers / 600 s vs 4 / 1200 s) first 43,200 s prefix: delivered 429,122.55 vs 425,533.58 J/m² (+0.843%); simultaneous space/time refinement, not independent convergence proof. See exact heldout and phase results in per-group JSON. No claim of river or sustained liquid; no activation in IX.
