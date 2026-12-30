# Q38 LM01 — finite receiving-mixture/solid thermal coupling (research only)

**GO for conditional numerical research; NO-GO for changing IX or asserting a regional forecast.** Q34 treated all 30 kJ/K of the receiver's solid as instantly coupled. Q36 established dry-material and geometry sensitivity for a prescribed surface temperature, not a coupled moving-brine solution. Here a finite solid and mixture exchange energy while the Q34 water/solute, gas compression and optional venting, conditional CO₂ solution, and saline freezing ledgers evolve. No new regional material, field contact geometry, hydraulic pathway, Henry data or geologic heat source is established.

Solid volume .02 m³; the hypothetical 5 L receiver and donor packets/rates, reference states, phase relation, gas equation, vent and solution internal energy are exactly Q34. Solid starts −8 °C unless warm control. The dry baseline retains Q34 Cv=1.5 MJ/(m³ K) with InSight measured k=.039 W/(m K) as in Q36, not a measured pair or local Valles/Hellas property. One face A=.2 m², L=.1 m compared with a short-path distributed packing of nonoverlapping elementary slabs A=2 m², L=.01 m: same V=A L and dry heat stock. Both maintain prescribed effective contact from the beginning, not growing wet area. There is NO external boundary forcing, heat input from Sun, deep geothermal flux, material phase change in the dry solid, mixed convection or measured freezing-front resistance. T of far face has zero flux; only finite donor, capillary/pressure input and outgoing gas enthalpy affect combined energy.

For N uniform solid control volumes, capacity C=Cv V/N; each interior face conductance k A/dx; boundary exchange G=A/(dx/(2k)+1/h), with perfect contact h→∞ default. Backward Euler gives the solid solution affine in unknown final mixture T. At each step after the Q34 material operators solve a scalar mixture enthalpy root simultaneously with the solid energy increase. Each face flux is applied once; receiving mixture enthalpy explicitly excludes dry solid (instant mode includes it and disables separate solid storage). The independent interface residual compares solid storage change against dt G(Tmix−Tsurface-node), with no double-counted compression work. Cold Henry extrapolation is unchanged from Q34 and explicitly scenario-only, not an empirical fit. No inference of permeability or contact from k.

## Conditional curves (dt=15 s, N=40)

Entries are total admitted water / ice in kg; ice is included in water. All sealed unless labelled vent. 24 h here is elapsed stand time, NOT a calendar day or future global model age.

| Site packet / contact | 1 h | 4 h | 24 h |
|---|---:|---:|---:|
| Hellas instant Q34 | .265/.235 | .268/.238 | .268/.238 |
| Hellas one face | .581/.064 | 2.684/.112 | 3.173/.315 |
| Hellas distributed | .264/.235 | .268/.238 | .268/.238 |
| Hellas no contact | .661/0 | 2.936/0 | 3.295/0 |
| Hellas one-face vent | 1.215/.057 | 4.555/.091 | 4.919/.296 |
| Hellas distributed vent | .687/.458 | 3.843/.609 | 4.873/.601 |
| Valles instant Q34 | .323/.264 | .335/.273 | .335/.273 |
| Valles one face | .730/.039 | 2.848/.022 | 3.163/.208 |
| Valles distributed | .326/.264 | .335/.273 | .335/.273 |
| Valles no contact | .575/0 | 2.347/0 | 2.921/0 |
| Valles one-face vent | 1.269/.017 | 4.540/0 | 4.916/.141 |
| Valles distributed vent | .763/.424 | 3.929/.465 | 4.877/.431 |

The one-face run allows far more water to enter before cold solid equilibrates; dissolution, freezing and compression change the driving pressure. In Hellas even with *less* instantaneous freezing, its **total** ice after 24 h is actually greater than the instant run. The instantaneous-solid scenario is not a universal bound on final ice because it changes how much water enters. In Valles, more water enters but total ice remains lower. The solid becomes warmer, not mysteriously colder: subsequent freezing is caused by finite heat redistribution into still colder interior, not an energy source. Inspect solid profiles and donor balances; no infinite water, vent replenishment or externally imposed temperature.

At fixed one-face geometry, conditional cold Henry multiplier .5 vs 2 changes 24h Hellas water .340 vs 3.983 kg, Valles .486 vs 3.937 kg! This is larger than many thermal differences and forbids identifying actual thermal parameters from net uptake without cold chemistry. Warm control has zero ice; no-freeze control allows subzero unfrozen phase by construction. Q36 alternative hypothetical dry pair InSight k+α gives Hellas ice .246 kg at 24h, Phoenix proxy .358; neither identifies wet conductivity. Full 14 controls × 2 sites × 3 horizons.

## Verification (rerun after cloud restart)

* Exact same-input Q34 comparison uses imported unmodified Q34 function, not a new baseline. 8 comparisons (2 packets × sealed, vent, warm, no-freeze) match selected outputs exactly (max numerical difference 0).
* Independent reassembled primitive state ledger (not model's state evaluation) for all 84 trajectories/horizons: max absolute water residual 1.61e−15 kg; salt 1.39e−17 kg; total CO₂ 1.73e−18 mol; inert 3.80e−19 mol; volume 7.59e−19 m³; combined energy 3.52e−5 J; solid storage 5.83e−11 J; interface 1.39e−10 J. Dry/disconnected bodies remain isothermal and admit zero; no-contact solid unchanged, no-freeze has zero ice, sealed no vent.
* Independent analytical Q36 fixed-boundary slab series checked 2 geometries × 4 resolutions × 3 horizons; finest N=160 dt=7.5 s maximum relative error 0.0522%. Coupled convergence varies spatial/temporal resolution separately; one-face 1h Hellas water goes .61670 (20/60s), .59064 (40/30), .57983 (80/15), .57516 (160/7.5), .57329 (80/3.75), so coarse values are not exact. At fixed dt=7.5, 80→160 cells shifts only .000261 kg. One-face 4h Hellas 2.68446 (40/15), 2.67404 (80/7.5), 2.66993 (80/3.75), Valles 2.84777→2.84152→2.83893; reported broad contrasts are robust but 15s results are not final-resolution forecasts. Distributed 4h values agree within ~1.1e−6 kg.
* Deliberate high-k numerical limit (k=1000 W/mK, NOT a material claim) validates finite solver independently against Q34 after a short 180s interval, with dt 5→1→.25s: at final refinement absolute differences water <1.2e−6 kg, ice <7.8e−7 kg, pressure <.032 Pa, T <.000220°C (not exactly identical because finite k and split operators).
* Additional hypothetical interface resistance sweep: dimensionless λ=(1/h)/(L/k)=.1,1,10,100. No field value assigned. Distributed Hellas at 1h changes from .2343 kg ice (perfect-contact refined) to .2357 at λ=1, .0497 at λ=10, zero at λ=100. One face even λ=1 yields zero ice at 1h; not assumed to be the actual film/ice-layer resistance. This shows prescribed effective contact and thermal geometry cannot be collapsed to bulk k alone.

## Topology cross-factor

At q=.14 in the Q38 sibling's synthetic same-volume tube network, uniform coating conductance ratio .0196, spanning lumen perimeter fraction .37417; corridor .41667 and .13889 respectively; transverse cut zero spanning G. Apply these ratios as independent static conditional factors of inlet conductance and *effective* face conductance, not thermal k or directly measured contact area. Disable original Q34 ice-resistance relation to avoid counting both factors; still account ice by mass and phase. Factorial swapping contact fraction and inlet scales at same geometry, and then the same volume at both path lengths, separates hypotheses. It is not a moving network or evidence of actual wall-area correspondence. See matched.py and matched.json.

| 4h same-volume packet | hydraulic factor/contact proxy | L=.1 m water/ice kg | L=.01 m water/ice kg |
|---|---|---:|---:|
| Hellas | uniform/uniform | .10211/.08224 | .12527/.11392 |
| Hellas | corridor/uniform | 1.76499/.11599 | .26791/.23779 |
| Hellas | corridor/corridor | 1.92354/.09845 | .26791/.23779 |
| Valles | uniform/uniform | .11265/.07913 | .13174/.11366 |
| Valles | corridor/uniform | 2.04663/.04758 | .33510/.27261 |
| Valles | corridor/corridor | 2.14903/.02831 | .33510/.27261 |
| Both | cut/any | 0/0 | 0/0 |

At L=.1 m a hydraulic change alone strongly changes admission, with contact proxy held fixed; a contact-only change at fixed corridor inlet alters ice and flow together. Short-path corridor geometries converge toward instant thermal control. This is a static factorial, not proof ice morphology or contact fraction are independent in nature.

Reproduction: from repo, Python with scipy/numpy: run `python -B docs/research/Q-38/conduction/run.py`, then `python -B docs/research/Q-38/conduction/verify.py`, `python -B docs/research/Q-38/conduction/refine.py`, and `python -B docs/research/Q-38/conduction/matched.py`. No live/index/archive code touched.
