# Q-194 — one initial source, multiple sols and thermal path

**Research only / IX unchanged.** Continue exactly the archived terminal Q188 finite-source controls. Source capacity, amount, temperature vector, geometry, material, contact, and already-delivered heat are inherited; no source is reinitialized or replenished after its initial Q188 opening. Start from exactly the last q8, soil/deep and pore state and Q11 clock. Same finite water bank. No conversion of live `°C-equivalent`, no geographic source claim, no rescue after failure.

## Model and controls

* Continue no-source, actual small conditional source, and extreme large-hot conditional source from exact Q188 one-sol terminal states for a requested five additional Martian sols (443,875 s). Nominal macro 3600 s and 60 s pore microstep; surface overshoot may refine, high-temperature unsupported state stops without mutation. A native 1200/10 s high-source prefix repeats the same opening independently. Pore gas sealed as in Q188 to isolate physical heat, not extrapolate unsupported actual geographic permeability.
* Matched isolated high source was already bit-identical to Q188 no-source column over its first sol. Because the unchanged Q188 source operator returns identity at K=0, its long trajectory equals the continued no-source one with unchanged isolated source T. Independent actual first/last replay verifies; no extra duplicate trajectory required. Explicit archive hash and remaining stock in controls.json.
* Two additional independent **time-zero** small-source stand controls compare source contact to deepest existing thermal cell center (0.218254 m) versus first deep thermal center (0.059524 m). Same exact Q188 original local state, source area, material, hot energy, finite capacity, equal receiving-node heat capacity and interface resistance; identical 3600/60 integration. Shallow placement is a separate *lateral* adjacent source volume, not relocated already-evolved deep source, not a second heat source, not replacing soil or existing pore water. Conditional geometry, not observed Martian depth. These reach six sols from initial time, matching length of the five-sol continuation after one-sol Q188.
* Actual same Q188 primary-scoped assumptions: [Horvath et al. 2021 §4.2](https://arxiv.org/pdf/2011.05956) CFmu analogue thickness (221 km² and volume 1.1–2.8e7 m³, not measured source); [Grott et al. 2021](https://doi.org/10.1029/2021JE006861) cold measured soil conductivity 0.039±0.002 W/(m K), NOT hot-source material. Adjacent Q164 TES material conditional λ~0.0303125 and Cv=1.008e6 J/m³/K. High-temperature source conductivity/capacity remain conditional extrapolations. Original Q45 substrate valid domain 155–310 K; no silent high-temperature extension.
* Exact native Q188 finite conductive shared face, native Q182/Q164 spectral radiation, actual solar clock, substrate conduction, moving two-layer vertical mixing and settling and Q45 ground phase, finite sealed pore gas/ice/liquid. Only actual TOA external. Original fixed gauge remains inert. Source may genuinely absorb heat from soil after cooling; no clipping or perpetual heating.

## Why depth matters: a diagnostic not a forecast

For homogeneous constant-conductivity media with externally imposed surface-temperature step, analytical anomaly ratio at depth z is erfc(z/(2√(αt))). Reciprocal depth-time scaling for conduction to a boundary is only a scale diagnostic, **not** this finite source's predicted temperature or actual surface response. With α=λ/Cv and actual deep-center depth .218254 m, t10≈292,738 s (3.30 sols), t50≈1,740,935 s (19.61 sols). At .059524 m shallow contact the same ideal times are ~7.44% as long. Independent 2m half-space finite difference validates both analytic thresholds numerically (diagnostic imposed Dirichlet step and insulated far boundary, no water/atmosphere). The actual coupled source is neither fixed-temperature nor homogeneous: compare archived states instead of imposing a threshold.

## Accepted long-run evidence

Extreme high branch continues 100,800 additional seconds, then **refuses the first unsupported soil T >310 K**. It does not exhaust or simulate subsequent high-temperature thermal flow. Additional delivery 3.79591e12 J, remaining source excess 3.01108e13 J. Max accepted deep T=306.611 K, actual max exposed surface=210.036 K, pore~209.854 K. No liquid. Total prior+current model time ≈2.135 sols. Thus even a hot deep layer does not guarantee liquid at the surface before model validity ends.

The small branch and no-source complete five additional sols. Small delivers net another 3.24297e10 J, but finite heat reverses: gross outward 45,811.72 J/m², inward 8,010.40 J/m². Remaining excess relative to original cold reference 3.56155e10 J, not a renewable reserve. Final actual surface 206.55473 K vs no-source 206.27227 K; pore 206.48656 vs206.20196 K; no liquid. Difference of signed sensible atmosphere transfer +19,513 J/m²; actual atmospheric radiative-plus-sensible stage energy +194,199 J/m² versus none; actual ground mass enthalpy transfer to air +6,093 J/m². These are matched-state **differences**, not heat tracers: the initial continuation states already differ from Q188 legacy source heat, atmosphere and solar/IR feedback. Actual incremental energy conservation compares source-delivery difference plus TOA difference with `climate energy change` difference (not final absolute energy).

For full reproducible numbers and exact common-timestamp comparison including depth controls and refined case, see `controls.json`, `results-*.json`. Archives contain every accepted macro. History columns: elapsed t, dt, actual TOA, signed interface heat, cumulative heat, pair residual, surface T/L; pore T/V/I/L/void/pdry/pvap; 5 deep T; atmospheric/soil water, two air T; signed sensible, air heat (radiative+sensible), ground-to-air mass enthalpy, actual ground fall/evap/deposition; four cumulative dry/water/energy/J residuals. All SI, per receiver m² unless explicitly cell-integrated J.

## Reproduction

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B experiment.py --group a
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B experiment.py --group b
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B experiment.py --group c
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B experiment.py --group d
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B verify.py
```

Independent QA exact Q188 source and local state hashes, all accepted conduction interfaces, finite-energy/water books, independent Q176 phase, native Q182 first/last replays, isolated-source exact identity, independent ideal analytic thermal response and matched-time decomposition. Research-only, no geographic source rate or location, no forecast of river or actual life development.

### Depth control and matched energy decomposition

The independent six-sol shallow/deep pair has identical original water and source energy. Shallow source produces an earlier surface temperature increase relative to deep (peak +1.143 K at 57,600 s, pore peak +1.111 K), but its later surface is slightly colder (−0.105 K at six sols, pore −0.104 K). Shallow delivered 4.93933e11 J versus deep 5.02443e11 J; sensible transfer to actual air is +19,242 J/m² relative to deep. No exposed or pore liquid in either. Faster feedback is not permanent extra warmth and contact position is not a knob set to a desired endpoint.

The ideal half-space t10/t50 shallow times 21,774/129,491 s (~0.245/1.459 sols). All four numerical ideal threshold tests differ from analytic response by <=0.000785 of imposed temperature step. This validates the scale diagnostic, not actual climate.

At the high-source last common accepted time, additional source delivery is 4,424,660 J/m² and net TOA difference −2,452 J/m² vs no source. Incremental **energy change differences** in actual air, surface, deep soil, pore are respectively +225,368, +75,494, +4,115,531, +5,815 J/m². Most change is still retained down in soil. Atmosphere sensible change +21,121 J/m², atmospheric combined heat-stage change +216,580 J/m²; these are not an attribution tracer. High refined 12h prefix adds +14,256 J/m² relative to coarse (~0.69%), with surface/pore T differences −0.0309/−0.0252 K. Refinement is a local sensitivity, not proof of convergence across a rejected temperature boundary.

608 accepted native macro steps; 39,532 independent assertions PASS. Maximum cumulative dry/water/energy/absolute J residual across cases 1.183e−11 kg/m², 2.50e−16 kg/m², 9.14e−7 J/m², 0.00635 (relative ~3e−15). Exact Q188 checkpoint continuity and matched isolated-source identity. No promise of sustainable liquid, amended IX, or second source opening.
