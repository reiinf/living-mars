# Q-176 — finite pore gas from an existing column, conditional counterdiffusion

Research only, IX unchanged. Q170 froze retained water but had **no counted pore gas**. Here a small finite gas chamber is carved from a real Q170 lower-atmosphere column at one actual MOLA fine cell; it is coupled to the already-existing cold pore ice and actual top-layer substrate. Q20 measurements do **not** justify a field vent rate for this state. The central result is a conditional, conservative counterexample to treating air as an infinite receiver.

## Real lineage and finite controls

* Q170 `fast_day` archive stage 73 (end of its local TES sol), top layer of cell 0: 1.98412698 kg/m² condensed pore stock, ice at ~215.67 K. The actual lower column is ~211.85 K and ~18.70 kPa; this is a conditional Mars research state, not observed modern weather. No new water from Q110/GRS.
* Use existing Q170 overlap volume, phase, contact conductance and surface heat capacity, measured TES mask inherited. Declare a **0.1 m** near-bottom gas chamber as a finite stand, not an observed pore/air geometry. Atmospheric dry gas and vapor used to fill its exact volume and the existing pore void are debited once from the same real lower row (mass, constituent, enthalpy and co-moving momentum). All unused column water, including suspended ice, remains excluded. No gas mass invented. Opening near-base vapor partial pressure from actual atmospheric phase composition; use separately known temperature and pressure.
* Rigid finite pore and receiver volumes, ideal CO₂ and water vapor; condensed Q45 density 917/1000 kg/m³, Q45 caloric/saturation law. Gas internal energy `(cp−R)T` and `hv(T)−RvT`; condensed Q45 enthalpy minus reference-pressure specific volume. Saturation and phase roots account for actual remaining gas void, including ice expansion; no hidden pressure heat. Q51/Q170 enthalpy/load difference fixed outside the active thermodynamic ledger at opening, not usable heat. Initial gas enthalpy-to-U and co-moving KE difference is a fixed offset, not a heat source. Energy is transferred to/from finite Q170 substrate via the existing TES thermal conductance, not added by a thermostat. No external radiation in this stand.
* Dry branch keeps the original condensed pore water and its energy **inactive**, rather than deleting or creating it; the small gas fill still comes from actual atmosphere. The wet branches have the exact same actual opening. A second TES night archive/cell is a spatial/time-regime heldout, not another reservoir added to cell 0.
* Closed versus conditional binary equimolar diffusive exchange. Water vapor enthalpy debit, dry CO₂ counterflux by molecular mass ratio (Rv/R), dry enthalpy debit opposite direction. No separate latent-heat charge; saturation inverse changes ice/liquid/vapor partition with same U. No advective bulk pressure flow, tortuosity/saturation law or thermodiffusion; pressure mismatch >10% and vapor mole fraction >2% reject. This is a declared **counterdiffusion stand** approximating common pressure, not a realistic open pore vent. Momentum after escrow is not resolved, gas chambers stationary relative to the terrain; co-moving KE/momentum have no active mechanical role. No geographic scaling of the tiny local flux.

## Measurement support (negative)

[Hudson et al. 2007](https://doi.org/10.1029/2006JE002815), original Q20 measured tabular runs: bead pressure support 294–5899 Pa, ice temperature 248.4–261.3 K. Q20 held-out transfer to a different experiment/material failed quantitatively even with overlapping ranges; see [Q20](../Q-20/README.md). Here actual pressure is over 3× the largest measured pressure, and cold ice is below measured ice-temperature range. Therefore **strict measured mode stops before first transfer**. Warm actual Q170 stage 0 additionally violates the declared dilute-gas domain; no warm pore-vent extrapolation accepted.

For sensitivity only, retain two previously fitted Q20 alternatives: F molecular reference D=0.0004293963 m²/s at 600 Pa and 260 K, D∝T^1.5/P; B Bosanquet combination Dref=0.0004362754, harmonic molecular/wall factors. These are dry-bead models extrapolated outside their experimental pressure/temperature ranges, not bounds on geographic permeability. Use actual occupied top-layer half-thickness as a hypothetical path; projected pore contact area fraction once (not porosity a second time). No laboratory apparatus resistance imported as a Mars property. An unconnected pore may have zero exchange regardless of D; unknown ice obstruction and dry bulk flow can invalidate any chosen coefficient. No forecast or river.

Outputs: `results.json` records each exact source hash, finite opening, old reference offsets, gas debit, tested/accepted time, rejection and conservation; each NPZ holds all accepted stand steps and phases per square metre. Seven cases, including exact sealed, two separate conditional D laws, timestep halving, dry control, heldout, strict measured reject. Full pore thermal and global horizontal dynamics deliberately not advanced; Q170 states serve as independent finite checkpoints, not additive histories.

Reproduce from here (SciPy, NumPy; no network):
```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python -B experiment.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python -B verify.py
```
Independent audit checks every ledger/transfer/donor and sampled caloric/saturation/void/root identities against actual source rows instead of using advance as an oracle.

## Numerical outcome of one finite hour

Net outward positive; water and heat per actual fine-cell square metre. Not extrapolated to all fine cells or a larger time.

| Conditional same-opening case | Net pore→air (kg/m²) |
|---|---:|
| Sealed | 0 |
| Molecular F, 10 s | +1.742274936e−6 |
| Bosanquet B, 10 s | +2.751865730e−6 |
| Molecular F, 5 s | +1.742761349e−6 |
| Dry F (existing gas only) | −9.53e−22 (roundoff) |
| Actual night heldout, different cell | −1.181547944e−7 (deposition into pore) |
| Strict measurement only | rejected before first step |

The molecular step-halving relative change is ~0.028%. Most transferred water in the warm-to-cool F receiver **condenses there**, not additional atmospheric vapor: receiver vapor initially 9.274e−7 kg/m², finally 9.514e−7 kg/m², while total receiver water increases by 1.742e−6 kg/m². Existing pore ice falls by ~1.739e−6 kg/m². The heldout already has the opposite gradient and loses receiver vapor into pore ice; it is not an imposed sign or added humidifier. No exposed liquid or route is produced. This is a conservative two-way conditional phase/transport control but **NO-GO** for an actual geographic vent, runtime or IX.
