# Q-140: finite fine-ground fallout meets existing terrain runoff

**Research GO for the accounting bridge; NO-GO for IX, geographic retention/river forecasts, or a resolved rainfall/torque law.** Actual Q134 output and actual MOLA footprint from Q116, with the original Q80 receiving pure H₂O phase algorithm and Q58 native face kernel. No extra water or bank, no opening of the previous Q74 donor, no renewed heat budget, no access to the immobile Q116 pore/source stock, no outside-crop sink. The 4×4 Valles crop covers 13,726,080.5562 m² (same parent and same conditional GRS lineage as Q134). Archive is not a forecast and no claim that these conditional stocks exist now on Mars.

## Exact coupling and controls

For each of three real consecutive Q134 warm states, route the actual pre-fall contact state and the actual post-fall ground state independently for a 3,600 s **conditional routing probe** at 60 s native substeps. These are separate branches of each archived state, not three hours inserted into the original Q134 evolution. A separate 17 s branch is also archived. No route feedback to the prior archived Q134 sequence.

The Q134 post-minus-pre local mass equals the single exact ice debit allocated to fine footprint; the background complement receives the rest. No debit is repeated. The last fall packet alone is tagged; in each finite ground cell the tag is perfectly mixed with the resident total water, including phase partition, solely for diagnostic attribution. For signed face transfer dm, transfer dm times donor-tag/total water, not more. This is not a claim of molecular mixing or provenance of all prior fall (older packets may already have re-entered gas).

Actual Q58 donor and receiver heads use the genuine MOLA slope and geometry, actual Q80 liquid-only mass transfer, donor h_l, hydrostatic correction and receiving phase against finite actual substrate capacity. No groundwater transfer is introduced. Actual Q80 gravitational dissipation enters a separate energy ledger, not manufactured new substrate heat. Explicit absolute orbital J change is balanced with a bed-remap ledger; it is **not** a resolved mechanical impulse law, and no free momentum is assigned to immobile fine water. The Q134 deposited relative momentum/energy/J ledger is retained. The next actual Q122/Q134 finite gas-only contact probe is used for re-evaporation, not an arbitrary sink; actual parent horizontal transport occurs afterward, and the same bank remains unchanged.

## Results

| Snapshot | New settled kg | Opening liquid kg | Gross face transit kg (3,600s) | New-packet tagged kg of gross transit |
|---|---:|---:|---:|---:|
| warm0 before fall | 0 | 5414.058680 | 0.002742788168 | 0 |
| warm0 after fall | 0.336140888 | 5414.394821 | 0.002742978706 | 6.3515842e-8 |
| warm1 before fall | 0 | 241.870458 | 1.26317248e-5 | 0 |
| warm1 after fall | 0.342631248 | 242.213090 | 1.26350805e-5 | 1.1186846e-9 |
| warm2 before fall | 0 | 0 | 0 | 0 |
| warm2 after fall | **0.3491052434** | **0.3491052434** | **0 represented** | **0 represented** |
| cold actual step 2 | 0.336017021 | 0 | 0 | 0 |
| cold sealed-contact step 2 | 0.336017021 | 0 | 0 | 0 |
| cold actual, no settling | 0 | 0 | 0 | 0 |
| cold heldout step 1 | 1.300297372 | 0 | 0 | 0 |
| Hellas Q116 heldout (legacy stock, no particle label) | 0 | 31053.550138 | 0.01534398134 | 0 |

Warm2 is clean: **all** liquid is from one actual newly settled packet, completely melted by the finite existing warm-ground heat. Maximum coarse-cell equivalent continuous film 2.54337166e-11 m. The Q58 explicit pre-step upper bracket summed over actual time/cells is nonzero 1.75157785e-16 kg in 3,600 s, and 8.27133986e-19 kg in the 17 s branch, even though no native representable stock debit occurred. Thus zero represented transit is not a general zero-rate theorem. A closed-route control exactly preserves these states. The conventional *illustrative geometry* of a 1 mm sheet across one smallest existing cell would require 857,793.168 kg, or across the whole footprint 13,726,080.556 kg; no calibrated retention threshold is assumed. The inherited Q74 source-release control (1 kg threshold in that separate default) is not applied to grid runoff. The tiny water layer here does **not** establish a river or connected physical water film, because actual area/concentration, infiltration, channel width/roughness and wettability are unobserved. Even the warm0 legacy-water film is only ~1.595 μm equivalent over whole cells.

Re-contact of warm2 directly evaporates the actual 0.3491052434 kg into the parent via Q134 gas-only Q122 finite pressure/enthalpy/momentum exchange, with original atmosphere phase projection and Q108 horizontal update. Cold actual re-contact sublimes 0.445188576 kg of its combined stock; no liquid. This is instantaneous conditional parcel equilibrium, not forecast evaporation speed. It is not a separate water source and the bank is unchanged.

**Phase-freeze sensitivity, not observed forecast:** actual warm0 settled opening water/terrain also used with an independently specified cold receiving cell at 260 K. No new water, no new energy: 1.0976159304e13 J of existing cell thermal energy is redistributed into the remaining 15 substrate cells in proportion to their existing capacities (energy residual 0.00293 J); all local water retained, and the conditioned phase projected via actual Q80. This is an imposed energy-neutral alternate initial state, **not spontaneous heat conduction, geothermal power or a prediction**. Actual Q80 receiving calculation refreezes 0.002287258864 kg of incoming liquid from the preexisting actual water. This demonstrates that genuine slope and finite phase can block liquid persistence, not that any specific real-world cell is frozen.

The real Q116 Hellas shifted crop is a separate held-out geometry/direction test, not a second simultaneous GRS source. Actual routed legacy water transfers downhill; Q80 receives finite phase. No fictional geographic rates. In all actual cold states settling remains solid and immobile.

## Reproducibility

From this directory, with prior Q directories and repository MOLA assets present:
```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python -B experiment.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python -B verify.py
```

14 scenarios; deterministic compact archives, largest 127,728 bytes. Exact source SHA and MOLA asset SHA in results. Verify 82,600 checks: archive/lineage, Q134 actual deposit and background split, exact unchanged Q80 full-face replay on same states with inert zero-mass zero-heat source, independent scalar head/BE upper bracket, per-face signed donor, receiving Q80 phase and tag conservation, cold/warm no-source comparisons, real Hellas heldout. In the actual phase run, the physical ground mass and energy, bed datum, Q80 face D, relative particle ledger retained, and explicit J remap are consistent up to floating-point rounding; no mass normalization. Energy residual ≤0.104 J. Absolute J residual ≤4.88e-4 kg m²/s against independently recorded floating-point bound. The Q80 phase inverse has finite numerical tolerances; actual settling particle energy remains in existing substrate. No new water added, no IX or runtime modification.
