# Q339 independent review

**Decision:** Water vapour is not a small correction in the prescribed 500 hPa benchmark. The independent computation agrees with the implementation, but the moist result misses the preregistered ground-flux criterion. Do not equate implementation agreement with a measurement or with a live climate validation.

## Data and independent method

- Read the original [Takahashi et al. NetCDF tables](https://doi.org/10.34474/data.jmsj.21118705), checking three byte hashes, variable names, units, matching pressure arrays, boundary order, 250 K lower surface and dark upper boundary. The water data are **volume mixing ratio**, not mass fraction, relative humidity, or precipitable-water height. The [paper, §5.1](https://doi.org/10.2151/jmsj.2023-003) prescribes 95.3% CO₂, water as given, N₂ the inert remainder. These are published computed references, not measurements of Mars.
- Independently rebuilt the source interfaces, the exact 200 K crossing, and the geometric midpoint splits. For each layer, the pressure change fixes mass, and local mixture molar mass converts mass to molecules: **Nᵢ = xᵢ ΔP Nₐ/(g M̄) × 10⁻⁴** per cm². The species mass sum recovers ΔP/g in each layer. Integrated water columns: 0.01177244 and 1.39937449 kg/m² for the modern and 500 hPa test. No surface water or model inventory was changed.
- No import from the Q339 candidate. Reuse only the pinned Q337 independent HDF/CO₂ mathematics and 32-point dimensionless Planck integration; independent SciPy interpolation for H₂O lines/continuum. Rather than propagate the 64 combined rays with a layer march, integrate emission using differences of cumulative transmissions to the viewing boundary. For independent inter-species overlap, the cumulative transmission at a given angle is exactly the product of the two species' rank-weighted transmissions, times the deterministic continuum transmission. Ranks stay coherent with height. A synthetic explicit product agrees; independently permuting ranks *at every layer* does not.
- Checked empty-water, same-rank and moist-composition/zero-water-opacity controls. The optional self + actual-N₂ calculation touches only those molecule pairs. It uses no H₂O–CO₂ substitute; the dedicated MT_CKD continuum is **not** added again. The two pair tables cover 584 of the fixed 607 subbin centres (omitted black 250 K flux ~0.00212 W/m²). This tests the known contribution at those centers, not missing continuum for the rest of the atmosphere.
- Physical coverage matters more than tiny numerical residuals: published H₂O line widths account for CO₂ broadening, the external water table uses air broadening; the CO₂–CO₂ CIA table does not cover temperatures below 200 K. No factor multiplies an existing k table to force agreement.

## Paired effects at fixed temperature

All values W/m². Each pair is wet minus dry: **to space / toward the ground**. Central rows use the explicit cold CO₂–CO₂ clamp convention (not a validated cold cross-section).

| Atmospheric column | Published line-by-line | Independent, H₂O lines | Also including known self + N₂ continuum |
|---|---:|---:|---:|
| Modern test (676.30 Pa) | −0.1134 / +6.3502 | −0.1285 / +4.2656 | −0.1285 / +4.2677 |
| Dense test (50,000 Pa) | −18.6854 / +63.3105 | −14.9618 / +52.7340 | −15.0764 / +53.3903 |

The dense paired downward error is −10.5765 W/m² with lines alone, −9.9201 with the two supported water continuum pairs. The latter absolute moist downward flux of **171.9994 vs 181.6176 W/m²** also fails the ±5 W/m² screen. Same-rank stress, omitting sub-200 K CO₂ CIA or doubling the clamped cold coefficient do not repair the missing downward effect. The modern case passes the absolute screen but a predicted change only −0.11 W/m² to space is well below its resolution. No structural stress is a physical bound.

A useful sign check: larger downward thermal flux and smaller planetary loss to space can occur **simultaneously**. The atmospheric column emits through *both* boundaries. In the dense reference the net increase in column thermal loss at these *fixed* temperatures is +44.6251 W/m² (ΔOLR + Δdown − Δup_surface), not −18.6854 or a surface temperature rise. Shortwave absorption, heat storage, convection and a responsive surface are not in this experiment.

## Reproduce

Pass original data, the two established CO₂ tables and all three same-tag water HDFs. Source and product hashes are checked by the script. From this directory of a source checkout, for example:

```sh
python independent-review.py --q337 ../Q-337 --netcdf "$Q89_NETCDF_DIR" \
  --optical "$CO2_TABLE_DIR" --water-k "$WATER_TABLE_DIR/H2O-k.h5" \
  --compare independent-results.json --candidate results.json
```

Verified run: **18/18** complete endpoint/control combinations; worst absolute flux or boundary-budget disagreement **7.20×10⁻⁹ W/m²**, worst paired or reference-difference disagreement **6.74×10⁻⁹ W/m²**. This is code agreement, not the size of the physical error.

See `independent-results.json` for the individual absolute states, paired shifts, source residuals, support counts and partial continuum increment.
