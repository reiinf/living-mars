# Q340 independent review — solar energy placement at fixed states

**Decision:** Conditional shortwave diagnostic passes a useful broad energy-partition test. It is not a calibrated climate predictor, and it does not resolve the missing moist LW ground flux from Q339.

## Independent source reconstruction

Read the original [Takahashi et al. NetCDF tables](https://doi.org/10.34474/data.jmsj.21118705), checking three byte hashes, variable names/units, exact matching pressure arrays, positive unsigned SW fluxes, and the 0.2 ground reflection boundary. The original article, [§2 and §5.1](https://doi.org/10.2151/jmsj.2023-003), sets solar normal irradiance to 588.8/441.6 W/m², μ₀=0.5, wavelength window from 2222 to 41666 cm⁻¹ (SW), and declares a δ-Eddington solar transfer calculation. Published downward horizontal SW at the top is actually 291.724634/218.793476 W/m² (respectively), not nominal half of the full spectrum. These are independently computed reference profiles, not observed Mars irradiances.

Define net shortwave N=D−U, positive downwards. Atmospheric absorption = N_top−N_ground; surface absorption = N_ground. Every original profile layer has positive absorbed solar energy and their sum closes the boundary flux exactly. Pressure, not altitude or land area, is the vertical coordinate.

| Case | Source atmosphere absorption, W/m² | Source surface absorption | Source reflected SW |
|---|---:|---:|---:|
| Modern dry | 3.344746 | 230.083735 | 58.296153 |
| Modern moist | 3.806667 | 229.742050 | 58.175917 |
| Dense dry (500 hPa) | 18.532469 | 138.268665 | 61.992341 |
| Dense moist (500 hPa) | 29.795052 | 129.559021 | 59.439403 |

The dense wet-minus-dry paired changes are +11.262583 atmospheric absorption, −8.709644 ground absorption, and −2.552939 upward escape in W/m². At the nearest original half-column pressure 24831.85 Pa, the atmospheric absorption **below** this interface changes from 5.91751 to 16.40064 W/m²; 10.48313 of the extra 11.26258 occurs there. At exactly 0.5 P_surface, independently interpolating *only the reference flux for context* yields 10.45179 or 92.8%; the primary comparison uses the unaltered original interfaces.

## Independent transfer

- Checked original and tagged optical file hashes and read using the prior independently verified HDF routines. No candidate solver imports. Derived hydrostatic molecule columns and actual species densities, then SciPy interpolated both line tables in log-opacity space and the CIA in log λ and T. Same source native×2 layering and explicit cold CIA convention, not a new convergence experiment.
- Independently integrated the recovered [Gueymard-family spectrum](https://www.nrel.gov/grid/solar-resource/spectra.html) source using exact antiderivative of piecewise-linear spectral irradiance in nm; kept prescribed 1366.1 W/m² scaling. Integrated full spectrum 1366.15214 and SW window 1356.74099 W/m². Obtained actual horizontal candidate entrances 292.38310 and 219.28732 W/m², a +0.65846 and +0.49385 W/m² mismatch relative to the reference. No output-driven normalization.
- Converted the Hansen–Travis reference column optical depths into cross-sections per molecule using reference mass/gravity/pressure; then multiplied by the actual gas number columns. Water/air factor 0.7578; inert-for-absorption remainder interacts through Rayleigh. Optical depth for scattering is not absorbed heat.
- Analytically solved both eigenmodes of the two-ordinate homogeneous transfer plus the exponential direct-beam forcing. Used a separate **top-to-bottom** elimination of D_i = A_i + Q_i U_i followed by a **bottom-to-top** reconstruction, instead of candidate bottom-up adding. Stable formulas avoid exponentiating large positive optical depths; conservative/no-absorption limit explicitly allowed.
- Independently validated transparent, absorber-only black surface and reflecting surface, conservative scattering with albedos 0, 0.2 and 1, and optically thick absorption. A mirror over finite conservative scattering returns its entire incoming solar energy; no atmospheric absorption from scattering. Compared layer-wise sum of absorption with net flux difference, no negative absorptions beyond roundoff.

The 64 moist rank pairs are held vertically coherent. Independent spectral rank pairing remains a structural modeling assumption, not true high-resolution joint solar/line overlap. The water continuum diagnostic adds only self/actual N₂; CO₂ foreign continuum and appropriate broadening remain open. No new CIA or mixture-opacity validation arose.

## Conditional result

| Case | Independent air | Independent ground | Independent upward escape |
|---|---:|---:|---:|
| Modern dry | 4.096706 | 230.085900 | 58.200489 |
| Modern moist | 4.618016 | 229.695182 | 58.069897 |
| Dense dry | 20.013087 | 138.151056 | 61.123178 |
| Dense moist | 28.708239 | 131.480863 | 59.098219 |

Dense wet-minus-dry atmosphere/surface/escape shifts = +8.695152/−6.670193/−2.024959 W/m² (errors −2.567431/+2.039451/+0.527980). Given the predetermined 5 W/m² broad screen this is informative on magnitude but not on precise accuracy. At original pressure interfaces, maximum cumulative air-absorption errors for modern dry/wet are 0.751961/0.811349 W/m² and dense dry/wet 1.592556/1.591519 W/m². Atmospheric source increase is placed predominantly near ground in source **and** candidate. Partial water continuum raises dense atmosphere heating 0.066338 W/m² over line-only; insufficient to claim missing foreign-continuum accuracy. Disabling Rayleigh moves dense ground absorption up 21.70/21.65 W/m², even larger than the paired water SW ground shift. It is not acceptable to omit physical scattering and compensate with a fitted albedo.

## Combined source budgets (not temperature forecasts)

At fixed P and T, the dense source adding water produces **less outgoing thermal flux AND less solar surface absorption**, but the gain in groundward thermal flux dominates the latter. Combined signed net radiation changes are:

| Published case paired shifts, W/m² | net into planet | net into surface | net into atmosphere |
|---|---:|---:|---:|
| Modern | +0.233647 | +6.008539 | −5.774892 |
| Dense | +21.238351 | +54.600884 | −33.362533 |

Use net into planet = net solar TOA−OLR; net into surface = net solar ground + LW down−LW up; their difference is net into air. The two boundary nets sum exactly. These prescribed profile snapshots are not equilibrium or coupled temperature evolution. Liquid water, clouds and vegetation do not follow from these values. No live IX transfer, or extrapolation to 144/193/223 mbar.

## Reproduce

From Q340 directory:

```sh
python independent-review.py --netcdf "$Q89_NETCDF_DIR" \
  --q337 ../Q-337 --q339 ../Q-339 \
  --optical "$CO2_TABLE_DIR" --water "$WATER_TABLE_DIR" \
  --solar "$GUEYMARD_FILE" --candidate results.json --write independent-results.json
```

Final numerical parity verified **10/10** complete profile/modes, **256** independent scalar checks (max error 7.67×10⁻¹³ W/m² or Pa), plus all **8** arrays of original native-interface cumulative heating (max error 8.24×10⁻¹³ W/m²). This is agreement between numerical implementations, not accuracy of the assumed physical optics.

All original CDF and vendor binary inputs are external and hash-pinned; see source note.
