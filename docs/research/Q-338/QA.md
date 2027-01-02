# Q338 independent QA — source-resolved vertical grid

**PASS: the numerical grid question is resolved for the declared Q337 fixed-profile stand. Full physical support remains NO-GO.** The source is independent numerical LBL [Takahashi et al. 2023](https://doi.org/10.2151/jmsj.2023-003), [published data](https://doi.org/10.34474/data.jmsj.21118705), not observed Mars irradiance. No new atmosphere/opacity fit. Protocol SHA `e6b542d96dca7218b4be7de15eb7c63e98a911d182140bbb3eabe0323948d85a`; all pinned Q336/Q337 fixture, data, operators and frozen results verified. Candidate imports the unchanged Q337 hdf/transfer implementations; independent script imports only the **previous independently verified** Q337 analytic telescoping/Planck implementation, pin `91f1cf24e7d514772b05663d9723fa30a3d44b05bd6d212c4aeed3927bd1fd50`. All 20 independent grid records (12 native/split; 6 old log256; 2 hybrids) match candidate boundaries within **7.2×10⁻⁹ W m⁻²**; grid metadata and radiative sign/balance checks passed. Blind independent native/split and hybrid results preceded candidate output.

## Independent outputs, W m⁻²

| Source profile | Cold CIA hypothesis | Native OLR / D surface | Native×2 OLR / D surface |
| --- | --- | --- | --- |
| 6hPa | 0 | 207.283367 / 40.317792 | 207.281555 / 40.332186 |
| 6hPa | 200K clamp | 207.283358 / 40.317797 | 207.281546 / 40.332191 |
| 6hPa | 2× clamp | 207.283350 / 40.317802 | 207.281538 / 40.332196 |
| 500hPa | 0 | 135.085878 / 117.605078 | 135.078202 / 118.080214 |
| 500hPa | 200K clamp | 131.900077 / 118.133742 | 131.895514 / 118.609072 |
| 500hPa | 2× clamp | 130.435910 / 118.577365 | 130.431344 / 119.052875 |

Reference 6hPa OLR/D=208.043866/39.099981; 500hPa=132.968945/118.307111. Every native/split condition satisfies the numerical dual-boundary ≤5 W m⁻² screen; all one native→native×2 pairs satisfy the ≤1 W m⁻² criterion. Dense D change .475–.476 W m⁻² rather than old log128→256 ~1.601 W m⁻²; OLR change <.008 W m⁻². Modern D change ~.0144 W m⁻². Refinement uses only one geometric midpoint of each source-resolved interval after insertion of exact T=200K crossing, never chosen by residual. The native/source-split grids have 102→204 layers (6hPa) and 101→202 (500hPa), preserve all original source interfaces, finite endpoints, monotonic T(P), pressure-column mass and cold mass fractions exactly within floating-point tolerance. Source T, opacity, rank correlation, angular physics, no scattering, black ground and fixed dry composition unchanged.

## Independent lower-grid counterfactual, dense clamp only

| Frozen log256 / added source interfaces | D surface, W m⁻² | Shift from log256, W m⁻² |
| --- | ---: | ---: |
| frozen log256 | 115.697199 | 0 |
| original interfaces only in first log256 interval (+2) | 118.150586 | +2.453387 |
| original interfaces only in bottom 10% covered pressure column (+4) | 118.176535 | +2.479336 |
| full native | 118.133742 | +2.436543 |
| full native×2 | 118.609072 | +2.911872 |

First and bottom-10% hybrids recover respectively **84.25% and 85.15%** of full native×2 downwelling shift; first-only accounts for ~99% of bottom-10% correction. These are ratios of nonlinear counterfactual differences, not additive causal shares. OLR changes only +.0067/+ .0065 W m⁻² in these hybrids. The lowest original dense interval has ΔP=5.3984375 Pa and endpoints T250→248.080002 K (center 249.040001 K). Frozen log256 first interval instead spans ΔP=2099.949743 Pa and ΔT=5.228995 K, center 245.945572 K. Adding two missing native interfaces, while leaving all remaining log-grid edges alone, raises D_surface >2.45 W m⁻². This provides a concrete explanation for near-ground emission/attenuation error in the Q337 logarithmic approximation. No claim that all discrepancy is grid-caused or that a native representation is exact real radiative physics.

## Stop / scope

Numerical result supports preserving known steep near-surface T(P) structure when using this finite stand, rather than blindly adding uniform log-grid layers. No ×4 or other refinement to chase residuals. Missing low-T CO₂–CO₂ CIA support (42.64% of 500hPa pressure-column mass below 200 K), modern low-P line clamp, actual mixed-gas broadening, correlated-k assumptions, H₂O/SW and planet-specific thermal profile remain unvalidated. Passing the numerical screens does **not** make the cold hypothesis empirically valid, authorize 144/193/223mbar follow-ons, or change live IX/Actions. Source-supported optical data/profile is the substantive remaining gate.

Independent reproduction (NumPy/SciPy and libhdf5_serial / libhdf5_serial_hl on Linux; original vendor HDF files external, not redistributed):

```sh
python -B independent-review.py --q337 ../Q-337 --fixture ../Q-336/fixture.json --optical /path/to/official-optical-input --candidate results.json
```

