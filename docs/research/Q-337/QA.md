# Q337 — Independent QA

**PASS for the declared fixed-profile mathematical stand; NO-GO for full Q336 support/real dense Mars and follow-on pressures.** Independent calculation of the 12 cases was completed blind, before candidate values. The script reads pinned original HDF bytes via system libhdf5/NumPy, imports neither candidate transfer.py nor a vendor runtime, integrates Planck flux by dimensionless-variable GL32, and independently telescopes each homogeneous layer's intensity contribution. Protocol SHA `9924de9062b2c9b87ef81216267f2d4aaee4029dfaad43e6c8dd6d9067a779f1`. Its candidate comparison passed: max boundary flux discrepancy **7.2×10⁻⁹ W m⁻²**; exact continuous angular integral versus 4-ray GL max **0.022722 W m⁻²**. These are numerical checks, not physical accuracy. Source reference is [Takahashi et al. 2023](https://doi.org/10.2151/jmsj.2023-003), [published numerical data](https://doi.org/10.34474/data.jmsj.21118705), not observed Mars irradiance.

## Physical/numerical checks

- Constant g=3.72 m s⁻²; dry mole fractions CO₂ .953/N₂ .047, M=.0432576833 kg mol⁻¹ (N₂ optically inert). For pressure-layer mass ΔP/g, molecular CO₂ column N=xN_AΔP/(Mg·10⁴) molecules cm⁻²; density at the actual midpoint T is n=xP/(k_BT·10⁶) molecules cm⁻³. Thus line τ=k(cm² molecule⁻¹)·N and CIA τ=σ(cm⁵ molecule⁻²)·n·N, dimensionless, no extra pair factor. Actual T/density are not replaced with 200 K when CIA cross section is clamped. Source exact bottom/top, monotone T and inserted 200 K edge independently verified.
- Official [tagged optical data v0.3.4](https://github.com/Nicholaswogan/photochem_clima_data/tree/v0.3.4) raw hashes verified. log10k axes band,T,log10P(bar),rank, with ordered supplied ranks and weights normalized only for float32 roundoff. No empirical claim of perfect k-rank vertical correlation or statistical independence from within-band CIA position. Using self-broadened k at total pressure is a stated approximation, not exact mixture opacity. Modern k-pressure clamp remains outside physical table support.
- Subbin union (607) and [0.1,10000] µm blackbody finite-spectrum integral checked; missing thermal short-wavelength CIA below .125 µm is negligible for this particular temperature, not measured zero outside range. Exact independent layer contribution kernel K(τ)=2E₃(τ) for continuous hemispheric angle; 4-angle variant K=Σ 2μw exp(-τ/μ). For up/down use K(τ_between)-K(τ_between+τ_layer), and black ground K(τ_total) term only in up. Transparent, equal-T, opaque top/bottom limits and nonnegative flux passed. All reported net flux divergences close to the same signed boundary difference; this is not an observational energy validation.
- Both source profiles monotone colder upwards, black ground and no incident top LW, so increasing only cold CIA decreases OLR and increases D_surface; all three modes pass these monotonicity checks.

## Independent fine-grid values (W m⁻², n=256 plus inserted crossing)

| Dry reference profile | Cold CIA mode | OLR | D at surface |
| --- | --- | ---: | ---: |
| 6hPa | 0 / 200K / 2×200K | 207.280776 / 207.280768 / 207.280760 | 40.196317 / 40.196322 / 40.196327 |
| 500hPa | 0 | 135.075403 | 115.168332 |
| 500hPa | 200K clamp | 131.890797 | 115.697199 |
| 500hPa | 2× clamp | 130.426697 | 116.140999 |

Source OLR/D are 208.043866/39.099981 (6hPa) and 132.968945/118.307111 (500hPa). All six fine scenarios meet the numerical ≤5 W m⁻² dual-boundary screen, **but do not meet full support**. Tested cold-CIA range at 500hPa is 4.648706 W m⁻² OLR and .972667 W m⁻² D, large enough to matter to energy accounting. Not an uncertainty interval; the true cold coefficients need not lie within 0…2× clamp. Modern cold effect is negligible in this stand, not proven universally.

Dense n128→256 D_surface shift 1.60117…1.60167 W m⁻² exceeds the predeclared ≤1 W m⁻² Q336 refinement criterion, larger than the tested .973 W m⁻² cold-CIA D span. Dense OLR changes only .009–.019 W m⁻² with the same refinement. This supports lower-level vertical resolution as material, not numerical polishing of the angular integrator. No additional mesh tuning to chase a pass.

Independent extra representation check at dense n256, cold1 only: remap CIA using native k-band wavelength mean of logσ (source-backed vendor remapping concept, not complete Clima), yielding OLR131.835506/D115.920693 versus base131.890797/115.697199. Shifts −.055291/+.223494 W m⁻² are smaller than tested cold/vertical variations. Angular and this specific CIA remap do not dominate; other spectroscopy, bulk mixture broadening, correlated-rank assumptions and missing cold-data domain remain unquantified. Do not assign residual exclusively to CIA.

## Decision and reproduction

Q336's original physical coverage failure remains (cold pressure-column fraction **42.64%** of 500hPa profile; CIA data span 200–700 K). Q337 quantifies three assumptions, not valid cold support; no inference to current IX or 144/193/223mbar follow-ons. No runtime, weather, SW, or model fitting. The useful next physically different evidence would be low-temperature CO₂ CIA spectral data or independently supported profile, not tuning the clamp against source OLR. Stop.

Run independently (NumPy/SciPy plus libhdf5_serial / libhdf5_serial_hl on Linux; exact tagged optical HDF files obtained externally, not redistributed):

```sh
python -B independent-review.py --optical-input /path/to/official-optical-input --fixture ../Q-336/fixture.json --candidate results.json
```

