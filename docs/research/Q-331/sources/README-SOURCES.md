# Q331 · Dimensional thermal scale sources

This source-side check gives **conditional scales**, not a calibration of an arbitrary temperature impulse, actual IX energy source, or evidence for a physical underground reservoir.

## Gas: use the heated mass, not just its temperature

[NIST-JANAF CO₂](https://janaf.nist.gov/tables/C-095.html), [N₂](https://janaf.nist.gov/tables/N-023.html), [Ar](https://janaf.nist.gov/tables/Ar-001.html), [O₂](https://janaf.nist.gov/tables/O-029.html), [CO](https://janaf.nist.gov/tables/C-093.html) (one curated thermochemical collection). At 200 and 300 K the endpoint ideal-gas molar heat capacities (J mol⁻¹ K⁻¹) and converted mass-specific endpoints are:

| Gas | Cp (200 K) | Cp (250 K) | Cp (298.15 K) | Cp (300 K) | Mass Cp range J kg⁻¹ K⁻¹ |
|---|---:|---:|---:|---:|---:|
| CO₂ | 32.359 | not tabulated | 37.129 | 37.221 | 735.27–845.75 |
| N₂ | 29.107 | 29.111 | 29.124 | 29.125 | 1039.04–1039.68 |
| Ar | 20.786 | 20.786 | 20.786 | 20.786 | 520.33–520.33 |
| O₂ | 29.126 | 29.201 | 29.376 | 29.385 | 910.22–918.32 |
| CO | 29.108 | not tabulated | 29.142 | 29.142 | 1039.20–1040.41 |

These are standard-state ideal-gas functions, not an actual parcel of measured current Mars atmosphere. No extrapolation far below 200 K or above 300 K; no claim that real-gas properties at arbitrary pressure or phase match them. Convert by `cp_i = Cp_i / M_i` with `M_i` in kg/mol; `cp_mix = sum(w_i * cp_i)` for mass weights, or `w_i = x_i * M_i / sum(x_j * M_j)` for mole weights. At fixed mass and composition, calculate the sensible enthalpy from sum_i m_i ∫ cp_i(T) dT, not arbitrary multiplication of two temperatures. The NIST CO₂ and CO tables do not supply a 250-K row, so none was fabricated. Their tabulated relative enthalpies are available in the machine-readable manifest for exact differences between published temperatures. Any additional interpolation must be labelled an approximation. If gas category `other` has nonzero mass and unknown chemical identity, there is no verified cp for it and the bound on the full mixture is conditional.

Illustrative ~145 mbar = 14,500 Pa, constant g=3.72 m/s². The hydrostatic column has m_col ≈ P/g = 3897.85 kg/m². For a **fixed-mass** pure-CO₂ column whose full mass temperature changes uniformly through the 200–300 K regime, energy scale is 2.866–3.297 MJ/m²/K. If the composition is an unspecified mixture of those five gases, its convex-combination scale is 2.028–4.055 MJ/m²/K. These ranges are conditional on all heated material being in this temperature regime and the specified species; they do not prove any heating is happening.

For a flat-bottom hydrostatic ideal-gas column with negligible pressure at the top, integration by parts gives gravitational energy ∫ ρ g z dz = ∫ p dz. Its internal-plus-gravitational energy difference uses `cv + R_specific = cp`. If the code instead injects heat at fixed volume or defines internal energy only, correct the ledger to its own `cv = cp - R/M` and separately include work/geometry. CO₂ cv endpoints ~546–657 J/kg/K. A real pressure-varying added gas mass, chemical or phase changes require explicit mass/enthalpy/latent transfers, not the fixed column shortcut.

With spherical area 4πR², radius 3389.5 km, uniform all-sphere P and mass-temperature changes, the estimated gas mass is ~5.627×10¹⁷ kg and the pure CO₂ energy scale ~4.14–4.76×10²⁰ J/K. These are **not** global bounds for a local temperature change or for evolving pressure. If only ΔT_surface is known, atmospheric mass-weighted ΔT is unknown. Use actual cell masses and profiles if available.

## Surface/subsurface: one mission-conditioned near-surface example

[Grott et al. 2021, HP³ InSight](https://doi.org/10.1029/2021JE006861) reports active-heating conductivity k = 0.039 ± 0.002 W m⁻¹ K⁻¹ (1σ) over 3–37 cm. Fits also constrained by thermal inertia of 160–230 J m⁻² K⁻¹ s⁻½ gave median density 1211 kg/m³, interquartile interval 1098–1360 kg/m³. The inversion uses **assumed** basaltic sand specific heat 630 J kg⁻¹ K⁻¹; hence this conditional density product gives volumetric sensible heat capacity 0.692–0.857 MJ m⁻³ K⁻¹, not a separate measurement. The authors discuss probe-induced compaction and temperature sensitivity: conductivity may be locally biased upward. Do not equate its 1σ range or density IQR to hard universal physical confidence limits.

For this shallow soil example, using those selected endpoints gives diffusivity α=k/(ρc) ~4.32–5.93×10⁻⁸ m²/s. The sinusoidal conduction skin depth δ = sqrt(α × period / π) is the e-folding scale of temperature amplitude for period period, not a sharp front or chosen reservoir thickness. For 88,775-s Martian day it is ~3.49–4.09 cm. For a full 668.6-sol seasonal cycle, assuming identical homogeneous soil far beyond its measured 37-cm range, it is formally ~0.90–1.06 m. The latter is not a measured seasonal soil profile; neither may be used to assign a deep reservoir depth. Modern InSight pressure and soil differ from the hypothetical dense atmosphere; gas conduction and thus k may differ.

For an explicitly known uniform heated slab, E = A h ρ c ΔT. General E = ∫_V ρ [∫_(T0)^(T1) c(T) dT] dV. For conductive transfer across a known interface, F = -k ∇T [W/m²]; Q = ∫ A F dt [J] (with correct normal/units). A true transfer budget must limit Q to accessible donor energy or use explicit external sources, deduct from donor, add to recipient, and include other losses. If neither reservoir geometry nor participating mass nor area-time-temperature gradients are specified, no finite absolute energy bound or conductive release rate follows from its temperature level. In particular a code "temperature stock" in K is not joules.

## Radiation: measure incoming vs emitted, no fictitious net budget

[Creecy et al. 2022 PNAS](https://doi.org/10.1073/pnas.2121084119): annual global mean TOA incident ~147.24 W/m² and emitted 111.7±2.4 W/m², using MGS TES plus Curiosity/InSight surface-temperature observations to improve daily averaging. At annual mean incident flux the gross solar energy per sol is 13.07 MJ/m²; the observed mean emitted counterpart is 9.92 MJ/m² per sol. Their Bond albedo of 0.241±0.016 follows under an assumed annual-mean balance, not an independent closure measurement. At a local cell angle or seasonal orbital distance the insolation differs; this modern thin-atmosphere measurement is not a dense-CO₂ reference.

For a whole planet the radiative contribution to energy storage is ∫ A [(1-A_B) S(t)/4 − OLR(t)] dt when the variables are global means. For the surface budget instead use absorbed shortwave at the surface and atmospheric longwave back-radiation minus emitted surface thermal flux and turbulent/conduction terms, without double counting. Blackbody surface emissions σT⁴ for 200/250/300 K are 90.73/221.50/459.30 W/m²; these are not TOA OLR for a greenhouse atmosphere. Internal transfer can redistribute existing energy but cannot create extra planetary energy. The gross incident flux sets a gross input ceiling on **solar** energy, not an instantaneous universal net heating flux or the bound on an unspecified external reservoir.

`python3 dimensional_scales.py` reproduces the numbers in `dimensional-scales.json` from `SOURCES.json`. This small unit computation sets no new calibrated parameter, introduces no extra physics, and does not change model IX.
