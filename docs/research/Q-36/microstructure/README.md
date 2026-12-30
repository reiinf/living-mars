# Q-36: measured pore blockage and permeability counterexamples

**Status: research only; no parameter calibrated for IX.** Independent challenge to the
illustrative Q-34 1%-volume complete neck-closure threshold and uniform coating law.
Two primary experiments address different fluids and substrates. Neither justifies
using its absolute permeability in Valles, Hellas or Olympus.

## 1. Frozen sand: 3-D topology is not fixed by liquid inventory

[Gao & Lei, 2024, *Frozen Saline Sand Can Be Highly Permeable*, GRL,
DOI 10.1029/2024GL111946](https://doi.org/10.1029/2024GL111946), abstract and
sections 2, 3.2–3.4: micro-CT images of originally saturated Ottawa sand
(600–1200 µm grain range, about 30% porosity) with 5% or 10% KI/water mass ratio.
Tests used subzero isothermal, cooling-rate and gradient protocols. CT reveals
face-connected liquid paths as low as 14% pore-water saturation; the paper reports
different connected fractions at similar unfrozen liquid contents under different
freezing conditions. In particular 8 versus 0.8 °C/h cooling to −16 °C changes
the topology through water redistribution. These are geometric measurements, not
direct flow measurements. Reported permeability computed using the imaged
geometry in Avizo was 2–37 × 10⁻⁷ cm² = 2–37 × 10⁻¹¹ m². This range is not
assigned to the exact 14% saturation point.

Thus if nonliquid occupancy is interpreted as obstruction volume in an initially
saturated pore, the 14% liquid case has 86% nonliquid fraction and contradicts a
universal assumption that a 1% occupation necessarily closes all spanning paths.
The sample envelope allowed drainage; the 86% complement is **not** a direct
measurement of ice volume. Nor does a connected CT segment prove an exact hydraulic
conductance at subvoxel resolution. KI contrasts with IX's NaCl bookkeeping salt;
the geometry and terrestrial sample history are not geographic Mars data.

Raw archive [Figshare 26105491](https://doi.org/10.6084/m9.figshare.26105491)
has accessible [API metadata](https://api.figshare.com/v2/articles/26105491).
The 12 TIFF stacks total 15,970,484,445 bytes; file inventory is included in
observations.json. Only metadata was retrieved, not the voxel volumes, so no
independent segmentation or pore-network solver is claimed. Numerical evidence in
this section is taken from the paper; no figure digitization or new CT count.

## 2. Salt: measured dry gas permeability, independent paired sandstone cores

[Zhang, Kang, Selvadurai & You, 2019, *Experimental Investigation of the
Effect of Salt Precipitation on the Physical and Mechanical Properties of a
Tight Sandstone*, DOI 10.1007/s00603-019-02032-y](https://doi.org/10.1007/s00603-019-02032-y),
[author-hosted PDF](https://www.mcgill.ca/civil/files/civil/317.pdf),
sections 2.1–2.3, 3.1 and Table 2. Initial pore volume and N₂ permeability
measured on each core, then salt precipitation from synthetic mixed brine
(~205 g/L total listed salts, chiefly NaCl, also CaCl₂/MgCl₂) by 60 °C drying.
After drying, gas permeability tested at 25 °C, 3 MPa confinement,
1.6/0.6 MPa inlet/outlet. Samples from deep terrestrial tight sandstone,
initial porosity 1–5%, not unconsolidated Mars regolith; permeability is
for dry nitrogen, not liquid brine. SEM shows crystals in pores, fractures,
and clay mineral surfaces, with secondary cracks; pore loss therefore need
not equal pure added solid volume. The supplied 12-row table transcribes
the paper's percentages, not recalculations from rounded Table 1.

Set f = relative measured porosity loss, k = measured post/pre permeability.
Compare idealized parallel (1−f), coating (1−f)^2, and Q-34-style neck
max(0,1−f/0.01)^2. Treat f as an observational proxy, not reconstructed neck
volume; these are tests of a **universal volume-only closure**, not fits to
the Q-34 compartment. As a sensitivity test train exponent p of (1−f)^p
on six 10/20%-initial-water-saturation cores, hold out the six 40/60/100%-cores.
Least squares log-space; MAE reported as absolute percentage points of k/k0.

| Model | Training MAE | Held-out MAE |
|---|---:|---:|
| Parallel | 9.38 | 39.73 |
| Coating | 4.77 | 29.50 |
| Fixed 1% neck | 85.74 | 48.61 |
| Fitted exponent p=2.816 | 3.45 | 22.08 |

The fixed neck predicts zero in all 12 cores but every measured value is
positive. The coating model overpredicts all 12. The fitted exponent fails
to extrapolate across starting saturation. Two individual cores KS5-15 and
KS1-17 lose respectively 13.69% and 13.38% porosity (0.31 pp apart) but
53.19% and 61.71% permeability (8.52 pp apart). These are different samples
and histories; the comparison is near equal **relative** pore loss, not
matched absolute crystal volume or controlled same-specimen causation.
The observed k reduction range is 10.04–64.74% (Table 2; accompanying
narrative rounds differently).

## 3. Implication and boundary

Volume accounting alone cannot select among coating, partial bottleneck,
or total closure. Fixed geometric extremes can remain labeled conditional
sensitivities; they cannot be a claimed Mars permeability law. The local
Q-34 1% pore neck case remains a possible geometry, not a universal threshold.
To identify an IX regional closure requires measured spanning pathways, pore-neck
length/radius distributions and phase histories (ideally co-located geometry and
liquid-flow measurement), not a new scalar calibrated on these Earth materials.
No planet state, archive, or solver modified.

Reproduce: `python3 check.py > /tmp/q36-micro-results.json; cmp /tmp/q36-micro-results.json results.json`.
Python standard library only.
