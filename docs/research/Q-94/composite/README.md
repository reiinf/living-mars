# Q94 · Finite coarse/fine interface routing with actual Q80/Q86 phases

**GO for a conservative composite face graph, NO-GO for substituting it as a locally accurate hydrology or weather model.** Synthetic 2×1 m sloped bed with .5 m left-side elevation plateaus; exact Q80/Q86 phase solvers, actual Q74 finite pure-ice heat/source packet, Q69 represented source debit and Q58 native paired face sweep. No global current, terrain inference, rainfall, atmosphere transport or saline chemistry (Q92 separately). The source is on the fine side in every matched fine/composite comparison, identically located at that base resolution. Different finer resolution changes source receiver cell area/center, so grid sensitivity includes discretization of source contact, not a pure truncation-error convergence rate.

## Exact interface geometry and finite ledgers

Composite rectangles are exact unions of base cells. Areas are sums, bed is area-average (uniform within each coarse plateau in this test). Shared face coverage enumerates each physical base cardinal segment once: coarse face touching multiple fine cells becomes separate faces, each with its own overlap width and center separation (half width each side); same pair's collinear segments sum their widths. Distance is normal center separation, not a diagonal path. Domain interface width equals 1m exactly at both resolutions, or zero in cut control. Native arrays regenerated from validated base geometry before use: integer endpoints within range, one-dimensional finite positive distance/width, unique represented graph edges and disjoint edge colors. No concurrent double-debit from coarse cell. Monolithic uses the exact Q48 cardinal ordering; composite greedily colors and alternates sweep order, so time splitting is tested. No unvalidated general graph passed to the Q58 public rectangular solver. No subcycling or interpolation-created boundary stock; all interfaces advance on common dt.

Each accepted represented mobile mass `dm` carries actual donor liquid enthalpy `dm*h`; liquid depth PE removed and credited exactly as Q80, and total bed PE accounts all phase mass at common datum. Local Q80 pure thermal or actual Q86 finite rigid gas U equilibrium after face/pulse can freeze or melt and alter next face mobile availability; ice/vapor cannot travel horizontally. Q86 gas volume, dry gas and substrate C are area-extensive and initial T/RH uniform within coarse groups. Native mechanical dissipation is recorded once, not also deposited as heat. Integrated cross-interface water and carried enthalpy are signed positive into left. **Carried enthalpy is an absolute Q51 common gauge**, not literal supplied heating; total can exceed external heat bank because existing ice/liquid have reference energy. Left-domain E includes phase storage and local hydro potential, ΔE equals signed cross carried enthalpy + signed received/removed column PE + interior left face hydro change; phase inversion preserves local E. Source feeds only right. Right/combined stocks independently conserved. No fixed infinite gas or water reservoir.

## Results: net flux versus local accuracy

2kg finite source, 1.2MJ bank, 120s; fine receiver near (1.4,.4)m; left 260K with imposed 10kJ/K per m² substrate, right 280K with 1kJ/K per m². Air variant uses 50m³/m² rigid local volume, dry 15kPa, RH .85 left/.05 right. These controls are not geographic or measured contact conditions.

| mode | base spacing | dt | fine net cross W kg | composite net cross W kg | composite vs restricted fine W map L1 kg | ice map L1 kg |
|---|---:|---:|---:|---:|---:|---:|
| thermal | .25m | .6s | 1.931883 | 1.927248 | .459867 | .011434 |
| thermal | .25m | .3s | 1.942066 | 1.937787 | .462338 | .012625 |
| thermal | .125m | .3s | 1.934141 | 1.929438 | .670387 | .022141 |
| finite air | .25m | .6s | 1.594093 | 1.589715 | .770777 | .426762 |
| finite air | .25m | .3s | 1.609316 | 1.604994 | .780132 | .428023 |
| finite air | .125m | .3s | 1.454886 | 1.450185 | .948946 | .545268 |

Composite coarse spacing fixed .5m. Integrated net cross W agrees within ~.22–.32%, but maps do not. At .25m/.6s thermal left final ice fine .347348kg/composite .337831; air fine 1.118623kg/composite 1.068752 (local phase differences far larger than signed boundary difference). Fine→composite .25m cells 32→20, faces 52→32; .125m 128→68, faces 232→124. Structural face-count reduction, not measured browser/device speedup. With .3s held constant, finer air grid changes integrated cross W ~9.6% and maps on common .5m observation bins (fine L1 W .616997kg, composite .461414kg; thermal fine .354576, composite .148005). These are diagnostic spatial differences with uniform redistribution of each coarse cell for common physical bin restriction, not a resolved subcell map. Fine-to-composite full map L1 worsens on smaller fine cells with fixed coarse spacing; no local convergence demonstrated. Time halving alone does not remove coarse phase errors. Cut case exact zero crossing mass, enthalpy and column-work even with possible initial vapor, and no left condensate produced by right source. This distinguishes conservation, integrated throughput, spatial distribution, and heat/phase nonlinearity. Refinement near wet/freeze fronts should be researched before claiming equivalence.

Actual direct monolithic Q80 control exact L/I/T/E fields; actual Q86 monolithic direct reference T/V exact, L/I L1 ≤6.89e−16/6.96e−15kg, E L1 2.85e−9J. This validates the adaptation against real prior code for matching regular geometry, not environmental validation.

## Reproduction

```
cd docs/research/Q-94/composite
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python run.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python verify.py
```
14 archived cases, compact exact arrays (NPZ <50KB, JSON <300KB). Geometry/face graph, phase fields, explicit boundary ledger, dependency and output SHA. 1,939 assertions passed: independent rectangular overlap/center distances and actual native interface BE roots (≤1.98e−15m³; represented debit/credit ≤5.43e−20m³); separate unequal rectangular heldout with finite gas, four non-divisible heating windows and cut. All-step max W=1.78e−15kg, boundary W=5.33e−15kg, boundary combined local energy=5.83e−9J, total finite E=1.63e−9J, native face work discrepancy 8.22e−15J, direct raw Q45 caloric cell discrepancy 9.67e−6J. Actual source/receiver energy and finite heat ledger reconciled; no environmental validation, live user UI or global IX run. This research entry point was actually run, not installed into live world.

Independent root heldout (`root-qa.py/json`): anisotropic dx=.19m, dy=.27m, 28 cells/46 faces, shared width 1.08m and all center distances/subface widths exact. Actual 77s finite air scenario with nondivisible .37s route steps transferred 0.704422kg across connected interface; cut exact zero. Boundary W≤5.55e−16kg, boundary E≤1.15e−10J, total finite E≤2.33e−10J. This is separate from the archived main grid and confirms the conservative interface, not local accuracy.
