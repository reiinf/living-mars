# Q100 · Adaptive spatial refinement at the finite wet/phase front (Q94 continuation)

**GO for conservative one-way adaptive refinement in this bounded synthetic experiment; NO-GO for locally accurate general DEM routing or an established performance win.** Actual Q94 rectangular geometry, native Q58 signed face debit, Q74 finite melt packet, Q80 thermal/Q86 gas phase inverses, and separate boundary/energy ledgers retained. The source stays on the fine side and receives the same finite heat and spatial contact in matched runs. Q94 fixed composite conserved mass/energy and matched integrated cross-interface flow but had substantial local phase-map errors; this follow-up measures full phase maps, not just net flow.

## Adaptive geometry, state remap, markers

Same 2×1 m synthetic sloped domain and .5 m left plateau geometry, source 2kg ice, 1.2MJ finite heat bank, 120s. Base fine resolutions .25/.125m, fixed coarse side .5m. Rectangular tiles exactly partition base cells; shared boundaries enumerated once from overlapping cardinal segments, correct normal center distance, disjoint colors. Every native face array regenerated from validated geometry. A marked tile splits one level in both available dimensions (no coarsening or extrapolated reconstruction). Entire bed uses one fixed base-min gravitational datum across refinements (even if coarse average hides a local minimum). Source object retains water, energy, bed datum, source footprint and heat/injection schedule; only receiver index is reassigned to the same physical base cell. No global remap, no valve or forced added water.

Conservative prolongation: child fraction = child area / parent area. Exact extensive fields **W, L, I, V, E, substrate C, rigid gas volume and dry gas mass** assigned by that fraction, T and carried liquid h unchanged. Uniform parent areal stock means child depth L/(rho*A) unchanged, same gas density/partial pressure and same substrate per-area capacity. Sum hydrostatic storage Σ g L_child²/(2ρ A_child)=parent hydro exactly; similarly weighted child bed PE preserves parent PE in fixed datum. No added latent heat, no repeated equilibration/draining, no duplicated stock. Child phase agrees with independent actual phase inverse because all extensive quantities and area scale together. This does **not** recover subcell variation previously lost: wet stock in a marked coarse cell is distributed uniformly for the refinement and is allowed to evolve afterwards. A future conservative coarsening operator would need additional treatment of mixed phase, hydrostatic and kinetic energy; not attempted.

Conditional front marker (not a calibrated error estimator): candidate coarse tile contains mixed condensate or has a cardinal neighbor with max total condensate areal stock ≥.02 kg/m² and ΔT≥1K, ice fraction difference ≥.05, or mobile areal mass difference ≥.02 kg/m². Only mark existing coarse tiles and only at adaptive checkpoint/thermal event, not every route face. No front beyond cut means no regrid. Sensitivity .2kg/m² and 2.5s checkpoint vs base .02/5s. All matched fixed controls have identical checkpoint/time splits, and cadence sensitivity compared to its own cadence-matched fine run. Fixed equal-cadence heldout reproduces actual Q94 all W/L/I/V/E/T fields exactly; no silent change of phase or hydro law. Adaptive route energy/mass audits carried across regrids; pre/post raw arrays for every actual event archived separately.

## Full local phase-map result (not integrated flux only)

Conservative uniform areal expansion of final coarse tiles to base lattice for comparison to independently evolved fine map. Phase-map L1 = sum of L, I and V map absolute errors (kg), not merely net W. Each resolution compared to its own fine run.

| Scenario | fixed coarse phase-map L1 kg | adaptive phase-map L1 kg | adaptive initial→final cells | adaptive/fine face visits | adaptive/fine phase inversions |
|---|---:|---:|---:|---:|---:|
| thermal .25m | .508955 | .002263 | 20→32 of32 | .9423 | .9951 |
| air .25m | .886199 | .00000003121 | 20→32 of32 | .8990 | .9982 |
| thermal .125m | .726721 | .004400 | 68→128 of128 | .8822 | .9954 |
| air .125m | 1.065649 | .000657 | 68→119 of128 | .7698 | .9980 |

Base .25m thermal adaptive cross water 1.94569369kg vs fine1.94569409; mixed phase map improves far more than that tiny integrated difference would suggest. Base air adaptive cross1.61351663kg vs fine1.61351663. .125m air adaptive net1.45489214 vs fine1.45489026kg. Earlier Q94 fixed composite's close integrated flux was not a local success; using the same actual operators but resolving fronts before/during wet arrival is what helps here. Adaptive no longer remains much coarser over most of wetted domain. At 2.5s cadence with matched fine control thermal phase-map L1=.001211kg, air=0 exactly; threshold .2 result thermal .002263 and air 8.682e−7kg. This narrow sensitivity is not a general convergence or parameter calibration. Both cut cases exact zero crossing and no refinement. Fine grid changes physical receiver contact and resolution, so compare within each base grid. No actual weather or geographic phase prediction, no extrapolated global river.

## Measured cost: no general speed win

`benchmark.py` interleaves three repetitions of fine/coarse/adaptive for each resolution/mode, native compile excluded and raw audit snapshots turned off; asserts deterministic exact final field SHA and same face/phase calls as archived runs. `benchmark.json` contains individual CPU and wall times, medians. Face visits decline but costly phase inversions are almost unchanged because the coarse dry region was not doing expensive phase solves anyway; repeated remesh/bookkeeping also costs time.

| Scenario | median CPU fine s | coarse s | adaptive s | adaptive/fine |
|---|---:|---:|---:|---:|
| thermal .25m | .4210 | .3456 | .4539 | 1.078 |
| air .25m | .2396 | .1356 | .3892 | 1.624 |
| thermal .125m | 3.7533 | 1.9405 | 3.2150 | .857 |
| air .125m | 1.3496 | 1.1289 | 1.4474 | 1.072 |

Substantial timing spread (e.g. air finegrid fine 1.129–4.183s), three repeats on shared CPU, no device/browser benchmark. Exact face/phase counts are stronger cost evidence. **No robust speedup**: one scenario median improves, three do not. Fixed coarse is cheaper but inaccurate. One-way refinement often grows to almost all fine cells. Further research would need localized time stepping, robust conservative coarsening or phase-work optimization; none assumed here.

## Reproduction and bounded QA

```
cd docs/research/Q-100/adaptive
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python run.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python benchmark.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python verify.py
```
20 actual cases, 36 actual regrids, pre/post NPZ ~320KB, final exact fields ~85KB, compact JSON ~325KB. 4,347 checks: every raw parent W/L/I/V/E/C/Vg/Md, hydro/base PE and source index reconstructed from archived dyadic splits exactly; independent odd anisotropic varying-bed remap parent W≤5.56e−17kg, E≤5.83e−11J, hydro≤4.07e−20J, bed PE≤2.23e−16J, depth≤2.78e−17m, phase inverse≤2.78e−17kg and T≤2.85e−13K. All-step total E≤1.40e−9J and W≤1.33e−15kg; boundary W≤3.56e−15kg, E≤3.07e−9J, native face work discrepancy≤5.78e−15J. Separate original Q94 fixed matching and actual small nonaligned adaptive heldout. Actual research entry exercised, not live world or user UI. No saline chemistry, radiatively evolving atmosphere, real contact, coarsening or planetwide DEM calculation.

Independent root anisotropic heldout (`root-qa.py/json`): dx=.16m/dy=.27m, factor3, 38→44 child tiles, arbitrary fields area remap W/E exact, hydro residual 8.47e−22J, bed PE1.73e−18J. Actual 77s/.37s route, 3.1s adaptive cadence, five regrids, 54 final cells, cross0.761094kg, W2.22e−16kg, boundary E1.62e−10J, total5.82e−10J. This supports conservation, not performance or natural front calibration.
