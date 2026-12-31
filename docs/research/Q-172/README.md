# Q-172 — adaptive derived optical table, finite trace envelope and exact fallback in actual Q162/Q167

**Research only.** Explicitly approximate optical hybrid, not another thread benchmark. No mass/nuclei discarded, no radius clipping, no extrapolated refractive indices, no altered Q162/Q155/phase guard, no weather forecast or IX change. The numerical source remains pinned IY11/Q144 and extended Q167 compiled conditional homogeneous spheres, not calibrated physical broadband or wholly direct Clapp measurements. All official raw data remain local; no publisher raw tables redistributed.

## Method and non-guarantees

The expensive 37×3 additive optical moment calculation is replaced only for selected low optical-area contributions. Derived table stores dimensionless [extinction, scattering, scattering×asymmetry], solar+35 native LW+tail. Mie source itself and original Q162 per-bin Nπr² weighting, accumulation order, Q125 passive adding, radiative stage, shared momentum/enthalpy, finite cohort/N and phase evolution are unchanged. Exact fallback is Q160 batched original-Q144 moment evaluation (bitwise baseline versus stored Q162). Extended standalone fallback uses Q167 exact original large-sphere direct calculation. Q162 coupled optics remains ≤100µm; Q167 standalone >100–250µm is NOT a coupled guard extension.

Table build: 97 direct derived points, 19 leaf cells, 4 deterministic log-radius bisections triggered by calibration-center max absolute moment deviation >.15, limited to low branch. Convex interpolation on linear T/log radius, no cross-boundary interpolation between ≤100 original Q144 recurrence and >100 Q167 stronger recurrence/quadrature. Low table T190–220K and r.8–100µm; narrow high table T190–215K and r110–150µm. Other mathematically supported T/r use direct fallback; outside source support reject. Each leaf has a center direct calibration and two independently selected interior direct challenges at fractions (.23,.71) and (.77,.29). Empirical envelope Ecell=4 times max center moment absolute discrepancy +1e−4 (deliberately conservative), both challenges must be within it. All 19 passed. This is measured empirical evidence, **not an analytic bound throughout a rectangle** or accuracy theorem. Raw table interpolation moment errors can be appreciable (unweighted actual max 1.18602); we do not claim accurate individual optical coefficients for every surrogate. A shared column optical-depth error budget limits their contribution, and independent actual held-out queries test the observed error. Exact fallback when neither acceptance policy establishes a budget.

Two separate policies:

1. **Finite-bound trace mode.** Conservative Q167 finite-series/passivity analysis, original Q144 truncation covered by larger Q167 bound. For passive scattering partial-wave coefficients Re(a_n), Re(b_n)≤1, Eext≤4N(N+2)/x². Conservative truncation N≤x+6x^(1/3)+11; decreasing ratios at x≥.001 imply global finite computed partial-wave extinction upper 631,140,804. For x<.001 Rayleigh f=(m²−1)/(m²+2), extrema over all actual compiled RI knots nmin=.83183, kmax=1.28724, denominator bound 1.0349543313>0, gives Eupper .015594715. We take 1.000001 margin on larger value. Any passive surrogate within that E bound and passive source finite partial wave have component-wise absolute difference ≤2Eupper, since |Sg|≤S≤E. Charge actual area Nπr²×2Eupper against shared optical-depth budget. This is a conservative **finite-series passive optical-depth envelope**, not a rigorous infinite-series remainder, IEEE floating-point interval proof or full nonlinear multiple-scattering flux bound. Independent actual direct coefficients/fluxes tested; true optical-depth error much smaller than charged bound. Trace is represented with nonzero passive interpolated optical moments, not omitted; ice/count and drag unaffected.

2. **Hybrid.** First take finite-bound where admissible; otherwise if rectangle challenges passed, charge actual area×empirical Ecell. Shared budget across all positive cohorts and both layers per column **2e−5** per additive optical-depth component (sum of charged scalar maximum component errors). Convex surrogate must be finite/passive. Any out-of-table, failed validation, nonpassive or overbudget query falls back exactly. This is only an empirical envelope for the latter cohort class and only on observed independent actual queries. The actual held-out maximum full flux error, stage state/ledger error and number of envelope violations are measured, not inferred from optical bound.

Build cost 62.984s process CPU /45.877s wall. Derived compressed table 82,378 B, raw numeric moments+coordinates87,688 B plus 20KB metadata, no raw source table. One-time derived build, cache static thereafter. No claim cost/size of mobile/WASM app.

## Actual independent Q162 complete coupled stages

Primary late cohortfastresume-last (t14400s endpoint, 25 cloudy columns, **284 positive pre-radiation cohorts**), plus heldout resume-first (21 columns /230 cohorts) and original cohortfast-first (3 columns/36 cohorts). Pre-stage inputs from actual immutable q8/s4/I/N/U/Ng, unchanged reverse-phase ordering; no synthetic rebuilding of particles. Direct improved baseline stage exactly matches 114 original Q162 stored or omitted fields in each case.

| Actual stage / mode | finite-bound accepted | empirical accepted | exact fallback | max optical column flux error W/m² | observed budget violations |
|---|---:|---:|---:|---:|---:|
| late finite-only |147|0|137|2.8422e−14|0|
| late hybrid |147|97|40|1.3601e−5|0|
| resume first hybrid |103|90|37|9.8933e−6|0|
| original first hybrid |0|25|11|3.7324e−6|0|

Every candidate is a complete actual Q162 coupled step, not just compared moments or postprocessing. Predeclared actual acceptance: zero envelope violations, max measured optical column flux ≤.01W/m², max q/s absolute difference ≤2 in native units and N max-relative-to-reference ≤1e−5. All tested cases pass that measured criterion. This does not certify successive approximate time integration; no multi-step trajectory extrapolated.

Late finite-only: all six q/s/I/N/U/Ng state arrays **bitwise identical** to direct baseline; four source ledgers differ only at floating rounding (max surfaceHeat7.276e−12 J/m², layerHeat5.457e−12 J/m², optDelta5.684e−12 J/m², optTau1.0482e−17). Max actual per-bin weighted moment difference6.600e−15 and unweighted error1.18602; charged max column budget1.99290e−5. This is strong observed single-stage trace-only result, not a universal bitwise promise.

Late hybrid: final q max absolute .000800550 J/m² (enthalpy component), s .00303610 J/m², explicit mantle I1.09642e−13 kg/m², N2.38419e−7 in native areal count, U.000240326 and Ng3.00352e−7; phaseBorn exact, phaseRelease1.38713e−10. Max actual optical depth difference7.74403e−8 (SW), max per-bin weighted moment2.40534e−6, unweighted empirical moment1.15233. Max charged column budget1.99290e−5. ASR/OLR source fluctuations4.29437e−6/1.36003e−5 W/m²; max surfaceheat difference after dividing by dt1.51805e−5 W/m². All 114 state/ledger arrays' max absolute errors and relative-to-max are recorded, not just few state fields: e.g. large native angular flux h_FJP absolute4.41581568e8 (~1.004e−12 relative to array max), h_Si3.43211008e8 (~1.916e−11 relative); h_FE9297 (~1.348e−12 relative). Their extensive units/scales make raw absolute comparisons different from local J/m²; values not suppressed. Some roundoff residual arrays have order-one relative-to-max because the reference is near zero; absolute errors (e.g. representation6.939e−18) recorded. These numbers **are not exact hybrid state parity**. Independent whole-sphere mass/energy/nuclei and local TOA checked below.

## Actual performance

Three paired full late-stage repeats, same physical state, actual original exact improved Q160 batch baseline and Q162 original deterministic 3-column worker mode, no new thread tuning. CPU/wall seconds:

| policy | median CPU | median wall | CPU ratio | wall ratio | sampled process RSS peak median |
|---|---:|---:|---:|---:|---:|
| exact |69.6961|30.5344|1|1|267,669,504 B|
| hybrid |17.9550|9.4396|.257618|.309146|266,702,848 B|

Hybrid **74.24% less process CPU /69.09% less wall** across this actual cold stage timing set. Table prebuilt and loaded once; property cache reset each repeat for both policies. Trace-only one measured full stage CPU36.4383s/wall17.2466 vs matched exact first69.8274/35.0065 (roughly half CPU/wall, not 3-repeat claim). Independent resume-first hybrid CPU54.4747→16.2175 and wall23.6515→8.0128, original first4.8280→3.5925 and wall4.0339→3.3589 (one pair each). Benefit depends actual mode/radii/finite areas; no arbitrary threshold to force performance. Whole-process RSS sampled at ~20ms shared host, includes imported Python/native/runtime/caches/allocator, not isolated or mobile memory. Data stored in stage-results.json. Build cost amortization for similar late workload ~1.2 CPU steps /2.2 wall steps at these medians, not an expectation for every case.

## Extended Q167 actual heldouts (standalone diagnostics only)

All 12 previously archived rejected-layer Q161 optical-only columns from Q167, 81 positive bad-layer cohort queries: 12 accepted empirical, 65 exact overbudget/unvalidated, 4 exact outside table. Of the 16 >100µm cohorts only 1 empirical accepted and 15 retain exact. Reuse unchanged exact archived per-cohort reference for fallback in this **comparison** (not a measured runtime speedup); intact layers and genuine large tails preserved. Max observed full column flux discrepancy4.763e−6 W/m², max moment depth discrepancy5.100e−6; no query envelope violation. Actual 199.906µm/195.3664K cohort outside narrow table was freshly computed direct, weighted moment bitwise matches original extended archive (CPU7.241s/wall2.009s); remains exact and Q155 unsupported earlier .2 endpoints remain no new dynamics. 245.992µm genuine bin likewise outside table, never approximated or omitted.

Separate actual Q156 prior rejected tiny trace r130.4650893µm, T197.8282873 K, area2.12401709e−20 m²/m²; true Q167 direct vs table 3 paired repeats: direct CPU3.50744s/wall1.22182s; lookup CPU0.000090525s/wall0.000090363s. Actual weighted component error1.30533e−21 below conditional finite-envelope charge2.68112e−11. This is a single optical trace calculation, not restoration of missing rejected full column or permission to advance past original Q162/Q156 guard. Significant >100µm optical contributions remain direct, not discarded to get speed.

## Reproduce / independent QA

Restore exact Q144 official raw local cache first following Q144 README, SHA matched. Then:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
    python table.py
    python experiment.py
    python extended_test.py
    python verify.py --replay

All derived artifacts individual files <800k. verify.py independently checks pinned source/cache SHA, node/challenge reconstruction and direct selected node replay, actual archived reference values, measured actual query envelope and mode classification, all stored stage field errors, independent dry/water/energy/nucleus/TOA and q8/cohort representation, no extrapolation, 3 paired medians and exact fallback. Optional complete late ref/finite/hybrid replay verifies every saved field error including omitted original ledger fields. Real Q162 direct original archived equality checked before comparing approximate runs.

**GO:** conditional trace-focused bounded optical-depth surrogate research and empirically measured same-step hybrid speedup with conservative exact fallback on actual Q162/Q167 archived inputs. **NO-GO:** universal interpolation error guarantee, guaranteed nonlinear flux or repeated-time convergence, full physical calibration, unchanged hybrid state, new >100 coupled support, phone/browser performance or IX integration. For any future physical adoption independently test actual successive trajectory, phase/guard transitions, withheld warmer/colder/radius domains and independent device performance; fail closed to direct solver when scope/budget not established.

Final independent verifier --replay **221,284 checks passed**, including freshly repeated late exact, finite and hybrid complete steps and every field-error comparison. Independently computed global dry/water/energy residual ≤2.641e−17, nucleus residual ≤4.106e−18, q8/cohort representation ≤6.939e−18 kg/m², radiation TOA ≤1.456e−13 W/m². Maximum observed per-query utilization of its charged envelope: trace-only 9.40e−10; hybrid late .27363, resume-first .27264, original first .26327. No actual heldout envelope violations. These are measured populations and conditional finite-wave Δτ evidence only. Final full package ~2.5 MB, largest file <483 KB.
