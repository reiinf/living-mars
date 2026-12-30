# Q-60: finite-step entropy-aware shared transport correction (bounded research)

**Actual operator.** This is Q54 `sphere/core.py`'s common, finite, four-species, extensive total-energy and axial absolute-angular-momentum transport, not a passive tracer or a model of prescribed Mars winds. It calls the actual Q49 low spherical quadrature flux and actual Q45/Q49 stable thermodynamics. Canonical energy `E0=E-href·W` is used throughout. The new guard changes only the common per-edge correction coefficient, never rescales/clips a cell, its energy, or its constituents. The low anchor must be donor-valid and actually phase-valid before correction as in Q54. Source `core.py` SHA-256 `5245f240b3993ae07be55b909759d99f31ed7690a39cb92b94e7b4a54c73016d` is frozen and peer-audited. No change to canonical IX.

## Temporal acceptance and local correction

For frozen stable caloric states define the projected-area mathematical entropy density

`S_A = sum_j m_j s_j^0(T) - Rd·D·ln D - Rv·V·ln V`,

with zero gas contributions interpreted as the mathematical limit, not a positive species floor. `S_A` is **not** base-pressure thermodynamic entropy `S_p`; it is a useful frozen horizontal diagnostic. At each guarded finite Euler step evaluate exact implemented nonlinear entropy change from old state to *raw preprojection* state, `ΔS = Σ A_i[S_A(raw_i)−S_A(old_i)] / Σ A_i σ_i,old`. The difference is formed before long-double summation (the caloric evaluation itself is double precision). Numerical acceptance is `ΔS >= −2e−12 J/(kg K)`; positive mathematical entropy is not proved below that tolerance. An adverse **low** anchor is not bypassed by accepting a better high candidate: halve `dt`/retry, eventually fail closed below `1e−6 s`. Energy/phase/finite donor checks remain.

For an already finite high candidate `F=F0+α δF`, if its nonlinear finite-step test fails, compute the gradient of area entropy at the actual current candidate. In local independent species coordinates and absolute axial J, north momentum K, canonical E, use `β=1/T`, `u_e,u_n`, `r=Rplanet cos(latitude)`. For species j of positive mass,

`g_j = s_j^0(T) − β h_j(T) − R_j[ln(m_j)+1] + β( |u|²/2 + Ω r u_e )`,

`g_E=β`, `g_J=−β u_e/r`, `g_K=−β u_n`. For ice and liquid R_j=0. At an absent species, no derivative is fabricated: the score omits its component; the subsequent actual finite entropy test still evaluates the correct zero limit. The entropy directional score for edge e is `dt α_e (g_R−g_L)·δF_e` including *all four species, E, J and K*. Rank the negative scores; choose a subset sufficient approximately to recover the deficit (bounded to half the adverse set per iteration) and halve only their common α. If no negative direction is available, choose the largest remaining normalized correction. This is a selection heuristic, not a derivative-based acceptance claim. Recompute the actual conservative candidate, actual phase/caloric guards and exact nonlinear finite-step entropy. At most 16 entropy-repair rounds, then **explicit** zero-high-correction fallback to the already checked low flux, not a global state rescale. The high-to-low fallback is documented in stats. Same shared coefficient on every extensive edge column and Q54 north-momentum companion means all cancellations remain exact to arithmetic accuracy.

## What the public `run` entry point checks

- `entropy_guard=True` by default, for `active=False` and no imposed heat; also actual `active=True` when every old cell is vapour-only (apart from the dependent arithmetic residual). The actual old→raw frozen test is applied **before** phase projection. If a candidate raw is not calorically valid on this path, its incident corrections are shrunk by the local admissibility guard; no metastable temperature is invented. `entropy_checked_steps` is the actual count. `entropy_guard=False` replays Q54 numerical path.
- Active condensed/mixed-phase stages are deliberately **not** certified by `S_A`. `entropy_skipped_active` counts them. `audit_phase=True` is an optional post-step diagnostic of `S_p(final)−S_p(raw)` per actual valid raw cell, at fixed σ,W,E,momentum. If raw I+L is calorically undefined, no `S_p` number is assigned; count as undefined. Unchanged phase cells are exactly zero. Even valid raw phase values are a separate finite check, not an entropy theorem across geometry, transport and projection. Imposed `heat` (including a supplied zero callback) disables the frozen guard because source entropy has not been accounted. Drag remains unsupported as in Q54.
- The inherited `dtmax` contract is positive finite or `+inf`; `NaN` is not explicitly rejected by Q54/Q60 parameter checks. Do not pass it; a strict API validation should be added separately. This was kept unchanged to retain the exact peer-audited numerical source. No live/browser/mobile entry point is implemented or verified.

## Actual finite numerical controls

All result files are actual `run` callbacks, not a comparison of independent equations. One BLAS/OMP thread. CPU is same-run process time, not browser/phone speed. Counter is the exact Q54 independent 1280-cell, 3600 s all-vapour negative entropy case: T210 K, 0.0002 W/σ, U20 m/s potential reference rotation, 1% zonal density perturbation.

| Method | default CFL ΔS J/kgK | cap30 ΔS J/kgK | min step default / cap30 |
|---|---:|---:|---:|
| Q49/Q54 low, guarded | +1.327693854e−4 | +1.363807302e−4 | +1.4843e−6 / +1.1117e−6 |
| Q54 high (guard disabled) | −4.984194336e−6 | −1.061959240e−6 | −1.3509e−7 / −1.7049e−8 |
| Q60 corrected high | +4.928227648e−8 | +6.980444105e−8 | +1.4383e−11 / −1.6470e−12 |

Default high 45/45 steps locally repaired, 1961 edge-repair events; cap30 116/120 locally repaired, 1189 repair events. Every repaired step retains at least one full-alpha edge; no zero-high fallback or low-anchor retry in either natural trajectory. Some cap30 steps remain negative at arithmetic acceptance tolerance; no claim of strict nonnegativity. Independent long-double review confirmed min −1.6468e−12; disabled cap30 had 110 negative steps. Actual active all-vapour `run(...,active=True)` reproduces the same counter outputs, with 45/120 checked steps and zero skipped. Guarded frozen default CPU 1.49 s vs 1.05 disabled, cap30 3.67 vs3.06; active 2.13 vs1.05, cap30 4.47 vs3.05 (single-thread actual measured in saved logs).

**Fidelity:** same Q54 320-cell 1-sol dilute active tracer mass/energy setup, frozen control: low variance 12.688462%, high 98.351477% unchanged exactly with or without guard, L1 vs approximate analytic rigid advection 5.47019e−7→6.75715e−9; high guard dormant, α=1 for all 526 steps. CPU high guarded 7.88 s vs disabled 5.46. Dry hydrostatic reference rotation at 80 and 320 for one sol, both low/high arrays *bitwise identical to Q54*: max wind discrepancy 80 1.0930e−6/4.0127e−6 m/s, 320 6.3961e−9/3.6446e−8 m/s (low/high), not exact steady state of discretization. Sharp exact-zero V/W front on 320/3600 s retains 88.868672% variance high versus77.331745% low and same high with/without guard, min final W/V 2.80e−15 kg/m² due transported material (not an inserted floor); exact-zero gradient heuristic never required here.

**Exact balanced continuum rotating contact, actual active entry:** constant mixture pressure on each latitude, exact longitude rotation of composition (separate from approximate dilute control). At 320/1 sol, variance high98.2942291% vs low11.7992037%, exact L1 4.9176694e−7 vs3.9378059e−5 (80.07× lower). At 1280/quarter sol, high99.9495545% vs76.4949251%, exact L1 7.9107257e−8 vs7.5656200e−6 (95.64× lower). High guarded and disabled controls agree identically on all reported accuracy metrics; all 544/274 active stages checked, zero repairs, min ΔS 8.1953e−8/8.2122e−9. High wind RMS error3.410e−6/3.796e−7 m/s, greater than near-rest low1.549e−9/5.993e−9 m/s: do not infer every accuracy metric improves. High guarded process CPU9.99/7.96 s vs disabled8.81/6.29 s. Reproduced by `contact.py`.

**Warm prior gauge counter:** 320, 6×100s, frozen warm mixed-zero-condensate Q47 failure. Q60 ± gauge uses canonical Q54 path, max gauge component normalized 1.56314e−10 (+2.31234567 MJ/kg), 1.14219e−10 (+7 MJ/kg), 0 (−7 MJ/kg); largest W difference8.53e−14 kg/m², T5.12e−13 K, wind3.10e−13 m/s, returned energy after inverse gauge7.16e−7 J/m². Exact matching steps and α. This heldout does not prove arbitrary reference invariance of discontinuous guard decisions.

**Mixed active phase:** Q54 actual 80 cells, 7200s, T273.16±4K, W≈250kg/m², low/high variance 68.764315%/87.828079%, unchanged from Q54. All 24 steps each are explicitly excluded from frozen certification. Local phase audit low 1065 valid cell-steps (855 undefined); high1128 valid (792 undefined) out of 1920 each. Minimum `S_p` phase increment −2.44e−13/−2.72e−13 J/kgK (low/high), no valid phase step below −2e−12. Undefined scores are **not** a claim of nonnegative entropy. No new phase closure or physical weather calibration.

**Adverse low anchor:** `guard_test.py` injects a deliberately synthetic conservative heat flux from the colder to warmer cell (−1e18 W at one oriented edge over 10 µs). Disabled run accepts real low flux and loses −3.24996e−8 J/kgK, with exact total energy residual zero. Enabled run refuses all states before callback. This is a guard test, *not* naturally occurring Mars forcing. Separate independent Q60 review injected an adverse high-face correction and observed actual zero-α fallback bitwise identical to the validated low anchor. Independent derivative finite differences 64 faces matched signs, maximum scaled error7.19e−8; exact final source peer reviewed. See `../q60-review.{py,json}`.

**Bookkeeping summary:** 5136 callback stages in saved numerical controls, max independent shared cell scatter 6.42819e-14, face interpolation defect 2.2142e-16; across the tested ledgers, max relative mass 2.39569e-15, water 1.64499e-15, energy 1.51856e-15, absolute axial angular momentum 1.44609e-16. No source stock was introduced. See `verification.json`.

## Reproduction

```
cd docs/research/Q-60/sphere
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for mode in counter active_counter fidelity mixed gauge; do python test.py "$mode" > "$mode.jsonl"; done
python rotation.py > rotation.jsonl
python contact.py > contact.jsonl
python guard_test.py > guard-test.json
```

**Decision:** GO as bounded numerical research and a targeted fix of Q54's known negative *frozen* finite-step case; not GO as an entropy-stable general moist spherical scheme or live IX. Full local entropy inequality, time convergence theorem, source/vertical/terrain coupling, unresolved raw cross-phase entropy, threshold branch gauge heldouts, and browser/mobile cost remain open. No global proof is claimed; only exact accepted total diagnostic for the subset named above, and conservative flux bookkeeping.
