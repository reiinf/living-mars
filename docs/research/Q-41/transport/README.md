# Q41 bounded conservative tracer transport (research only)

Predeclared engineering targets:
1. Use real accepted Q39 stage mass rates, never independent reconstructed
   carrier flux. Local partition, carrier stage residual, per-species mass,
   global/local concentration bounds and uniform preservation ≤1e−10
   (absolute ratio for bounds, relative mass elsewhere); no negative species,
   no global rescaling or clipping. Q39 dry trajectory must be unchanged.
2. On invariant latitudinal ratio 0.001+0.0009 sin(4 z), exact continuum
   variance ratio is 1. Q39 donor baseline lost 98.83% at 320/30 and 71.44%
   at 1280/10. Compare actual same-stage baseline and FCT: desire ≥2×
   variance retention and lower L1 at both target horizons, no hidden smoothing.
   Better retention alone is not full accuracy; report L1/L2 and bounds.
3. Independently smooth rotating ratio .1+.08 x and sharp front rotating
   under both wind signs. Analytic advection oracle uses cell-center point
   values, not true finite-volume cell means; sharp-front metric includes
   sampling error. Report quantitative convergence across 80/320/1280
   at common horizon, don't call 320 alone convergence.
4. Uniform ratio, finite randomized partitions, zero pools, multicomponent
   water-vapour/ice/dry residual shared limiter and water total conservation.
   Reject gross donor mass fraction >1 or inconsistent accepted mass flux.
5. Performance: process CPU time per callback and steps; no browser FPS claim.

Method: donor-cell low-order extensive update, local tangent-plane linear
mixing-ratio reconstruction (upwind or central candidate), then an FCT
antidiffusive common edge transfer. Each cell constrains its allowed increase
and decrease to old neighboring ratio extrema × actual next carrier mass.
One factor per face across all components, including residual carrier, preserves
partition and reduces to a bounded shared transport. Final SSPRK2 convex
combination uses both accepted mass stages; no phase/heat source is invented.

The high-order face candidate and limiter improve passive transport only.
For a moist prognostic core, applying these constituent fluxes would require
compatible latent/sensible/pressure-work energy flux accounting; the present
dry callback cannot simply replace native moist energy/species fluxes.

Reproduction (fresh log paths; run sequentially):

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python test.py
    python run.py 1 1 --out fresh-screen-80.jsonl
    python run.py 2 1 --out fresh-screen-320.jsonl
    python run.py 3 1 --out fresh-screen-1280.jsonl
    python run.py 2 30 --cases lat --out fresh-long-320.jsonl --checkpoint fresh-320.npz
    python run.py 3 10 --cases lat --out fresh-long-1280.jsonl --checkpoint fresh-1280.npz
    python run.py 2 3 --U -8 --out fresh-retrograde.jsonl
    python run.py 1 1 --cases zero_front,multi_zero --out fresh-zero.jsonl
    python entropy_compat.py

See RESULTS.md, verification.json and summary.json for the archived
runs. The advection oracles use cell-center samples on the triangulated
sphere, not exact cell-average quadrature. This is most consequential
for sharp fronts; same meshes, initialization and accepted mass fluxes
are used for all methods, so the relative comparisons remain useful.
The shared accepted net mass flux does not model unresolved bidirectional
subcell mixing or phase change.
