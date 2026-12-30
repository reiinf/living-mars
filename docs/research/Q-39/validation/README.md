# Q39 independent validation (predeclared gates, research-only)

Before implementation or results, the following engineering gates are fixed.
The same synthetic gradient-wind case as Q37, U=20 m/s, T=210 K, R=3389500 m,
rotation 7.088e−5/s, g=3.71 m/s², 636 Pa reference surface pressure, 88775 s/sol.
σ ∝ exp[−(U²+2ΩRU) z_unit²/(2 Rgas T)]. Computational sphere flat, no heat,
no drag, no terrain torque. These thresholds are numerical engineering gates,
not observational constraints or proof of climate validity.

1. For a closed dry sphere, |global mass residual|/mass0 ≤1e−10 and
   |total E residual|/E0 ≤1e−10 after each saved checkpoint. With explicit heat,
   compare E change against the independently integrated accepted stage source,
   not against zero. Reject negative/nonfinite σ, temperature or tracer; no
   global rescaling, clipping, or hidden source. Independently reconstruct
   each accepted stage's local mass/energy update from supplied edge fluxes
   and heat; max relative per-cell residual ≤1e−10.
2. On the flat unforced sphere |absolute axial J drift|/|J0| ≤1e−10.
   Relative wind J has its own gate ≤1% at 30 sols (not masked by large
   planetary moment). Wind vector RMS ≤0.5 m/s, σ relative RMS ≤1%;
   independently track surface pressure, T RMS and extrema, kinetic/internal
   partition. Engineering lifetime gate requires 30 sols, with at least two
   comparable meshes; 320 alone is NOT numerical convergence.
3. On the dry closed flat adiabatic sphere compute available exergy
   A = ∑ area [K + σ cp(T−T0−T0 ln(T/T0)) +
   Rgas T0(σ ln(σ/σmean)−σ+σmean)].
   Entropy S = ∑ area σ(cp ln(T/T0)−Rgas ln(σ/σmean)).
   Since E, M fixed, ΔA = −T0 ΔS. At checkpoints allowable cumulative increase
   max(1e−10 E0, 1e−8 A0); decrease of S beyond corresponding dimensional
   tolerance fails. Also report A loss separately; entropy increase can hide
   wind erasure and is NOT a lifetime pass. For forced thermodynamics,
   source entropy flux must be accounted for before applying an entropy test.
   A per-cell entropy change alone is not a valid inequality (entropy crosses
   cell faces); do not claim a local inequality without stage-resolved entropy
   flux plus a declared consistent numerical entropy pair.
4. Hydrostatic rest over prescribed z=6000*x−3000*z_unit, density max relative
   change ≤1e−10, speed max ≤1e−9 m/s. Acoustic mode analytic linear solution
   at phase .6 and 2π+.6, at 1280 cells density/velocity relative L1≤10%.
5. Passive donor tracer (positive concentration + constant uniform control)
   cumulative conservation and uniformity errors ≤1e−10; stage mass residual
   ≤1e−10; nonnegative all stages. Diagnose tracer mixing separately from
   conservation. Final mass/energy audit after any accepted extension.
6. Reproduce relevant Q37 controls on identical geometry/initial state/cadence.
   Record CPU seconds, steps and actual horizon; never infer browser performance.
   Run one heavy case at a time: OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
   MKL_NUM_THREADS=1. Save independent checkpoints immediately; don't wait until
   all cases finish. If a cloud reset loses raw files, clearly distinguish
   previously observed values from reproduced outputs.

The validator is not an IX modification and uses no future canonical world
state. It is an independent synthetic stand; unpassed gates are NO-GO for live
integration, not proof that all alternative schemes fail.

Anti-overfit checks predeclared before core implementation: independent exact
steady family members U=−8 and +35 m/s, T=190 K (normalize negative exponent
with erfi); a nonaxisymmetric localized +20 K thermal perturbation; real
motion in forced case; acoustic modes. A fixed equilibrium stand alone is
not enough. Any reference-specific correction must be local and derived
from evolving cell state, not the known analytic test profile. Terrain
fallback must be labeled as old operator rather than Q39 capability.
