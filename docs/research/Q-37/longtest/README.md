# Q37 independent long-duration controls (research-only)

Engineering gates predeclared BEFORE original runs: 30-sol steady gradient-wind
RMS vector error ≤0.5 m/s, relative wind angular-momentum error ≤1%,
density relative RMS ≤1%; total mass drift ≤1e-10. Rest on prescribed
terrain ≤1e-10 relative density change, speed ≤1e-9 m/s. Acoustic mode
errors compared with analytical linear dynamics at equal phase, ≤10% relative L1
at 1280 cells. Full thermodynamic core: total energy residual ≤1e-10 with no
source (or forcing accounted for); finite positive mass and internal energy;
tracer mass conservation ≤1e-10 and nonnegative. Engineering targets, not
calibrated uncertainty or physical validation.
Barotropic pseudoenergy available above flat uniform equilibrium calculated
by relative entropy; absolute pseudoenergy is offset by arbitrary log-density
reference and not a reliable drift metric.

**Executor reset:** pre-reset runs were lost from storage; observed checkpoint
values separately preserved in PRE-RESET.md and not represented as byte-exact
reproductions. Restored scripts reproduce the mathematical scenarios; files
generated after reset are separately labeled. Limit concurrent jobs and set
OPENBLAS_NUM_THREADS=1 to avoid overloading the shared executor.

## Reproduced after reset

Run sequentially from this directory (avoid spawning simultaneous 1280/5120
long tests in shared CPU-constrained environment):

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python baselines.py 2 q35 10 > reproduced-q35-320.jsonl
python thermo_long.py 2 10 steady q37 > reproduced-q37-320.jsonl
python thermo_long.py 2 10 steady q37axial > reproduced-q37axial-320.jsonl
python thermo_long.py 3 1 steady q37 > reproduced-q37-1280.jsonl
python thermo_long.py 3 1 steady q37axial > reproduced-q37axial-1280.jsonl
```

All initial conditions are analytic gradient wind, U=20 m/s,
T=210 K, R=3389500 m, rotation=7.088e−5 s⁻¹, reference surface
pressure=636 Pa, flat dry sphere. A sol=88775 s. Each run restarts its
integrator at integer sols, clipping the last step; forcing offsets preserve
absolute clock. Tracer inventories persist across all segments.
Available exergy for the full energy core uses
`A = ∑ area [K + σ cp (T − T0 − T0 ln(T/T0)) + R T0 (σ ln(σ/σmean) − σ + σmean)]`.
For flat, closed, constant total E and mass, ΔA = −T0 ΔS (entropy);
positive drift is thus a nonphysical decrease in discrete thermodynamic entropy,
not simply redistribution of wind and planetary J. This is diagnostic of the
tested idealized dry-column EOS, not an actual Mars atmospheric entropy budget.

| Scheme | cells | sols | RMS m/s | Wind J Δ% | Abs J Δ% | Exergy Δ% | K Δ% | T RMS K | Surface p RMS Pa |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Q35 MUSCL | 320 | 10 | 3.18270 | −15.83010 | −1.65144 | −31.15686 | — | — | 6.92547 |
| Q37 default | 320 | 10 | 3.09031 | −15.16308 | −1.66767 | −31.03928 | −26.30911 | 0.41544 | 7.93393 |
| Q37 axial | 320 | 10 | 2.06520 | +1.21718 | ~0 | +2.16210 | +4.08788 | 0.83738 | 2.15254 |
| Q37 default | 1280 | 1 | 0.12056 | −0.17268 | −0.02330 | −0.49826 | −0.32942 | 0.01574 | 0.17770 |
| Q37 axial | 1280 | 1 | 0.18814 | +0.05550 | ~0 | +0.01149 | +0.12831 | 0.01787 | 0.14007 |

Q37 default 320 10sol K decreases 8.8260408366e17 J while I increases by
the same amount; Q37 axial gains 1.3713779811e17 J K and loses equivalent
internal energy in the no-source test. Mass, total energy and pool residual
are all at ≤1e−15 and water-tracer inventory residual ≤9e−15.
The axial conservative variant corrects absolute axial J conservation but
does NOT meet wind lifetime or entropy constraints. It already exceeds
wind J-error 1% at 10 sols and wind RMS 0.5 m/s earlier. Even at 1280,
the no-source available energy increases and velocity RMS worsens relative
to default while pressure error improves. Both default and axial are
research-only; neither should drive the canonical atmospheric progression.
At 320/10sol CPU time (single-thread process, not browser) Q35 13.85s,
Q37 default incl tracer 21.90s, axial incl tracer 21.58s.
Cross-run wall-time/performance extrapolation is not claimed.

The pre-reset 30sol 320 baselines and partial long runs are preserved
separately, with their provenance and truncated horizon. Reproduction
launch commands for other cases:
`python controls.py q35 3 3`,
`python thermo_acoustic.py 3`,
`python thermo_long.py 2 30 rest`,
`python thermo_long.py 2 30 forced`,
`python drift.py 2 20 unsplit`,
`python drift.py 2 20 unlimited`,
`python drift.py 2 20 half_dt`, `python lowmach.py .25`, `python torque.py`.

Reproduced torque attribution and acoustic analyses are also supplied.
At 1280 cells and phase 6.883 (one period + 0.6 rad), default density
relative L1=0.16235%, velocity=0.50451%; axial density=0.47665%,
velocity=1.22355%. Axial remains within the 10% acoustic gate but worsens
both errors by factors 2.94 and 2.43 respectively. At phase 0.6, default
density/velocity=0.02880%/0.08530%, axial=0.08020%/0.22520%.
All maintain mass/energy relative errors ≤7e−16; the numerical wind/entropy
failure is independent of those ledgers.
