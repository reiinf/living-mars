# Independent review: one-layer active Q43 horizontal + finite ground/ice columns

I inspected the actual `../coupled/model.py`, `radiation.mjs`, `candidate.py` and their dependencies Q41 horizontal/column, Q39 vertical and Q13 LW. Independently reran `candidate.case` with Q41 and Q43 active `run` (not writing the agent archive), plus a different mixed deposit/sublimation source oracle and direct pressure controls.

**Material / energy / J:** exchange removes suspended ice proportional to finite ice stock and carries its mixture momentum, sensible + relative kinetic + reference energy. Deposited vapor similarly carries donor mixture momentum and sensible, latent, reference and relative kinetic energy. Sublimated vapor adds no relative horizontal momentum (launch at rest); its enthalpy/energy is withdrawn from the finite solid reservoir, not added by a second latent source. Phase projection modifies vapor alone at fixed mixture E/momentum/W. Atmospheric absolute axial J uses Q41 density; each local supported reservoir adds ΩR²cos²φ F plus deposited relative impulse. This closes local total J if solid is assumed rigid, external support does not resolve rotation and no drag/radiation torque. The thermal+relative KE ledger is in co-rotating frame, not full inertial energy. Coupling does not imply ice actually falls from a particular altitude; gravitational energy and vertical structure absent, no real precipitation claim.

Held-out one-step case: 80 cells; dry mass 636/g; W=.01+.004x kg/m²; T=198+2y K; relative velocity 17(ẑ×xyz); ground F=.08+.015z, Ts=198+15x K, Td=200 K; dt120 s, capacities 4e4/2e5, k3e−7, λ1e−5. 36 cells net depositing vapor, 44 sublimating. Maximum local dry closure 2.85e−14 kg/m², air+ground water closure 2.66e−14 kg/m², energy exchange closure 3.73e−9 J/m². Relative delivered axial impulse versus recomputed from actual atmospheric momentum difference: 6.32e−7 N·m·s/m² absolute (difference subtraction of large momentum); local combined absolute J closure 3.06e−5 N·m·s/m², at approximately 1e−16 of background scale. Independent J expression used R(ẑ×xyz)·σu+ΩR²(1−z²)(σ+F)+surface impulse.

**Radiative closure:** default exact Q39 spectral model creates engine per cell with dry-pressure input from current state *after horizontal half step*. Sensible and deep conduction are equal/opposite in same v vector; v[0],v[1],v[2] updated once each in ground, atmosphere, deep. External boundary is incident−reflected−OLR. Q13 domain flags on spectral LW reject rather than silently accept clamped pressure/temperature in Python. Direct batched test at identical T=(200,190,200) K, t100, Ls90, lat/lon0:
- pressure 636 Pa: OLR 88.12323769185349 W/m², no clamp;
- 1272 Pa: 87.55098093995221 W/m², no clamp;
- 1 Pa: pClamped true;
- 100000 Pa: pClamped true.
Flux residual max1.14e−13 W/m²; actual dry 1 Pa coupled run failed closed with `radiation outside tabulated domain`. Dry spectrum neglects water/cloud opacity; equivalent SW is not a physically complete moist radiation scheme. Grey mode has no spectral table, so its lack of flag is NOT evidence of independent table validity. Optional SW Q15, if enabled, has distinct near-horizon validation concerns. I flagged to implementing agent that Q39 enum fallthrough would silently interpret arbitrary `lw`/ `sw` strings as grey/equivalent; this should be guarded or documented. Defaults are correctly explicit by Q39.

**Matched coupled rerun:** 80 cells, 7200s, source step120s, same finite source/forcing/initial state, only horizontal operator changes. Actual archive reproduced printed metrics exactly:
| | Q41 | Q43 |
|---|---:|---:|
| water spatial variance ratio final/initial | 0.8893508524921492 | 1.143392242142074 |
| peak global area-mean dry residual kg/m² | 2.842e−14 | 2.842e−14 |
| peak global area-mean water residual kg/m² | 1.388e−17 | 1.388e−17 |
| peak energy residual J/m² | 1.397e−8 | 1.528e−8 |
| normalized absolute J residual | 1.561e−16 | 3.122e−16 |
| final dry pressure range Pa | 622.863–645.971 | 622.866–645.974 |
| spectral clamps | 0 | 0 |

Variance greater than one is NOT automatically superior advection or proof of a smooth-field accuracy gain: spatially varying radiative/source exchange genuinely changes the field. This is a matched coupling sensitivity, not a heldout Mars observable. Actual max differences from candidate archive: atmospheric W 0.002776839 kg/m², surface F 9.41619e−5 kg/m², T0.0070776 K. Default source is first-order splitting; no second-order global guarantee. No universal entropy proof (independent Q43 constant mixture counterexample still holds). No change to canonical IX is justified by this stand alone.

Reproduce matched run without modifying persisted archive by importing `candidate.case`, looping `case(horiz.run)`, `case(active.run)`. The held-out local and radiation inputs above specify all controls; use `exchange`, `inventory`, `Radiation`, and `run` directly. No external forcing beyond finite radiation in joined run, no real precipitation geometry.

Reviewed exact SHA-256 `model.py d7405b776ca806381d9fda3734b80edd59cf232944eb733221c36ca302a076f6`, `radiation.mjs 44634ce2b7f0aa554b0bb185d9d721b053586d0b6a24992a44e5e223d5c21bcd`, `candidate.py 41342baa75a7628171d6813c839e8318f6522728787cb63e0fc532a34a23378e`, `candidate.json 94b000b5f4af57e4ec287994775f374daad71f14d7499411f37f8438000371b2`.
