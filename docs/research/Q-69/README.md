# Q69 — exact dynamic reactivation after finite prescribed liquid releases

**GO** conditional resolved runoff algorithm with finite local donor and exact dynamic pruning. **NO-GO** actual Martian melt/rain/source rate, regional water distribution, phase enthalpy/evaporation, mobile performance, or live IX. Q52's exact closed maximum-head certificate is not valid if new liquid enters above the initially wet head. Q69 tests its required extension on actual Q52/Q58 MESA terrain, preserving the existing paired cardinal-face friction operator and float64 timing.

## Finite source and energy

Each donor is an isolated **pre-existing liquid** tank with finite volume U, area A_d, bed z_d relative to the same raster datum, connected only to one named cell at scheduled event times. Nothing has melted, condensed or been created; there is no precipitation, external atmosphere reservoir, inferred humidity or actual source placement. Requested releases are prescribed numerical pulses, not measured flux or a continuous melt law. If well-defined future melt from phase inventory supplies liquid, its own mass and thermal/latent ledger must be coupled separately; this experiment does not solve phase energy.

Donor head H_d=z_d+U/A_d and receiving free head H_r=z_r+V/A_r. A pulse requests x_req; admissible debit x=min(x_req,U,max(0,(H_d−max(z_d,z_r)) A_d),max(0,(H_d−H_r)/(1/A_d+1/A_r))). Thus no injection if insufficient head/overtopping or zero donor, no reversed post-transfer head. Same common endpoint ULP rounded-down transfer as Q58; actual debit determines credit, paired last-bit roundoff explicitly audited. The receiving cell may be above the old global wet maximum; no teleport beyond this explicit source location. Subsequent discharge occurs only through actual eligible cardinal faces.

Finite combined liquid ledger ΣV_i+ΣU_d. Hydrostatic potential E/(ρg)=Σ(z_i V_i+V_i²/(2A_i))+Σ(z_d U_d+U_d²/(2A_d)). At injection, compute actual donor decrease (z_d+U/A_d)x−x²/(2A_d) and actual receiving increase (z_r+V/A_r)y+y²/(2A_r), y actual credited volume. Their difference is release dissipation; no pump work or kinetic/thermal energy conversion modeled. The Q58 face dissipative ledger then adds D x−x²(1/A_s+1/A_r)/2 per face. The sum of both potentials + both dissipations closes. Source energy is gravitational only; no latent, thermal, PVT or chemical claim. Tank bed may be below receiver, but actual water head must exceed it. Tank remains isolated between pulses; no gas or mass from outside replenishes it. Immobile mode rejects any requested liquid release.

## Dynamic exact certificate

In a closed source-free interval, each Q58 paired backward-Euler face transfer cannot raise the receiver above the pre-transfer donor head; unreached dry bed above the initial wet head cannot receive liquid. Define H_max=max(z+V/A) over current positive liquid cells only (−∞ if dry). Initial pruning removes faces whose higher bed exceeds H_max+1e−8m; numerical margin mirrors Q52. Once an **actual** finite release has been accepted, recompute maximum wet head, not tank's disconnected head and not nominal requested volume. If H_max exceeds historical bound, rebuild sorted original four-color face lists from full valid geometry. Older bound retained if lowered (extra faces do no harm); no in-interval source bypass. Every output boundary checks the certificate. No source event is silently skipped: exact scheduled floating timestamps and record boundaries split the timestep; pulses at same time process in input order before row, final-time pulse has no later flow; no artificial relaxation or adaptive timing. Fixed step .46875s and same parity history for full/dynamic/static controls. Compare **full unpruned** Q58 kernel and dynamic, plus unsafe static-only pruning as negative control, and closed/no-source exact Q52 archive replay. Both actual full/dynamic final fields, events and donor stocks bitwise identical. Static-only pruning is deliberately invalid once high source is activated.

The native solver imports actual Q58 compiled kernel (generated temporary library) and Q48/Q52 grid and geometry, not an imitation. Native code unchanged. No whole-basin averaging, no global flow shortcut. Existing one-hour resolution remains numerical, not true wave travel, and Q52 fine step convergence error unchanged. Full-vs-pruned timing measures conditional code on same cloud host, not browser/phone; face visits are a deterministic computational proxy, not equal per-face cost.

## Real terrain tests

Exact Q52 pinned NPZ source bytes verified; no new terrain download. Actual Valles 179×89 and Hellas 55×48 cropped MESA-derived cells, original large 1.01-capacity experiment water stocks 23.762 and 3.918 million m³, not IX water distributions. Select median row-major cell among interior cells outside original basin, initially dry, bed 5–15m above initial max wet head, with at least one lower cardinal neighbor. Thus actual bed and route, deliberately hypothetical source placement. Valles cell5776, row64 col80, bed33.905914m relative to crop minimum, area5030.384926m²; Hellas cell300,row6 col12, bed19.663971m, area3813.712313m² (exact area/indices in results.json). Tank bed=receiving bed+2m; area400m², initial 600m³ liquid, initial head bed+1.5m. Pulse requests100,250,0,500m³ at900,1500,2400,3300s; actual 100,250,0,250, final 0m³ tank. Source does not scale into entire basin or imply spatial rainfall. Events explicitly record debit/credit/head/dissipation/remaining stock.

| Site | Initial/full faces | After sources | Full seconds | Dynamic seconds | Visits saved | Static incorrect L1 m³ |
|---|---:|---:|---:|---:|---:|---:|
| hellas | 569/5177 | 2498 | 8.706 | 7.945 | 61.160% | 872.579456 |
| valles | 765/31594 | 1016 | 12.114 | 9.733 | 96.983% | 1133.640028 |

Valles first pulse activates 251 faces (765→1016); Hellas 1899 (569→2468), then 30 more (→2498). Static-pruned negative control leaves all 600m³ isolated at injection cell, rather than actual transport.

| Site | Dynamic source cell final m³ | New wet cells vs closed | Outside initial basin m³ | Max combined stock residual m³ | Max combined PE residual J | Donor PE released J | Deposition PE J |
|---|---:|---:|---:|---:|---:|---:|---:|
| hellas | 163.710272 | 9 | 735.886765 | 9.31e-10 | 1.38e-05 | 4.98935e+07 | 4.38652e+07 |
| valles | 33.179986 | 11 | 4348.426883 | 3.73e-09 | 0.000221 | 8.15961e+07 | 7.55275e+07 |

Native full/dynamic final fields identical, and no-source rerun reproduces Q52 fine reference bitwise. New positive cells are numerical finite-volume wet cells, not measured water footprints. Field difference is not a tagged source tracer; existing reservoir transport may change. Hellas external stock may reach closed crop edge; no downstream route inferred. Total donor+grid liquid preserved. Full native speedups modest (Valles1.245×, Hellas1.096×), saving many face visits does not guarantee same wall acceleration.

## Verification and reproduction

3639 own assertions, 400 independent gravity-source cap/energy checks (max cap discrepancy1.13e−13m³, paired mass3.55e−15m³, source PE1.75e−10 in normalized m⁴), 35 randomized 3×4 heterogeneous-area routed grids with nonaligned/simultaneous event times, full/dynamic bitwise, plus dry/perched/reverse-head/finite-stock/final-time source and invalid guards (including malformed direct donor helper inputs and callback mutation). Perched counterexample initial [1,0,0,0] on beds [0,10,5,4] activates real 5→4 neighbor after source; no passage through 10m ridge or remote low basin. Max synthetic full/dynamic stock residual3.55e−15m³, combined PE5.27e−11J. Sources scheduled, actual kernel not replaced.

```sh
cd docs/research/Q-69
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python run.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python verify.py
```

run.py performs actual full/dynamic/static/no-source comparisons and outputs compressed exact float64 final checkpoints; source/terrain and initial fields pinned in Q52 archives, not duplicated. Same-user live GitHub Pages/IX deliberately unchanged; research entry run.py/verify.py executed, no browser/production deployment or physical melt mechanism verified.
