# Q-203 — active CO₂ seasonal cycle, Ls50–60
**Research-only.** Continue exact Q195 standalone checkpoint `continue-sol22.npz` SHA256 `fc40e1db88038dbc5394c5cec291149f7ce618e239e4b12bfb3efd1939391482`, t13063073.739668123s, global step11039, last completed Ls50.17773576760999. Same actual Q159 conditional finite-phase/settling/contact/radiation path and exact Q165 cache, max1200s min60s unchanged. No reset, forced frost, additional gas or heat. Plan 23 full SOL from this checkpoint with first 5° bin complete at SOL11 and second at SOL22 if accepted; bounded exact checkpoint if runtime requires earlier exit. Every SOL durable, strict physical gates, no IX change.
## Independent diagnostics
- Full accepted steps: independently reconstruct hydrostatic C/NC/thermal books, cumulative external energy, atmospheric loading and ground phase/settling partition; replay uncached first/every48th/last actual step per SOL, and any newly exposed southern band, new cloud onset or peak. Verify all conditional fast equilibrium and inherited heat transitions, finite negative controls.
- `settling.py`: independently recover actual max ground snowfall, upper→lower transport, positive/negative direct surface change and first footprint transition. Reconstruct donor solid sensible/latent energy with gravitational potential, receiver/donor E transfer and full entropy/mass. Atmospheric exact latent sensible partition is internal; reported surface dm*L scale only, no additional external heat. Gas-only optical radiation, not cloud optical feedback. Q117 assumed 32µm and conditional drag; finite-rate phase rates remain unvalidated.
- `caps.py`: continue exact state/time/step/hashes from Q165 through Q203, independently weighted total N/S, raw extrema/transition pairs and actual sampled minimum ground stock. This is a finite observation-window lower envelope, not perennial ice mass or material identity. Single ground reservoir M per band, no seasonal/permanent material labels or ice tracer; no annual cycle/perennial claim. Representable zero remains numerical stock. 
- Same-Ls comparisons: Q105 old vs conditional corrected global pressure, raw year2 local Viking VL1/VL2 BB positive pressure and flag15≤.001, complete 5° bins (all Q105 end macro indices present), ≥3 samples, native mbar separately from modeled global Pa; relative trends normalized to each own base 0–5 and first complete 50–55 bin. No fitting or local/global absolute equivalence; unrelated-season cap/enrichment observations not residuals.
## Reproduce
```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B controls.py
python -B continue.py 23
python -B compact.py
python -B observations.py
python -B audit.py
python -B settling.py
python -B caps.py
python -B pressure.py
python -B summarize.py
```
If shortened target, use actual SOL count. Do not ignore a strict physical failure; preserve accepted prefix rather than restarting or overriding. Final archive lossless split groups, final standalone exact continuation. Per-file <800k, source hashes and package manifest.

## Result — completed 23 SOL, both complete Ls bins
Exact endpoint t15104904.351668123s, global step12763 (+1724), last completed macro Ls60.51437215448368, active forcing idx639 Ls60.733308174910064 with 14655.473659451476s remaining. Standalone `continue-sol23.npz` SHA256 `cf727c6e3c84181b351fcf80240497f457b3c5e5a35d317023cae731fe3468be`. No rejected trial. All 23 SOL archives losslessly compacted into 7 files, final standalone (maximum 604397B). Final total carbon, inert and energy ledger residuals [+2.9274e-12 kg/m²,+1.0214e-13 kg/m²,−2.7008e-8 J/m²].

| SOL | last completed Ls | global pressure Pa | northern ground ice 10^15kg | southern ground ice 10^15kg |
|---:|---:|---:|---:|---:|
|0|50.177736|693.3521183|.915371767|1.291850979|
|10|54.589118|698.4212693|.446254099|1.563707089|
|11|55.029093|698.8397335|.397307786|1.596369234|
|13|56.128205|699.6440377|.297371511|1.665006720|
|14|56.567535|699.3402213|.271708541|1.702492438|
|22|60.076405|694.4138887|.165229434|2.000675448|
|23|60.514372|693.7817036|.151482158|2.039023654|

**Actual frost footprint transitions alongside global pressure turnover.** First new −55° southern frost at SOL10 endpoint74, global step11788, active forcing Ls54.8091296897, t13950795.039301358s, ground stock 0→0.006910729459kg/m². Exact raw replay shows first half snow deposit +1.79760e−8 and direct sublimation −1.79760e−8kg/m² cancel; second half snow +5.49106e−9 and direct deposition +.006910723968kg/m² create final stock. Thus new endpoint frost is predominantly direct deposition, not snowfall. Final band 14.6209808kg/m². On SOL14 endpoint23 (global step12036, t14244751.911668124s, active forcing Ls56.347891613), +75° ground stock .151860633947→0. Two direct sublimation half-steps −.008044703929 and −.143815930018kg/m² exhaust it; snow negligible ~1.96e−49 and 6.27e−50. `pressure.py` independently finds maximum 699.789928122925Pa on **the same accepted endpoint** (before699.784465015; after699.782650235). This pressure coincidence is not proof of sole causality; after disappearance southern accumulation exceeds remaining northern release, pressure declines to693.781703588Pa. 1749 independent pressure checks, max ground exchange pressure residual3.96022e−13Pa; raw peak triple, no intrastep maximum claim.

**Finite persistence and mass/energy:** 11022 accepted endpoints, 34106 cap continuity/stock checks, six raw footprint transitions in full historical chain (two Q203). Only +85° positive at every sampled endpoint; initial854.7359021, maximum908.0222484, final minimum138.1300997kg/m². +75° starts717.4595292 in Q165, starts145.2605212 in Q203, now zero. Area-weighted positive lower envelope 1.51482157660539e14kg north, zero south. This is a finite minimum stock, not an annual/perennial ice mass or identity; no separate permanent material reservoir. Final atmospheric ice6.5338538666e10kg; ground snow+.234063965884kg/m², upper fall+.000409303567kg/m², direct surface−.349855151616kg/m², so net ground stock decreases−.115791185732kg/m²; atmospheric solid still loads pressure. Upper/lower signed phase −.04380438485 /+.27797685232kg/m². SW193.5612775/LW193.3725918 MJ/m² makes actual external net+.1886856333MJ/m²; signed internal sensible−1.2859408816MJ/m². Selected exact atmospheric sensible/latent/potential balances and conditional settling rate, not independently calibrated. Six distinct selected replays, 4995 checks; max ground snow step .000184403443kg/m² at SOL22/64, external net−701.362J/m²; max upper fall .000002894313kg/m² at SOL11/64 with exact packet/recipient energy. No cloud optical feedback, conditional equilibrium and assumed particle properties only.

### New independent same-Ls comparisons — opposite bin direction
| Ls | macros | corrected global median Pa | old Q105 global median Pa | VL1 local mbar (#) | VL2 local mbar (#) |
|---|---:|---:|---:|---:|---:|
|50–55|22|695.769815990|696.008785532|8.330 (11)|9.048 (11)|
|55–60|23|698.255436520|698.570343356|8.306 (11)|9.036 (11)|
Relative corrected +.3572475%, old +.3680353%; Viking local VL1 −.2881152%, VL2 −.1326260%. Both local series decline while model whole-bin median increases, despite actual later model turnover. This is an unresolved sign discrepancy, not an interchangeable local/global validation or proof corrected model is accurate. Twelve complete bins 0–60 preserved, no calibration; compare physical observation geometry/site pressure before fitting or any live transfer. IX remains unchanged — research NO-GO for validated weather/atmospheric prediction.

**Independent full audit:** 75006 checks including 69 uncached actual sampled steps, 2484 packet comparisons, 1980 independent certificate proofs, 104 observation checks; 16 exact cache controls (2.095× sample speedup) and strict negative controls unchanged. Minimum transport/phase/contact entropy .000185943759/8.38190317e−9/0; maximum post-stability contrast defect3.18859318e−14. One actual extended phase event, no inherited heat/phase repairs this interval. Accepted airborne peak6.9403658248e10kg at SOL23 local step60, global starting12748, t15088361.082969496s, active forcing Ls60.733308, layer masses lower6.7589319946e10/upper1.8143383015e9kg; maximum local .0160493295kg/m² at band1 (−75°). Raw peak step replay; not a measured cloud maximum. All 23 SOLs independently replayed and exact checkpoint verified. Combined 115856 independent numerical/stock/settling/pressure checks across the four audits (overlap in checked quantities; do not equate to observations).
