# Q-166 — Q160 exact batch on actual Q156 large-radius coupled stages

Research only, unchanged physical solver. No IX, phone/browser claim, optical source calibration, interpolated table, or new accepted physical time.

The actual Q156 finite-Re/Kn/Ma Q155 drag, frozen phase and full Q145/Q150 coupled operations are unchanged. Q156 originally retargeted only the optical column guard to mathematical Q144 sphere radius ≤100µm independently of Q155's finite-Re drag domain; post-fall/pre-radiation and end precision/domain guards remain intact. Q166 uses Q160 original-Mie exact batching (same 37-group quadrature, no approximate T/r lookup or rounding) and original Q156 ordered parallel column calculation. Canonical Q144 compiled IY11/Clapp caches pinned to the original source hashes; no source tables redistributed. Q144 remains conditional compilation, not a fully direct spectral laboratory model.

Implementation: Q156 newflux was compiled into a copied globals dictionary, so patching Q144 module properties alone would silently leave actual optical calculation unchanged. Scope explicitly retargets both Q144 property references and restores after execution. Original Q156 map computes independent rows, then sequentially applies all heat/ledger updates in original column-index order; 1, 2, 3, 4 workers tested, no parallel floating reductions or changed accumulation. BLAS thread count 1. Native library and Q160 fixed wavelength grid initialized before threads. Cold exact-coordinate LRU cache reset each repetition; optional immutable 16-entry radius/refine-key solar grid cache never rounds radii and is tested separately, with actual hits/misses recorded. Q160 fixed native LW quadrature is shared. Scope restores original Q156 functions and guard callbacks.

## Actual data and complete field comparison

Primary benchmark: Q156 heldslowresume-last (absolute endpoint 24200s, 320 cells, 102 cloudy cells, 189 active layers, pre-radiation maximum 97.72168174575µm, endpoint 98.60549µm). This is not the former Q160 35µm-limited stage. Real full coupled step (vertical mixing, finite drag/fall, radiative source, ground exchange, horizontal dynamics, phase kinetics and finite nuclei). Original Q156 direct 3-worker path vs Q160 exact batch with 1/2/3/4 workers. Every mode checked against original stored fields **and omitted original deterministic Q156 field SHA**, and directly compared native arrays against reference. Source and archive hashes retained, no reinitialized climate. Benchmark has three rotated cold CPU/wall repetitions (shared host, no controlled device performance).

Independent late heldfastresume-last (max pre-rad ~91.62µm, 35 cloudy cells/68 active layers): exact direct Q156 reference, chosen batching with and without exact radius-grid cache, three paired timing repetitions. Another independent heldslowresume-step0 stage (43 cloudy cells/81 active layers, max ~62.88µm) checks same selected execution path against full original stored and omitted fields. The actual heldfast next-stage rejection at 130.465µm checked without changing any input state; no fabricated continuation. Native full-field hashes and actual archived inputs/output included in compact NPZ (never publication of original optical source tables).

## Measurement method

Process CPU includes all threads; wall elapsed includes original source-stage and other actual coupled work; sampling thread records process RSS at ~20ms intervals during each complete actual stage. Record cumulative process maxRSS (Linux KiB) separately; sampled peak includes interpreter/library/allocator caches and retained reference output, not isolated worker heap or continuous max. Estimates from actual archived post-fall radius/temperature and unchanged grid/RI: per-row wavelength count, native recurrence N/K and simultaneous original D/A/B storage, fixed quadrature arrays, bounded optional grid entries. These are dimensional raw-array estimates, not measured allocation overhead, not mobile/browser memory.

No promise that warming exact property cache helps a developing cloud; actual coordinates often change per layer and step. No source cache string-hash or radius rounding used. If grid reuse misses, choose no lookup instead of pretending speedup.

## Final measured results — distinguish paired ratios from pooled medians

Primary 102-cloud/189-layer actual stage, 3 paired repeats each:

| Execution | process CPU median s | wall median s | pooled CPU ratio | pooled wall ratio | median within-rotation CPU ratio | median within-rotation wall ratio |
|---|---:|---:|---:|---:|---:|---:|
| Original direct 3 | 41.809 | 17.855 | 1 | 1 | 1 | 1 |
| Q160 batch 1 | 36.897 | 41.457 | .88250 | 2.32191 | .84684 | 1.96642 |
| Q160 batch 2 | 38.424 | 21.795 | .91903 | 1.22070 | .89472 | 1.14337 |
| Q160 batch 3 | 40.636 | 24.202 | .97193 | 1.35549 | .90332 | 1.11575 |
| Q160 batch 4 | 40.040 | 20.916 | .95768 | 1.17148 | .97487 | .78347 |

Actual paired wall times (rotations 1/2/3): original direct3 30.836/17.855/17.050; batch1 41.457/41.781/33.528; batch2 29.393/21.795/19.495; batch3 34.405/24.202/14.691; batch4 20.916/25.558/13.358s. Batch4 per-rotation wall ratios .6783/1.4314/.7835 (median .7835); pooled medians rank oppositely because host load varied. Third comparable rotation 13.358 vs17.050s (21.65% lower wall); first rotation also faster, second slower. **Conditional evidence only**, not a robust general wall throughput gain/default replacement. Original direct3 had fastest pooled wall median; batch1 lowest process CPU but high wall. Batch4 highest observed batch wall potential (best pooled batch wall and best within-round ratio), 4.23% lower pooled CPU vs original, with one rotation still much slower than original. At same thread count batch3 pooled wall worsens and CPU modestly decreases. Preserve original direct3 as default unless host-specific repeated timing supports batch4; offer batch4 as tested alternative only when 4 actual CPU resources available and measurements justify. Report negative for unconditional wall acceleration. No claim more threads universally better.

All 15 timed actual stages plus grid/holdout replay **121 complete state/ledger/diagnostic fields exact** to original stored or omitted archive field hashes; both candidate and original outputs bitwise equal within each comparison. No changes to number/ice, ground/dynamics, full time step or radius domain.

Grid cache actual: all **189** distinct optical radii in primary, 189 misses and 0 hits on cache-enabled actual stage; original 128-item exact full-property cache misses 189, 0 hits. Late heldfast actual 68 distinct radii, 68 misses/0 hits each of three grid-enabled repeats. Exact cache (16 entries, no rounding) introduces additional storage but no real reuse here. At late heldfast chosen 4-worker batch plain median CPU30.057 / wall9.312s; grid CPU28.897 / wall9.121s (ratios .9614/.9796), no hit-based savings, small variation not attributed to cache. Original direct3 single heldfast wall12.091s CPU30.621 (one run only). Grid **NO-GO** for these real moving stages; retaining source arrays without hits does not justify cache. Unchanged fixed LW quadrature reuse still useful.

Actual additional heldslowresume-step0: 43 cloudy columns, 81 active layers, pre-radiation r62.875µm, endpoint64.331µm, selected batch4 exact complete prior field hashes; CPU12.312/wall4.643s in single replay, not paired speed claim. Late heldfast next actual original failure reproduced exactly, atomic inputs unchanged: Q156 independent Q144 guard at cell193 layer1, r=130.465089307µm, T197.828287312K, no extrapolation.

## Scratch and process memory

Primary maximum 10,330 spectral nodes/row, SW max6,446. Original native C++ recurrence dimensions N≤6215, K≤8837 on reconstructed actual optical coordinates; largest simultaneous original D+A+B arrays 340,320 B per active row, hence ≤1,361,280 B corresponding native-array dimension sum for four simultaneously active rows (not total scratch, includes neither allocator overhead nor NumPy/RI/flux arrays). Q160 fixed cached native LW grid raw93,216 B. Exact solar radius grid cache max16 entries, observed maximum per-grid raw103,136 B; domain≤100µm/refine1 dimensional cap1,686,528 B, not an RSS claim. No source raw table redistribution.

Sampled process-RSS median peaks original direct3 266,285,056 B; batch1 265,814,016 B, batch2 266,268,672 B, batch3 265,084,928 B, batch4 265,261,056 B. Initial process and retained prior/reference arrays vary; no significant isolated RSS benefit claimed. Timing checkpoints in results include sampled peak, initial/final RSS and cumulative process maxRSS (Linux KiB), which is whole imported process high-water, not device/per-thread memory. No browser/phone benchmark. Grid extra raw allocation bound remains measurable even when RSS allocator reuse obscures a small incremental peak.

## Reproduction and QA

Canonical Q144 cache restored/pinned locally; if missing follow exact acquisition and prepare procedure in Q144 README, no substitute source. Runtime host shared; full repeated Q156 large stages take significant CPU:
```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python run.py
python verify.py --replay
```

All files <800k, total <3MB. Independent QA checks full native output archive against original deterministic stored and omitted fields, independent whole-sphere dry/water/energy/axial/nucleus balances, shared finite phase and TOA, unchanged Q155/optical guards, actual same-coordinate cache accounting, adjacent float exact radius keys and immutable grid arrays. Independent selected late-stage replay and next-step guard reproduce original without extrapolation.

**GO:** exact batched and ordered 1–4 thread execution on tested Q156 stages; batch4 possible host-conditional wall benefit while batch1 saves process CPU at slower wall. **NO-GO:** guaranteed throughput gain, grid caching with zero hits, unsupported T/r/drag extrapolation, approximated lookup or full weather/phone/UI performance claims. No live IX adoption.

Final independent verifier **596,965 checks passed**, including selected 102-cloud full step independent fresh replay and original next-step failure replay. Three actual stage archives, 338 radiative active layers across them. Maximum independently computed global dry/water/energy/axial residual4.927e−17, nucleus residual2.204e−18, whole radiative TOA balance1.456e−13 W/m², independent SW/LW residual1.137e−13/7.276e−14 W/m²; all original accepted-state fields exact; no phase/species changes by radiation. No extrapolation guard relaxed. Package 9 files, ~1.5MB, largest <480KB.
