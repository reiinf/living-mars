# Q-97 — actual three-hour rotating solar source/transport

**GO bounded finite simulation research; NO-GO weather forecasting/IX.** Reuse the exact Q91 Q89 spectral dry CO₂ radiation, Q77 finite surface source and Q79 local gas-safe terrain transport, no new mass, heat, atmosphere, calibration or runtime changes. Actual 320 MOLA/GRS effective cells, Q59 initial dry mass 4.60903211674461e17 kg, ground accessible-water test stock 3.6822062569911125e14 kg (wfrac=.1), initially dry atmosphere at rest, cold air 210 K and ground 265.67475 K. Not current Mars climate! Dry pressure proxy 5.5–19.8 kPa, Q89 dry spectral table valid within its own pressure-temperature domain, no real wet/dust/cloud opacity, vertical radiative structure or calibrated SW. Day300 solar/orbit rotates from actual Q11, 3h =0.121655 Martian sol, not quarter-sol or daily weather. RSHSR R(h/2) S(h/2) H(h) S(h/2) R(h/2) retains exact midpoint solar forcing and Q91 actual finite forward operations; no formal 2nd order splitting, source and horizontal phase changes not smooth.

All actual suboperator states independently audited using longdouble mass, water, energy (including ground potential and actual TOA) and angular momentum (including wall reaction). Horizontal separate local frozen S_A only where valid, cloud branch global skip, separate valid local S_p; no global moist/coupled entropy claim. Finite ground source settles condensate first then evaporates at most available surface stock, before sensible/deep heat exchange. Cumulative repeated transfer is not independent external supply. Water minima include initial dry atmosphere (zero), first cloud is labeled with first macro midpoint observed in accepted suboperator, not exact onset time. Evap/pre-stock ratio only descriptive where pre-stock positive; archived sample independently checks actual available pre+settled. Solar counts first/last sampled and transitions, not continuous horizon events. No imposed rain, ponds or liquid phase. Full event tapes are regenerable, not archived.

## Reproduction

```bash
cd docs/research/Q-97
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B model.py <completed case IDs in results.json>
python -B verify.py
```

Q91 case12/15/09 are exact one-hour prefix controls, checked summary and TOA bitwise where matching three-hour case completed. Actual full per-case final raw fields (water/phase/thermal/momentum/ground/wall plus cumulative source/rad arrays and solar/cloud geometry) in deterministic lossless NPZ≤800k, hash/shape recorded. Representative final macrostep all five suboperators with exact endpoints, common face mass/species/E/J, phase and gates. Independent verifier rechecks archive hashes, source net, solar geometry, final longdouble budget, local source/rad/H and finite sample donor. All full events checked online; not a calibrated forecast or proof of local cloud accuracy.
## Actual matched 3-hour results

| cold spectral RSHSR | h300s (36 macrosteps) | h150s (72 macrosteps) |
|--|--:|--:|
| atmospheric vapor kg |1.168217579e13|1.167717553e13|
| atmospheric ice kg |1.773196566e13|1.760872698e13|
| surface water remaining kg |3.388064842e14|3.389347232e14|
| cumulative evaporation kg |3.050020552e13|3.036788360e13|
| cumulative ice settling kg |1.086064065e12|1.081981092e12|
| RMS wind m/s |.101769435|.101345743|
| surface extrema K |219.699–260.883|219.771–260.891|
| net TOA J |−1.168785706e20|−1.168259485e20|
| CPU seconds (Q91 full evolution) |414.143|576.006|
| high-positive / low edge-stages |5093 / 29467|5215 / 29345|

h halving changes vapor −.0428%, ice −.695%, RMS wind −.416%, net outgoing TOA magnitude −.0450%. Area weighted RMS finite endpoint differences air T .0011895 K, surface .0555722 K, W .00119214 kg/m², V .000092178, I .00117536, vector wind .00046157 m/s; these are finite resolution differences, not errors against a known climate. CPU per macro11.504/8.000s, total H stages72 each (acoustic step already splits coarse), normalized per-H stage5.752/8.000s includes S/R/H; not a mobile benchmark. No 3h alternate RSH or warm completed: case2 interrupted before result, case3 not started, explicitly listed in results.json. Both actual matched 1h prefix Q91 exact summary and TOA. 

At coarse 1h cloud271, 2h281, 3h290 of320; 3h both 290 ever-cloud cells. Actual coarse/fine max cloud .472399/.468941 kg/m². Both 283 initially wet ground cells, 271 remaining wet, 12 completely exhausted initially wet cells; finite source uses no replenishment beyond own ice settling. No liquid or deposition in either run. Fine air pressure5.543–19.842kPa and temperature210.015–210.712K, not temperate climate. At 3h sunlit vs dark area mean ground243.133/223.386K (fine), coarse243.166/223.248. Coarse sample dawn/dusk35 each, always day/night125 each; fine36/36,124/124 due additional temporal sampling near endpoint, not different orbit. Always-day coarse/fine group mean ground247.359/247.502K and cloud ice1.28868e13/1.27256e13; always-night222.742/222.815K and2.66714e12/2.62694e12. Groups differ in membership; not same-cell comparison. More daytime evaporation is conditional on initially warmer ground, not proof of actual cloud formation without moisture opacity/future thermal feedback.

Total 540 suboperators independently checked, 144 H stages, frozen entropy 12 checked/132 mixed skip, 46080 separate phase audits valid/0 negative within numerical tolerance, high10308/low58812 edge-stages; no gate violations or forbidden corrections. Independent all-event longdouble global max6.847e−17 relative; local source book3.496e−13 at evolving wall/J local scale, radiation9.864e−17, integrated H3.876e−16/wall2.199e−16. Source ground mass residual8.785e−16 kg/m²; cumulative net source agreement and independently sampled available stock excess0. Static final archive global≤5.744e−17, source net8.882e−16 kg/m², SW reconstructed error4.846e−9 J/m², both 1h prefixes exact. Root separate actual heldout cold .06, 2111s/173s nondivisible, 65 suboperators, independent global3.184e−17, high3622/low2618, S_A5 checked/8 skipped, phase4160; vapor1.02421e13 ice3.67233e12 wind.00365707. Exact model SHA b99687991a6156007d68a5729d6e0873a0eec5a07e8935cc582d10096fd735a7 all actual cases and heldout. Additional solar group endpoint diagnostics via `python -B diagnostics.py`. No browser runtime, forecast, climate, or canonical IX claim.
