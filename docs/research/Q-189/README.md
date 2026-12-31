# Q-189 — seasonal CO₂ cloud cycle and physically accounted settling, Ls31–40

**Research-only.** Start exactly from Q183 `continue-sol22.npz` SHA7b376ba25322c718bc2a5280f1e40f296e2cac7a35c3baccd8db739aaf50a542, t9334513.491668122s global step7889, last completed Ls30.859822169179893, active forcing idx506 Ls31.088680787953933. Airborne CO₂ already present (3.686104605e9kg). No reset, new matter or imposed cloud onset. Preserve exact forcing chronology, remaining macro time, strict Q159 with Q165 exact cache, max1200s and min60s unchanged. Planned22 full SOLs; nearest full bins at sol10 (35°) and sol20 (40°), exact durable checkpoint every SOL. Reduce nominal target only at last fully committed checkpoint if time requires.

### Physical scope and independent verification

Q159 fast equilibrium phase boundary correction remains conditional, not validated finite-rate sublimation, even for later ordinary Q117 phase events. Old finite tau negative controls still reject. Q117 assumed CO₂ ice radius32µm and conditional drag/settling are not independently validated on the planet. Gas-only optical radiation: no cloud optical feedback claimed. No annual or IX transfer, no biology.

Audit recreates each accepted 18-band atmospheric/ground state, conservation, loaded pressure, separate upper/lower/ground phase, energy/entropy/density bounds, exact chronology; original **uncached** Q159 full selected-step replay (first/every48th/last each SOL and new events), independent vertical packet/certificate reproduction and exact cache controls. Cloud reappearance after zero, if any, and largest accepted positive cloud stock are archived separately. Every SOL complete accepted raw states, timing, statistics, raw stage/proof samples; compact lossless groups of four verified exactly; standalone last checkpoint. Source hash manifest and independent raw Viking local observation checks.

New `settling.py`: scans **all** accepted endpoints for SOL cloud min/max (not just terminal stocks), aggregates upper→lower fall, lower→ground snow, direct gas→surface phase separately, and selects actual largest positive ground snow, upper fall, signed surface gain and loss microsteps. Uncached original replay of each distinct selected step with Q117 suboperator capture, exact state/stat equality; independent brackets for T, analytical/quad pressure/height reconstruction, actual donor mass, solid sensible+latent enthalpy plus gravitational potential packet, receiver/donor E transfer and full atmospheric+ground entropy. Internal atmospheric phase latent `CP*m*dT=f_after L(T_after)-f_before L(T_before)` checked separately against actual Q117 latent, ground `dm L(Tground)` is a **scale proxy**, not exact energy input. Compare actual external SW/LW and net from unchanged Q105 gas-only radiation; whole-column radiative E change independently closes. Positive latent release and absorption are not external heat or radiative cloud forcing. `settling-replay.npz` raw before/after/stages and each nonzero phase/settling/surface suboperator state; `settling.json` physical metadata and per-SOL aggregate cycle. Conditional boundary events continue separately in original independent audit (not hidden inside ordinary phase).

### Observed comparison boundaries

Same-Ls complete bins only, every exact Q105 end macro index present in continuous Q165–Q189 path. Raw year2 local Viking VL1/VL2 BB positive pressure and flag15≤.001, ≥3 samples; native mbar separately from corrected/old global Pa. Relative trends normalized to each series' own base 0–5 and first complete new bin at≥30; no annual pressure fit. Q111 cap references at N337.5/S142.5 and enrichment Ls235 are not collocated in this window. Report actual model cap/inert stock, no false residual against unmatched observed references.

### Reproduce
```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B controls.py
python -B continue.py 22
python -B compact.py
python -B observations.py
python -B audit.py
python -B settling.py
python -B summarize.py
```
If shortened target, use actual SOL count in summary. If new guard fails, preserve exact accepted prefix plus rejected trials. No guard relaxation or extra energy. Final result appended after independent audit.

## Final verified result

20 additional SOLs completed, **1500 accepted steps, zero rejections**; t11110018.371668123s, global step9389, last completed Ls40.15329371580526, total125.14770865251715 SOLs since Q141. Reduced nominal target22→20 after committed sol19, resumed actual state/time/index/remainder; uncommitted fraction of sol20 recomputed, not counted. CPU458.2074s. The main independent audit completed61,340 checks (60 raw uncached full steps,2160 vertical packets,1537 certificate cells; 16 exact cache controls, 5 strict finite negative controls); extra independent settling audit4196 checks on 5 distinct actual max/onset steps. Q165 exact cache measured1.7400× on selected controls (not universal). 36 inherited bounded heat contacts,15 lower sensible/phase conditional events and3 Q159 extensions (55°N upper ice: one contact, two RAD) all independently reproduced; no weakening of finite-rate warning. Worst C/NC5.855e−12kg/m², cumulative E1.374e−7J/m², post density2.695e−14, airborne phase ledger8.28e−20kg/m², ground snow ledger2.033e−15kg/m², pressure relation1.709e−13Pa. Minimum aggregate transport entropy1.05761508e−4, minimum local phase4.65661287e−9, contact0. Conditional physical validity remains NO-GO.

| SOL | last completed Ls | global pressure Pa | N ground 10¹⁵kg | S ground 10¹⁵kg | airborne endpoint 10⁹kg |
|---:|---:|---:|---:|---:|---:|
| Q183 source |30.859822|677.4079865|2.460439432|.367235196|3.686104605|
| 5 |33.143179|679.4823379|2.316299434|.430653634|5.143290488|
| 10 |35.415330|680.9800195|2.161099650|.527572451|10.434581536|
| 15 |37.676932|682.5269631|1.994544872|.633929278|13.050664552|
| 20 |40.153294|684.2239237|1.816976420|.745462001|21.045763986|

**Cloud cycle:** all accepted endpoints positive; first SOL min2.680/peak4.848e9kg; last SOL min14.645/peak24.891e9kg. Peak sol20 local step64 global starting9378, Ls40.15329371580526, h1200s, t11098478.043668132s: total2.489062265e10kg, lower1.456509660e10, upper1.032552605e10; max local 0.012459901kg/m² at −85°. Raw full step exact uncached `cloud-peak.npz`. No new reappearance-from-zero, unlike Q183. At final endpoint lower dominates again (upper2.6744e−6 vs lower1.4310e−4 kg/m² globally averaged). Per-SOL min/peak trends reveal cyclic airborne loading, not monotonic prescribed mass.

**Southern expansion**: actual first persistent −65° ground frost at sol5 local step30, global starting8219, forcing idx515 Ls33.14317898093168, h1200s, t9725717.030567678s (`south-expansion.npz`; exact uncached). P1 settling7.93649e−9kg/m² fully sublimates during direct surface operator; P2 lower settling2.41796314e−9kg/m² followed by **direct** donor gas deposition .0081368004882kg/m², combined persistent ground .0081368029062kg/m². Thus onset was thermodynamic direct frost, not accumulated snow. P2 phase diagnostic before ground146.4563812K/Pc504.353570Pa, affinity+.0007795403; after complete phase+sensible146.4611133K/Pc504.301146Pa, affinity−.00002896775. At final −65°23.64444kg/m², −75°120.80812 and −85°206.34932. North ground remains at +75/+85 only, which were already the only positive source bands (no new northern disappearance in Q189); +75 499.0084→351.2736 and +85 761.7064→613.6754kg/m². No observed-snowfall claim.

**Physical mass/energy attribution:** weighted ground snow+0.03776174204478kg/m² ≈5.451715221e12kg; upper→lower fall+.00014389311269kg/m²≈2.077404882e10kg; direct gas→ground net−1.874941566715kg/m²≈−2.7068792181e14kg, net global surface release2.652362066e14kg. ∆pressure+6.81593715Pa from −g*(surfaceDm+groundSnow); airborne solid remains atmospheric loading. Upper atmospheric signed phase−.01526772718, lower+.05314971230, warmSublime5.2375e−18kg/m², no hidden source. Whole interval radiative SW173.103903MJ/m², LW171.735181MJ/m², net+1.368722MJ/m²; internal sensible signed−1.134661MJ/m² as separate atmospheric-ground transfer. No cloud optical input. Latent exact measured on selected actual replay steps, not estimated whole-interval gross latent from net phase masses.

At largest ground snow/airborne peak step (sol20/64), groundSnow6.48840789e−5kg/m², direct phase net−.001444546396kg/m²; exact normal atmospheric latent sensible release +44.0257094J/m² and absorption−.2586436, net+43.7670658. External radiative SW115928.00995/LW115896.94605/net+31.06390181J/m². Ground direct `dm L(Tground)` scale−858.8989J/m² not exact energy. Snow particle physical E packet−39.34927916J/m² in chosen reference (not removed energy), gravitational potential decrease+.06855246583J/m²; donor/receiver physical E exact, full column closed. At largest upper fall sol20/25, upperFall1.25565763e−6kg/m², normal atmospheric latent+47.86307495/−80.85374265 net−32.99066769, actual external net+45.16703361J/m²; upper packet E−.725163344, potential drop+.03637426006J/m². At maximum net direct surface gain sol9/39, +.009068354867kg/m² vs ground snow2.40654735e−5; this demonstrates why direct frost and settled condensate cannot be merged. Full physical raw replay and all individual nonzero Q117 suboperator states/metadata in `settling-replay.npz` and `settling.json`, 5 actual selected steps, 4196 additional independent assertions. No arbitrary mixing or compensating heat.

### Complete two further observed bins

| complete Ls | macros | corrected global median Pa | old Q105 global median Pa | VL1 local mbar (#) | VL2 local mbar (#) |
|---|---:|---:|---:|---:|---:|
| 30–35 |22|678.939052866|678.972376417|8.240 (11)|9.0055 (10)|
| 35–40 |22|682.306346811|682.291278939|8.257 (11)|9.0290 (11)|

Relative corrected +.495964%, old +.488813%, VL1+.206311%, VL2+.260952%; same sign, smaller changes than previous bin, no local/global equivalence or validation. 8 complete 0–40 bins preserved with 72 independent observed pressure checks. Last exact completed macro corrected/old pressure684.193758947/684.207962297Pa, N1.820261593/1.816881056e15, S.743350662/.746178489e15. Endpoint85N EF lower/column.03060416/.63198126, paired diagnostic0; observations not collocated. Checkpoint `continue-sol20.npz` exact standalone, no annual/finite-rate or IX claim.
