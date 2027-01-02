# Q335: independent scientific and numerical QA

**PASS for the declared conditional energy ledger; NO-GO for real dense-atmosphere radiative calibration, geological heat power or live IX.** Independent calculation was run before candidate results were disclosed; protocol hash `ac8bf81ac465449067295e8738f1bc436e65ed2bc18813d527c8f8ca7633b9b4`. Reference script reads the pinned Q331 masses and piecewise-linear mass-specific heat capacities, integrates them independently, and does not import column.py or Q332/ledger.py. It cross-checks the declared explicit energy algorithm and also integrates continuous temperature equations via 60 s RK4. Run from this directory:

```sh
python -B independent-review.py --q331 ../Q-331 --candidate results.json
```

All eight discrete trajectories (including two stopped early) and three complete source on/off pairs agree. Maximum independently checked discrepancy of final temperatures **1.42×10⁻¹³ K**, energy **2.09×10⁻⁷ J m⁻²**; maximum difference of completed 300 s trajectories from continuous RK4 **0.017446 K**. These check arithmetic/timing, not physical accuracy. Source/receiver difference is **100000 J m⁻² minus the difference in time-integrated OLR** in each complete pair; incoming SW and start-of-day mass ports are identical in the two runs. For reference shift 200→250 K, advected-H offset is −1.274765 MJ m⁻² (age 0) and −0.27880145 MJ m⁻² (233); storage shift cancels it. The diagnostic required net is reference-independent.

### Independent 60 s RK4 benchmark

| Age / chosen ideal LW boundary | Air at end, off/on (K) | Ground at end, off/on (K) | Mean outgoing, off/on (W m⁻²) |
| --- | ---: | ---: | ---: |
| 0 / transparent | 216.646440 / 216.955689 | 211.674305 / 211.747277 | 112.614499 / 112.711816 |
| 0 / black isothermal gas | unsupported, approximately 40761 / 41582 s at 200 K | partial histories only | no full-day comparison |
| 233 / transparent | 270.816757 / 270.846867 | 251.874543 / 251.879151 | 260.984267 / 260.994341 |
| 233 / black isothermal gas | 264.783871 / 264.809188 | 279.530406 / 279.545518 | 291.558720 / 291.680390 |

Candidate 300 s cases correctly stop **before** the first unsupported state at age 0 black (accepted 40200/41100 s, failed steps 40500/41400 s). Do not extrapolate or silently clamp the missing hours; the continuous event estimate is also conditional, not a physical threshold on Mars. Among completed age 233 scenarios the direct 100 kJ packet changes air temperature by only 0.025–0.030 K; changing the **declared** radiative partition changes air by ~6 K and ground by ~28 K. The latter is not a validated uncertainty interval or real climatic difference. Source direct packet bypasses Q334's path; it cannot establish that this packet actually reaches Mars' atmosphere. Net species feed/pull is an externally prescribed parcel surrogate, not gross degassing, actual escape height, or reaction enthalpy.

With the canonical closing gas state and a **stipulated unchanged ground temperature**, total energy requires average OLR 133.4973/134.6547 W m⁻² (age 0, off/on) and 110.7220/111.8794 W m⁻² (age 233). Difference exactly 100000/86400=1.157407 W m⁻². Changing the unknown final ground T by +1 K changes this necessary OLR by **−6.94444 W m⁻²**, much larger than the bank's equivalent. The residual is necessary, not sufficient to make either nodal temperature land on its target; it is not an inverted radiative operator. A modern annual OLR near 111.7 W m⁻² is not validation of the fictional dense climate.

### Scientific decision

The protocol uses planetary-normalized SW once, signed internal heat exchange once, external OLR once, and explicitly accounts for finite source stock. The transparent and black-isothermal alternatives are artificial SW-transparent/LW cases, not guaranteed upper/lower bounds at a specified scalar gas/ground T. Q331's global IX diagnostic is not an observed isothermal vertical profile; the one-column C/G, source packet and 290 K stream inlet are assumptions. Q330 and the accompanying radiation source note document that the existing Q13/Q89 pressure-dependent spectral table (limited layers, approximate composition, no CIA/line mixing) has no verified dense-profile OLR/downwelling support. Modern annual TOA OLR and balance-derived albedo are not an independent paired dense boundary. Full temperature/phase closure also needs the internal LW return and SW absorption partition, not just OLR. Stop tuning arbitrary grey constants or the source to match this residual. Reopen with independently matched pressure/composition/temperature profiles, surface conditions and broadband OLR plus preferably downward LW/SW partition, or explicitly selected fictional source/material geometry and forcing hypotheses. Preserve live IX and Actions.

