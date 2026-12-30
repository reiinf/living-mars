# Observed before environment reset; raw JSONL lost

These individual checkpoints were observed in command outputs, not reconstructed
from assumptions. They are NOT byte-reproduced. At equal resolution/horizon,
wind RMS m/s, relative wind J loss %, available pseudoenergy/exergy loss %:

| Scheme | cells | sols | RMS | wind J loss % | available loss % |
|---|---:|---:|---:|---:|---:|
| Q33 |320|30|16.32993|99.9999999915|100|
| Q33 shear |320|30|15.70945|96.16235|99.71735|
| Q35 MUSCL |320|30|6.80235|39.50571|64.14665|
| Q35 energy sphere |320|30|16.32993|99.999999997|99.964|
| Q33 |1280|30|16.32978|99.99907|99.99999999|
| Q33 shear |1280|30|14.45430|87.87471|97.55782|
| Q35 MUSCL |1280|5|0.2959567|1.0167945|2.4592|
| Q35 MUSCL |1280|1|0.1250967|0.1569234|0.4881518|
| Q37 default |320|10|3.0903|15.16308|31.039|
| Q37 default |1280|1|0.1205604|0.1726782|0.4982638|
| Q37 forced |320|5|1.96861|7.9187|17.334|

Q37 1280 1sol T RMS 0.0157363 K (209.9546..210.0616), surface pressure RMS
0.1777 Pa, E residual 0, mass −1.07e−16, tracer inventory 5.17e−15,
uniform tracer 8.77e−15. Q37 default 320 10sol E residual 8.23e−16.
Forced 320 5sol E residual 6.99e−16 (heat accounted for).
Q35 energy-sphere 320 30sol E residual 1.51e−15 despite virtually erased wind.

Rest Q37 320 5sol speed max 1.95e−12 m/s, T RMS 3.48e−14 K, E 0, tracer
inventory 2.84e−14. 20sol reached mass −1.8561e−17 E 0. Q35 1280 rest 3sol max
density 3.023e−15, speed 4.287e−12 m/s.
Acoustic at phase 0.6/6.883 (equal gamma-corrected phase) Q37 1280 density L1
.00028803/.00162347, velocity .00085297/.00504507, T/pressure errors close to
density, E ≤2.77e−16. Q35 comparator .00028802/.00162346, .00085298/.00504508.

Q35 320 20sol: unsplit rotation RMS 5.2085/J loss 28.7684%; unlimited limiter
4.6530/24.6518%; half timestep 10sol RMS3.18286/J loss15.82949%, effectively
identical to baseline 10sol. Reducing acoustic normal momentum diffusion
alpha=.25 at 10sol worsened to RMS4.8308/J loss27.1992%, alpha=.5 at5sol
RMS2.3111 vs baseline1.865. Direct initial semidiscrete wind torque at
320 limited −0.01096%/sol, 1280 −0.00155%/sol, 5120 −0.0002%/sol, entirely
numerical momentum dissipation at symmetric initial condition; long drift
amplified by evolving pressure circulation. A smaller timestep or changing
rotation splitting did not improve drift; limiter relaxation helps only
modestly. Neither is a validated remedy.

The test does NOT pass the predeclared wind lifetime gate. Better than
first-order does not imply reliable long-term climate circulation.
