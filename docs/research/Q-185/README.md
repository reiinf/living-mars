# Q185 — resolve finite lower-layer sublimation events and diagnose precipitation timestep sensitivity

**Conditional numerical research only.** Q179 made all relevant actual drag cases calculable, but its source .1 distribution ground crossing changed +151.5% between dt100 and50s. We determine what part is temporal splitting, whether ice arrival converges in an idealized local two-box model, and the difference between arrival and persistent snow. **Physical precipitation NO-GO**, no cold CO₂/ice microphysical validation, no vertical resolved hydrodynamics/size/trajectory, no live IX. 

## Actual input and two matched controls

One unchanged actual opening `Q-161/q126_sol_cooled_n02.npz` (cell284, original Q126 atmospheric and ground bank with externally cooled Q137 upper endpoint, no additional cooling here). Five-node Q161 .1 variance two origin blocks, initial upper ice .07802204186kg/m² / same finite N, zero lower ice. Original Q179 200s actual local heat feedback, day300/absolute t93575s. Original Q155/Loth domain plus Q179 near-continuum extension applied to every actual positive cohort; no new drag or optical radius beyond Q167 domain. Q45 exact finite ground exchange with frozen Q137 phase adapter, Q143 energy+KE/momentum packet, Q114 SW/LW/sensible/conductive energy ledger.

Isolate microphysical sensitivity with **held controlled radiation**: exactly archived Q179 actual 100-second heat source at each of its two macro stages (includes real solar/thermal flux and large >100µm optical cohort depths, Q167). Apply this existing source increment proportionally to each inner substep; no invented external heat. At dt100 identical operator and actual source state, full Q179 stock/energy/fall trajectory bitwise reproduced. dt50 through1.5625 use precisely same archived total net TOA49171.266261 J/m². This is a fixed forcing sensitivity, not new fully refreshed cloud radiation.

Separate **actual refreshed feedback**: same 100s macro record/calendar, current actual q/s/I/N at each macro opening, evaluate full exact Q173 Q167 optical moments for every positive finite bin, Q125 passive adding, Q114 sensible/conductive and finite TOA. Distribute that actual-state source tendency per inner step. The macro cadence is deliberately common, not an assertion of converged optical time integration. Current-state radiation is recomputed at t0 and100s; macro opening vs original postfall source is a different splitting convention explicitly controlled. No use of optical approximation, lookup, radius clipping or positive cohort omission. Inner dynamics use actual current T,P,r,N and Q179 guard; all finite mass/energy checked at each accepted stage. No horizontal processes or extra dust activation.

## Independent finite evaporation event integrator

The original Q161 split uses per-bin backward Euler, frozen other cohorts and fixed enthalpy: solve I_new−I_old−dt*f(I_new)=0, exact release if zero endpoint sign allows. This is stable but exact root **time** is not captured: its one-step zero condition is dt≥I_old/|f(0)|, and rates near bare .8µm core are much smaller than the rates for a large ice particle. Subsequent implicit stages progressively shrink I; do not describe the one-step threshold as its actual lifetime.

Implement independent radius subflow for same Q137 kinetic law, finite bank and frozen others:
- I=(4πρ/3)N(r³−r0³); dI/dr=4πρNr². At fixed lower/upper total water and enthalpy, actual new T from Q137 caloric inversion, pressure actual base. 
- ODE dr/dt=f(T,P,d,w−I_other,I,N,r0,α)/(4πρNr²). Existing nuclei only, alpha unchanged. Integrate RK45 rtol2e−8, atol2e−13m, terminate on descending root r=r0; release exact N into same unused inventory; no ice can become negative or exceed finite bank. Internal bracket stages may be evaluated at finite boundary, accepted solution and root checked. Coupled bins still use forward/reverse scalar ordering; no simultaneous many-bin solution claimed.
- Same finite Q161 phase-half / simultaneous finite settling / actual source heat / Q45 ground exchange / reverse-phase-half split. Thus continuous radius event integration improves phase subflow but **does not remove structural splitting of upper-to-lower injection**; short substeps needed because fall introduces particles into warmer receiver between phase half-stages. 
- Actual first warm lower receiver preheat (Q179 archived t before first100s heating: T257.64437K/P14736.727Pa). Independent direct time-of-flight integral over radius for each actual lower bin at frozen-other conditions. All five values from actual existing positive ice and nuclei; no invented particle.

|r µm|time to bare core s (independent quadrature)|old one-BE zero endpoint threshold s|
|---:|---:|---:|
|34.4686|4.62419|247.381|
|54.5897|11.42948|982.725|
|82.8411|26.08830|3434.380|
|125.8158|59.81905|12032.033|
|199.9437|150.41421|48287.706|

Full actual state forward first lower and reverse first lower ODE event roots agree with independent integral to2.225e−7s and7.814e−6s respectively. Original dt100/50 exceeds substantial fraction of competing sublimation times, and numerical injection into a finite lower box can delay descent to ground or phase release. Do not equate any release operator time with real simultaneous trajectory: event times in archive are local phase-suboperator clocks mapped to half-step intervals, not observed time of falling through actual atmosphere.

The smallest lower bins may nearly completely sublimate between transfers, whereas largest tail dominates arrival. Exact roots ensure complete ice removal/release without arbitrary cutoff. Incoming cohorts of same origin/bin are still mixed according to Q161; hence aggregate radius, not every crystal's distinct residence-time history. Both methods have a well-defined finite stock, but they are not physical trajectory models. 

## Results — identical finite stocks, 200-second horizon

|Inner dt (s)|Original implicit radius/ice split, ground arrival mg/m²|Event-resolved radius split, ground arrival mg/m²|
|---:|---:|---:|
|100|.25671794|.16039944|
|50|.64576896|.55148128|
|25|.98542878|.98316208|
|12.5|1.21040625|1.25393905|
|6.25|1.34035932|1.32381980|
|3.125|1.41043685|1.40845193|
|1.5625|1.44690540|1.44714596|

All fourteen matched held-source cases complete 200s. Fine event and implicit agree within .01663% in cumulative arrival at dt1.5625, whereas finest successive dt change still +2.747% event/+2.586% implicit. Finite two-box crossing thus approaches **~1.45mg/m²** under these conditional controls (coarse Q179 .257mg underestimates by factor5.64); not yet a certified asymptotic tolerance or robust snowfall. Event solver alone does not remove splitting sensitivity; event count and number crossing differ (233.27 vs238.10 nuclei/m² at finest) despite mass arrival agreement. No error cancellation assumed. At event finest, largest upper origin bin9 contributes80.65% of delivered ice, net ground vapor loss6.15035g/m² (over 4249× ice arrival), so this is not identifiable persistent snowfall. Actual smaller bins can vanish on short operator time, and continuum injection/residence times still missing.

Actual refreshed exact Q173 macro radiation at t0/100s, all Q167 cohort moments, event dt12.5 and6.25 yield1.25393255 and1.32381363mg/m², versus held1.25393905 and1.32381980: <.001% effect on arrival at matched microstep despite net TOA increasing from49171.266 to49224.747/49224.692J/m² (~.109%). This is meaningful evidence that the large Q179 arrival difference is transport/phase split dominated rather than radiative source sampling for this short case. Finest refreshed horizon still dt6.25, and source macro cadence100s not refined; therefore no full optical+microphysical time-convergence claim. Ground vapor loss6.16g/m². All sixteen cases complete. Larger discrimination/physical closure should use vertically resolved residence and humidity profiles, independent cold CO₂ ice size/shape/mass-transfer data and convergence below 1.56s; only then consider active snowfall. 

## Reproduction

After pinned Q144 cache setup: OPENBLAS_NUM_THREADS=1 python -B run.py; python -B compact.py; OPENBLAS_NUM_THREADS=1 python -B event_audit.py; OPENBLAS_NUM_THREADS=1 python -B verify.py. Two initial parallel process workers shared a lazy source archive; discarded interrupted attempt and loaded immutable heat arrays into ordinary memory before worker fork. No provisional incomplete case is in final archives. Three compressed source-group NPZ <800k each; independent numerical checks on exact source identity, actual finite bank and per-bin stocks, phase release events, SI pressure/radius guard and external energy, exact Q179 baseline, actual refreshed source and large-bin optical recomputation. No raw publisher data redistribution, no prior package editing.

Independent verifier **114,454 PASS** across 556 actual accepted inner stages, 5498 endpoint Q179 positive-cohort checks, 32 macro source books, and 4 exact refreshed largest optical bin re-evaluations (difference0). Full Q179 baseline exact; max finite energy residual4.40436e−6J/m², water2.66454e−15kg/m², nuclei4.76837e−7 abs. Three derived archives420878/424722/86142 bytes. Total package ~1.0MiB, 12 files. No IX change.
