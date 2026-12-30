# Q68 – finite warm gas+liquid pathway with residue
**GO** constrained numerical pathway/coupling benchmark, **NO-GO** actual capillary infiltration, relative permeability, region mapping, real rates, live IX. Continues actual Q63 warm finite-vapor/NaCl/residue and Q42 liquid pressure transport in one Q44/Q40 warm energy gauge. No Henry/carbon, no external water/gas or energy supply, no cold/hydrohalite extrapolation.

## Operators and evidence
Import actual Q63 (warm Partanen & Partanen 2020 DOI [10.1021/acs.jced.0c00402](https://doi.org/10.1021/acs.jced.0c00402), osmotic and saturated molality, .2–25°C; source and limitations in Q63), including actual Q57 gas path with Q40 reference conversion and actual Q44 residual phase behavior. Gas path independent declared geometric tube; its finite pressure-driven/diffusive gas work/enthalpy/mole and vapor transfer retained unchanged. No pressure reservoir, Henry, or carbon reaction. Actual Q46 warm viscosity interpolation (Bin Hajeb et al. 2025 preprint [DOI](https://doi.org/10.21203/rs.3.rs-6556286/v1), Table3, measured 10/20/30°C, .05… .30 mol/kg; dilute HCl added, lab pressure unspecified, independent density and 25°C viscosity comparisons in Q46). Actual interpolator, mPa s→Pa s. This includes updated Valles/Hellas warm T and their conditional molality. No low-pressure correction or inferred viscosity of high-concentration saturated solution: if upstream donor falls outside interpolation rectangle the experiment rejects, not a physical zero-flow conclusion. Receiving saturated residue can accept dilute incoming solution and redissolve, without evaluating unsupported receiver viscosity. Retain additive density/volume, not a new rho fit.

Liquid path horizontal positive pressure branch with Pc=0, no Kelvin/tensile suction or gravity-height gradient; both endpoints must have liquid water > scenario wet_min. This condition is a pre-primed pathway gate, not theory that dry soil cannot wick liquid. No shared gas/liquid throat capacity, explicitly separate geometric paths. Actual Q42 conductance G=Nπr⁴/(8μL)×(area openness)^2, Q48-selected solid volume analogue using retained salt Ssolid/2160 mapped to ice-equivalent volume solely for existing aperture formula; no claim where salt deposits. If chosen vulnerable volume small enough, path may remain blocked despite rewetting. Pressure-driven liquid donor composition r_s=Sd/w, finite water debit dw≤w, salt debit ds=dw*r_s exclusively dissolved salt, dV=dw(1/1000+r_s/2160). Conservative incoming reserve from Q42 (void≥2% and ≤5% void increment, receiver total water even if vapor, keep salt); nominal laminar and entrance checks, same Q42 frozen gas stiffness guard. Horizontal means no hydrostatic head; capillarity and unsaturated infiltration outside scope, because Q63 p_v equilibrium uses no Kelvin correction.

## One energy gauge
All E remains in Q63 total E (condensed sensible, solid residue enthalpy, finite gas internal energy). Q42's explicit separate gas mechanics adapted to shared E: evaluate **actual Q63** fixed-composition gas packet adiabatic update for frozen liquid transfer volumes, source void increases dV, receiver decreases dV. Compute ΔUs<0/ΔUd>0 from Q63 gas gauge helper (inert absolute reference cancels at unchanged moles). Mechanical dissipation D=−(ΔUs+ΔUd)≥0; conditional symmetric half allocation as actual Q42, no independent heat source. Paired transfer total E source→receiver:
Etransfer = (4180dw+850ds)t_source − ΔUs − D/2 = sensible + ΔUd + D/2.
No extra gas compression, heat or latent energy subsequently added. Apply equal signed E debit/credit and finite salt/water stocks, then actual Q63 equilibrium on each new total E. That automatically accounts additional phase/volume changes without duplicate work. Q63 gas transfer itself is paired and separately uses full upstream enthalpy reference. After step, pressure reversal beyond tolerance rejects (refine); no global entropy proof. Actual Q42 flux overlap on all-liquid dilute branch and independent actual Q42 adiabatic Gas.update checks demonstrate correct dimensional implementation. Instantaneous local phase equilibrium and splitting are scenario choices, not kinetic evidence.

## Context and factorial controls
Q59 fictional IX archived 17:32UTC age150.283: ground T Valles12.396818°C air15.898890kPa, Hellas13.951030°C air18.411536kPa. Q49 separate composition snapshot 17:02UTC age149.658: Valles .12/7.941719909 salt/liquid water kg/m²; Hellas .24/23.93122942. Use ratios only (~.259/.172mol/kg), no cross-region tube or mapping kg/m²→pore geometry. Finite source 1kg water, inherited ratio, 5L and C10kJ/K; receiver 5L and C10kJ/K, 1°C cooler, initial dry inert head chosen to approximate fictional air pressure and receiver lower by 800Pa, not measured pore pressure. Initially dry Q63 recipient 4mg NaCl solid and vapor at .999 of local saturated threshold. Wet control .02kg liquid recipient same ratio. Gas r=.25mm/L=.1m/count1; liquid r=.16mm/L=.1m/count1, vulnerable volume .1V, wet_min=.1mg. Distinct conditional paths no measured geometry.
900s, dt15s comparisons:

| receiver | gas path | liquid path | transferred liquid water mg |
|---|---|---|---:|
| dry | cut | cut | 0 |
| dry | open | cut | 0 |
| dry | cut | open | 0 (unprimed) |
| dry | open | open | 129.1172 |
| wet | cut | cut | 0 |
| wet | open | cut | 0 |
| wet | cut | open | 1428.5867 |
| wet | open | open | 204.8549 |

Dry receiver + gas only rewet 1.307515mg (Q63 exact), dissolves .467533mg salt, retains3.532467mg solid. Gas+liquid opens conditional gate, advects129.1172mg liquid water and1.95106mg dissolved salt, remaining liquid118.7994mg, all original+incoming salt5.95106mg dissolved; some transferred water evaporates as dilution raises activity. Final liquid differs from stream transfer because gas and phase stocks also change. Gas path relaxes driving pressure; in wet case open gas reduces liquid transfer ~85.66% relative liquid-only in this example. In dry case gas access allows conditional wetting gate: no gas→no priming, but more restrictive wet_min=10mg or vulnerable fraction1e−7 still blocks liquid exactly and leaves gas-only state. Conditional Hellas same stand gives108.3485mg liquid stream,96.8688mg final receiver liquid, all solid redissolved. Wet viscosity +5% gives195.1151mg instead of204.8549mg, no uncertainty inference. Same temperature control204.8947mg. Nominal initial head target0 and same T gives slight actual initial pressure difference −1.1878Pa because source starts with dry gas and evaporates, hence small reversed −.2954mg, not a false equal-head result. Exact independent identical Box head gives no transfer. Reverse addressing gives identical mirrored result.

### Refinement (900s)
| dt seconds | dry paired liquid mg | first accepted liquid transfer end (s) | wet paired liquid mg |
|---:|---:|---:|---:|
|15|129.1172|15|204.8549|
|7.5|115.7367|22.5|216.7314|
|3.75|118.9571|18.75|222.6637|
|1.875|120.5698|16.875|225.6282|

Dry wetting gate introduces non-monotone activation timing. Successive transfer differences decrease but finest is not certified continuous-time limit; finest step changes dry +1.36% and wet +1.33% from previous. Wet step difference halves; approximate first-order split. Results for coarse factorial are qualitative; do not make precision or real-time predictions from quoted digits. No inferred actual priming threshold, contact angle, capillary front, actual pore geometry, viscosity at site pressure, atmospheric chemical carbon or source water.
## Reproduction
From this directory:
```
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python run.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python verify.py
```
5945 independent checks: source hashes, actual Q63 no-liquid identity, exact mirrored/dry/cut/solid/threshold controls, archive independently reconstructed gases/void/enthalpy & finite inventory, direct actual Q42 positive head flux and fixed-composition gas work overlap, high-m donor rejection and equal head, step refinement. Max total W1.33e−15kg, S8.67e−18kg, inert4.16e−17mol, E4.07e−10J; equilibrium residual1.83e−9Pa; work and paired transfer exact, Q42 flux/energy proposal max4.44e−16 (SI mixed fields), gas work5.68e−14J. Research executable entry point run.py / verify.py, actual archived imports; no live IX/UI change or real-world empirical verification.
