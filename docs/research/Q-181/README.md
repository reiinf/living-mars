# Q-181 — actual longer variable-species split atmosphere after Q175

**Research-only numerical continuation.** No new seed, no resetting clock, no injected mass/energy/nuclei. Exact actual Q175 accepted cloud and clear t300 states (q/C/s/N/Ng, authoritative V_hi/V_lo/I, surface-water low compensation), Q83 absolute midpoint through t800. Distinct optional trace continuation from actual Q175 trace_cloud t100 through t400. Exact opening hashes verified; independent cumulative water/count/dry/rotating-energy ledger from original Q146 opening, continuation axial+terrain budget from Q175 t300 or t100. Counterfactual clear remains original matched branch, not restarted from cloud t300. No live IX or weather claim, no full seasonal simulation.

## Actual coupled path and bounded changes

- Actual Q175 explicit split and frozen variable species EOS, pressure interface work, finite shared faces/mix/fall/ground/phase, finite Q163 compensated eligible nucleus high/low, vapour high/low and surface-water high/low. No W−V inference of ice, no arbitrary evaporation/release, no dose. Exact Q175 private transaction with radius and heat callbacks only.
- Q157 variable gas density, actual R/cp and pressure, pure-CO2 viscosity conditional guard. Q179 low-M continuum extension uses actual variable gas R/cp and rho, original Q157 terminal branch preserved exactly. Only when old finite Re/Mach limit trips, require strict Kn_d<.01 and actual dimensional force root inside Re<45/Ma<.1 (reject endpoints at bounds, no velocity clipping). No actual trajectory required extension; largest trace Re2.752, ordinary Re.404. Separate diagnostic with exact actual Q179 maxDrag T257.64437K/P14736.7506Pa/r200.0498µm and actual Q175 variable gas composition of cell284 lower: old Q157 rejects, new Re11.65098, Ma.00496404, Kn_d.00061856, force residual ~roundoff. This combines two actual input components for a conditional diagnostic, not a reconstruction or accepted atmospheric trajectory. High-M/Kn or unsupported gas mixture still rejects.
- Q178 *finite-only* optical moment budget: same explicit Q167 r=.8–250µm, T160–270K and mathematical Mie support. Use passive nonzero representative [E,S,Sg]=[1,0,0] only when conditional finite computed partial-wave bound permits; no empirical table/interpolation. For each column original order, sum area × (upper extinction bound+1) <=2e−5 per-entry optical-depth error budget; positive scattering/moment passivity bounds included. Global bound from Q172 (Rayleigh from pinned RI extrema, finite passive partial waves), then r<=100 exact native Q144 thermal quadrature weighted bound from Q178 (solar max wavelength conservative), r>100<=150 only global bound, >150 exact. All positive optical rows retained even when I sub-ulp; exact actual Q167 direct fallback when budget insufficient. Budget is a conditional finite-wave/finite-quadrature moment bound, **not** rigorous infinite-series or nonlinear whole-flux/trajectory bound, empirical optical calibration or physical representative material property. The independent heldouts compare representative to direct actual Q167, no training. No arbitrary drop threshold or tiny particle deletion.
- Actual Q133 per-species CO2 molecule-column and true pressure midpoint gas rank only; add Q167 optical moments in Q125/Q130 passive adding, not Q178 fixed-mixture gas solver. Actual pinned Q144 cache verified before use, no raw source redistribution. No new observational validation (same compiled IY11 homogeneous ice and conditional model limits as Q175/Q169). Not timing benchmark; no phone/browser extrapolation.

## Results: ordinary 300–800s

Five further actual 100s steps per ordinary branch, both completed. Cloud optical rows112,136,152,152,162; across continuation 408 exact direct, 188 global-bound, 118 quadrature-bound, 306/714 finite representatives (~42.86%). Maximum per-column accepted budget1.96044e−5. Positive moment calc at t800 max τSW.5652113 and all-band τ.9936598. No clipping or empirical surrogate. Clear optical depths zero intentionally.

| end or cumulative t300–800 | clear | cloud |
|---|---:|---:|
| explicit airborne I kg |39,667,543,412.12|39,666,909,978.09|
| max r µm |66.6423353|66.6390090|
| upper→lower ice kg |172,317,507.54|172,316,158.64|
| surface ice crossing kg |405,264.04|405,408.50|
| ASR J |8.1556750321e18|8.1537849888e18|
| OLR J |1.6157052533e19|1.6129300231e19|

Cloud minus clear ΔASR −1.8900433e15J, ΔOLR −2.7752302e16J, Δnet +2.5862259e16J less loss. These are matched different branch trajectories from already evolved t300 states, not a frozen optical-only comparison; not actual weather/snow accumulation. At t800 cloud Pb6696.1955–18359.8507Pa, Pi4686.3639–4708.5754Pa and T190.5474–264.4907K, radius66.6390µm, Re.40364, Mach.00122846, Kn_d max.31914. Actual pressure evolves from t400 Pb6704.3037–18350.5182Pa. Low compensation retained (cloud V_lo globally4.9039e−5kg and surface low.00118159kg at800), ordinary no positive I hidden by W−V at sampled times.

## Distinct trace continuation 100–400s

Actual Q175 trace_cloud accepted state at100s (conditional finite reallocation using archived Q156 exact trace I/N, not original unaccepted atmosphere), same actual absolute forcing, no new seed, 3 further100s stages. Positive independent ice/count in q8-sub-ulp rows grows from 5 at100s to14/28/31 at200/300/400s, explicit sub-ulp mass final1.400119768e−9kg globe; largest r130.464706µm, actual Re2.75219, Mach.00402582, Kn_d max.291707. Positive optical row count26/76/132, 134 exact and100 finite-bound representative rows; **no** removal of tiny population. Final total model I12.169568141e9kg (includes ordinary cloud initiated in same artificial finite seed case). This confirms continued sub-ulp-safe transport/phase/drag/radiation in actual explicit-split moving atmosphere over extra300s, not an observed 130µm cloud or sub-ulp bulk temperature perturbation resolved beyond arithmetic precision.

## QA and reproduction
Exact source opening and forcing records, stage digests including atmospheric and surface compensation, final accepted compact physical/optical NPZ per trajectory. Independent replay all 13 further stages, scalar explicit EOS/temp and variable pressure/drag check, all constituent and number faces/mix/fall/ground/kinetic roots, inherited complete mantle and compensated water/count budget, independent species gas rank interpolation and Q125 scalar adding, independent Q178 finite bound accounting/direct representative heldouts. Reject unsupported Q179 domain and mixture. Independent cumulative t0 dry/W/count/energy and t300/t100 continuation J budgets; no assertion of independently reconstructed original terrain torque.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B experiment.py
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B verify.py

Use Q144 pinned source setup first. Bounded short continuation numerical GO; real Martian clouds, full seasonal evolution and IX NO-GO.

Final independent replay: 1,911,313 assertions, 36 actual direct optical representative heldouts across new stages, maximum heldout absolute moment-depth discrepancy4.7648e−11 and utilization3.3022e−6 of the declared row bound; no bound violations. Maximum scaled numerical difference6.57e−7 (absolute enthalpy/flux arithmetic scale, not a bulk relative error). Global continuation residual2.162e−17, cumulative t0 residual2.175e−17, cumulative water6.263e−19 and number9.821e−18 maxima. Two strict extension/mixture rejections. 13 files ~2.33MB, maximum individual698198B, 27 exact upstream hashes, no raw source redistribution.
