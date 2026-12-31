# Q-109 · Два сухих слоя из канонического снимка и конечное спектральное тепло

**LM08, исследование, не правка IX.** Исходные Q103 actual canonical IX snapshots and finite dry stocks, Q59 mass-balanced MOLA geometry. Q84 actual terrain/rotation pressure-coordinate dynamics, Q95 actual two-layer finite ground/air heat. No air H₂O, no claim of global dryness: this is a dry diagnostic control, not a reconstruction of Martian weather. Q103 local wet columns remain local observations, no extrapolated stock. A conditional vertical initialisation is tested explicitly because scalar temperature/pressure from IX do not specify a real vertical profile.

## Initialisation and physical uncertainty

Use Q103 area, effective z and exact kg/m² σ at each cell; actual molar composition x_CO2 and molecular mass M from the snapshot, R=R*/M. Neither inherited Q95 fixed modern mixture nor nominal pressure creates mass. Common pressure coordinate Pb=g(σ_l+σ_u), Pi=gσ_u; integrated pressure Π_j=Rσ_j T_j, h=RT_l/g ln(Pb/Pi). Effective terrain adjusted to correct Q59 sub-cell mass, not literal geographical height. For **isothermal** T_l=T_u=T_IX, choose a fixed interface z_i=max(z_eff)+5km or +15km, set Pi=p_ref exp(−g z_i/(RT)), σ_u=Pi/g, σ_l=σ_IX−σ_u. These are two independently specified admissible vertical cuts, not measured profiles. Both conserve each spatial total column mass and global species by passive homogeneous composition (no chemistry or independent tracers). Total initial energy is unchanged between cuts at equal T, but separate layer energy/pressure work changes.

A separate actual Q84 control matched same global upper mass fraction with local fixed pressure ratio Pi/Pb, not globally fixed Pi. Because T_l=T_u and the sloped interface has matching hydrostatic Pi, it also rests (RMS6.17e−15/9.63e−15m/s); initial interface spans6633.9–20792.4m, Pi2601.29–7118.79Pa. This rejects the stronger claim that only a globally horizontal interface is permissible; no evidence here chooses a layer split. Different vertical temperature profiles are not resolved, and the same neutral rest family does not necessarily hold for arbitrary stratification.

Actual Q84 numerical operator has module-local R adapted for Q103 actual Rd in this process only, including Q73 geometry/pressure work. cp735 J/kg/K inherited; not a new composition-dependent calibration. No file edits to Q84/Q95. Absolute axial J and inertial energy E_rot+ΩJ track actual terrain torque; moving interface paired ±Pi h, energy work source Pi Δh and dynamic midpoint Pi Δh stay separately booked. Actual Q95 heat calls actual layers_lw with evolving x_CO2 (0.952736 at genesis to 0.890401 at current age) and exact mean molar mass passed explicitly, not its fixed default mixture. Finite reference surface/deep capacities 4e4/2e5 J/m²/K, sensible/conductive constants .2/.5 W/m²/K unchanged; Ts=Td=T_IX initially, meaning imposed hypothetical uniform temperatures, not measured ground grid or canonical thermal inventory. Q83/Q11 solar geometry evaluated at actual IX numerical ages, longitude phase starts at prescribed 0 (not IX observed day/night), gray SW partition .08/.92 inherited unvalidated. Thermal/LW energy conserved with only external ASR−OLR, no fabricated water/deep gas.

## Actual bounded 600s responses, different possible vertical layer cuts

| age | cut above max z, km | global upper dry mass fraction | initial Pi Pa | RMS wind lower/upper m/s | net TOA J |
|--:|--:|--:|--:|--|--:|
|0|5|0.290702|184.887|.0012933/.0056007|+2.42962e18|
|0|15|0.115453|73.4283|.0018118/.0080919|+2.42994e18|
|100|5|0.373589|3497.923|.0001145/.0003282|−1.00645e19|
|100|15|0.178446|1670.798|.0001402/.0004424|−1.00634e19|
|158.8486302|5|0.387922|4699.415|.0001061/.0002275|−1.44880e19|
|158.8486302|15|0.190521|2308.032|.0001195/.0002982|−1.44871e19|

All six active cases dt100s; winds are conditional response, not actual IX weather. Current upper wind changes +31.05% from changing admissible layer cut; net TOA hardly differs (0.0061%), so agreement on integrated OLR does not determine dynamics. Current 5km cut dt50 changes RMS to .00009885/.00021244m/s (−6.80/−6.64%) and net−1.44803e19; timestep sensitivity persists. Current heat-only 600s (no horizontal solver) zero wind, s unchanged, interface shift −.63022…−.01453m; coupled −.63001…−.01422m. Heldout actual age137.125, different11km cut, 217s intervals71/71/71/4: wind.00001726/.00004339, no extrapolation. Three actual Q84 source-off controls for age0/100/current on 5km cut have exact bitwise endpoint parity with Q84.run, RMS<1e−14m/s across both layers; Ts/Td bitwise unchanged, zero net TOA. Total 12 archived runs and a separate local-pressure-ratio rest control.

Q95 uses strict Q89/Q13 actual dry spectral table (gas T120–320K and effective **individual layer midpoint** P .2–200mbar), and Q84 dynamics has narrower T155–310K guard. All actual opening/final stages in tested cases supported, current 5km 23.14254–113.51358mbar, current15km11.36604–101.73708; genesis15km .36739–5.78005. Counterexample genesis hypothetical +60km very thin upper is rejected because midpoint <.2mbar; no clamp or extrapolation. This is only numerical range coverage. Q13 uses approximate air/self broadening, missing CIA/line mixing, water/cloud/dust opacity, independent validation limited to modern dry reference. Current actual Q103 mix vs old fixed Q95 mix at same opening Ts/T isothermal OLR280.061281 vs280.061333, down LW114.961820 vs114.963198 W/m²; tiny difference there does not license a wrong composition or extrapolate to stratified climate. Genesis down16.059663 vs 15.918792. Table physically unvalidated for thick atmosphere; [Q89 primary benchmark](../Q-89/README.md) with LBL modern vs rejected 500hPa profile. No actual weather or mobile claim.

## Audit / next gate

322 independent long-double/output checks: canonical per-cell stock residual9.08e−17 relative, shared Pb discrepancy2.08e−12Pa, species global stock6.76e−17, layer mass1.62e−17, layer energy4.00e−17, independent total energy/TOA5.86e−17, absolute J1.52e−17, inertial energy incl torque4.93e−17, interface torque pair exactly zero. Original Q13 actual JS evaluated 36 cases with per-cell two-layer weights and actual composition; max parity3.98e−13 W/m², no optical clamp flags. Strict test rejects +60km upper case. Archives deterministic lossless; largest <800KB; source hashes and diagnostics results.json, verification.json. These tests are separate calculations/control code paths, not observations.

**GO:** bounded dry shadow input/heat operator now runs from actual canonical inventories at three sampled ages plus heldout, finite source and dynamic energy/torque separated, uncertainty in layer placement demonstrated. **NO-GO:** live IX, weather forecast, validated vertical profile/temperature/air-water source, independent dry tracer advection, physically identified ground energy, thick/stratified optics, full moist horizontal model, actual climate timescale/speed. Next decision: retain multiple physically bounded candidate vertical supports (do not pick one by prettiness), identify independent thermal profile/energy and water accessibility constraints, test coupled moist common-coordinate Q102, long runs and resolution/entropy before changing canon. No new resource or history changes.

Reproduce from repository root:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B docs/research/Q-109/model.py
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B docs/research/Q-109/verify.py

