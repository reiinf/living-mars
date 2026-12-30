# Q57 – actual finite gas path in the Q50/Q48 water–salt–phase network

GO bounded numerical benchmark; NO-GO measured pore geometry, regional pressure/flux prediction, open atmosphere, live IX. Q50's finite gas at each pore has local vapor equilibrium but no path between pockets. Q57 couples both actual operators through a finite gas-tube transfer of shared inert carrier and water vapor; no infinite boundary, no refilling. All initial stocks and energy references are from Q50/Q48. A third finite gas-only receiver is a vent scenario, not atmosphere or pressure reservoir.

## Source and closure

* [Hudson et al. 2007, JGR Planets, 10.1029/2006JE002815](https://doi.org/10.1029/2006JE002815), §2.2 paras 31–34, cites the Schwertz–Brow evaporation measurements and Wallace–Sagan free-gas expression D12=(0.1654 cm²/s)(T/273.15 K)^1.5(1013 mbar/P), converted SI without fitted factors. Direct CO2/H2O diffusion data discussed by Hudson span 291–373K at atmospheric pressure, so our cold free-gas coefficient is a conditional kinetic scaling, NOT measured cold gas-pair diffusivity. Hudson's primary low-temperature porous bead/simulant measurements at 300–6000Pa are effective coefficients combining geometry; they cannot identify this free tube, nor liquid flow. Example Table3 at ~260K and 2917Pa gives D'=1.13±.10 cm²/s in 40–70µm beads, not the free gas expression. §2.3 gives ~9µm water mean free path in dry CO2 at600Pa/200K; we use λ=9µm(T/200)(600/P) as approximate continuum screening scale, not a measured cutoff. Explicit Kn=λ/r≤.01, conservative radius convention; actual 600Pa would fail for .25mm tube. No Knudsen/slip model.
* [Evaluation of Local Gas Exchange in a Pulsating Respiratory Support Catheter, 2004 primary capillary pressure-flow test](https://pmc.ncbi.nlm.nih.gov/articles/PMC2002489/), Eq1 gives squared-pressure capillary flow relation with measured upstream/downstream pressure vs gas flow. Different gas, apparatus and pressures; no parameter transfer. Direct derivation: ideal gas c=p/(RT), locally Poiseuille Q=−πr⁴ dp/dx/(8μ). At negligible inertia, constant T and μ along a straight tube, molar flux q_n=−πr⁴ p dp/dx/(8μRT). Integration gives q_n=Nπr⁴(Pa²−Pb²)/(16μLRT). T is endpoint arithmetic mean used as approximate conduit temperature, μ constant scenario 1.4e−5 Pa s; no measured cold gas-mixture viscosity. Liquid throat μ remains separate Q48 conditional .004Pa s.
* Equimolar binary Fick diffusion in molar-average frame Jv=Nπr² D12 c(xv,a−xv,b)/L, Ji=−Jv. c=Pmean/(RTmean). At equal P/T this is independent of advection, local total moles fixed; under modest pressure/T gradients it is a bounded first approximation, omits barodiffusion, Soret, Dufour, wall adsorption. No claim exact multicomponent transport under nonisothermal/unequal pressures. Gas treated as CO2-like ideal inert with Q50 Cv=29 J/mol/K, not chemically reactive CO2. Radius/length/count are scenario geometry, not derived from liquid permeability or atmospheric density. Nominal Re≤1000, .05Re·2r≤L, Mach≤.1; pressure ratio≤1.2, |Tdiff|≤15K, vapor mol fraction≤.25, temperature 238.15–310K, r/L slender guard. These are engineering guards, not universal continuum proof.

## Finite gas and energy coupling

Q48 actual hydraulic+thermal+phase volume update first, adiabatic fixed-composition gas compression/expansion unchanged. Next each declared gas path is a finite paired transfer in already updated fixed gas voids (zero tube inventory/quasi-steady). Pressure flow carries upstream composition. Each species energy transferred is enthalpy h_i=u_i+RT (not merely internal energy): the flow work exits donor and enters receiver consistently. Fixed endpoint gas volume, no external pressure-volume work. U_i=n_i Cv_i T; U_v=n_v[U0+Cv_v(T−T0)] with Q50 liquid-at-0 reference, no duplicate latent heat. For equimolar diffusion, opposite-moving species each leave with their own upstream enthalpy; h_v−h_i signed energy transfer. Recover temperatures from finite new species moles/U; reject any negative inventory or unsupported state, no clipping. Pressure-flow update must not reverse pressure head; max debit .05 of upstream moles per step; diffusion must not overshoot mole-fraction equality or exceed finite species stocks. Subsequent Q50 local equilibrium exactly solves shared condensate/gas temperature, finite vapor/phase stock and energy. Both interface and gas path are operator-split; refine steps and reject unsupported bracket. Finite receiver may hold undersaturated dry vapor, or Q50 permitted ice/condensate; no external water/gas heat source. No gas spatial field, unmodeled wall/tube energy, separate kinetic energy negligible by low Mach, no explicit gas conduction, no adsorption. Advective energy deposited in receiver as enthalpy consistent with rigid control-volume first law; viscous dissipation is internal, not an added external source.

Q50 actual phase/aw branch −10..0°C,m≤3, Pc=0, hydrate/dry salt activity unsupported and rejected; pure ice separate −35..0°C; warm IX Valles/Hellas outside cold phase gauge, Olympus outside activity range. No attempt to mix Q44 warm energy gauges extrapolating Q46/Q48. A gas path disconnected by absent count is a deliberate no-op; actual ice geometry still controls hydraulic mobility, gas connectivity itself independently specified (not inferred from ice/solid or atmospheric pressure). Tests compare Q50 unmodified when no gas path.

## Finite benchmarks

Source W=1kg S=.04kg T−2°C; recipient W=.5kg S=.025kg T−7°C. 5L pores, substrate C=10000J/K each, Q48 liquid radius .4mm/length .1m; gas r=.25mm/L=.1m/count1; initially dry inert p10/9.5kPa unless stated. 900s dt15s. No external mass or heat.

| scenario | net liquid water source→recipient, g |
|---|---:|
| no gas path (Q50) | 2.070663 |
| cut gas path | 2.070663 |
| pressure advection + diffusion | .458594 |
| pressure only | .458582 |
| equimolar diffusion only | 2.070692 |
| both dt7.5s | .458262 |
| same dry head10/10kPa no gas path | .538243 |
| same dry head, both gas exchanges | .117493 |
| finite third receiver attached to source | −.170445 |
| finite third receiver disconnected | 2.070663 |

Open case gas path net advective transfer carrier .000630011 mol, H2O .0000312352 mol (~.563mg), diffusive H2O 2.14965e−8 mol (~.387µg), enthalpy7.779414J advection +.000753489J diffusion. Both final total pressures 10158.057 and10151.885Pa; partial H2O 516.059/338.297Pa. Gas pressure equalization suppresses liquid flow by ~77.85% relative sealed/no path. This is path and time dependent, no universal factor. Refinement changes net liquid −.0724%. Diffusion negligible *for this specific pressure-driven tube*, not proof of negligible diffusion in porous ground. The equal dry head case retains a small vapor pressure-driven flow (Q50 benchmark), which is largely diminished by gas path. 

Finite 30L third receiver (initial 9200Pa dry inert, −4°C, dry pure substrate C10000J/K) accepts .001888683 mol carrier and .000100113 mol H2O (~1.804mg) plus signed enthalpy23.6121J; final 9348.364Pa, Pv7.467886Pa, no condensed water (undersaturated). Source total pressure falls below other liquid pore: after 900s source9446.850Pa versus other9837.911Pa, net liquid direction reverses. This is finite receiver feedback, not atmosphere providing infinite imposed pressure. Third receiver cut exact no-path trajectory. No water added to world. 
Pure gas equal P/T two-tank control: differential mole fraction .04/.01 decays by equimolar paired flux, each total gas mole count and T constant to numerical precision. Independent discrete analytical difference (1−dt K(1/na+1/nb))^steps matches; net vapor from first only 2.58335e−8mol in600s. Dry 10/9.5kPa rigid tanks show pressure-driven finite flow, donor cools 268.15→266.3936K, receiver warms→269.3358K, independent enthalpy calculation matches each step.

## Reproduction and tests

From directory:
```
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python run.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python verify.py
```
3181 verification assertions: actual Q50 exact no-path nonzero-head step including thermal coupling, cut and mirrored full network exactly equal, signed reversed pair exactly opposite, refined results, actual archived phase/void/pressure/internal energy and global stocks, analytical equal-P/T binary diffusion, independently reconstructed 120-step dry compressible capillary gas enthalpy and temperature, finite receiver sign reversal, low-Kn/dt/head and Q50 concentration/temperature/Kelvin guard rejection. Maximum archived water residual 8.88e−16kg, salt4.16e−17kg, inert2.78e−17mol, total energy5.24e−10J; equilibrium vapor pressure7.96e−12Pa. Gas-only independent discrete diffusion contrast error2.43e−17; rigid pressure enthalpy flux error1.67e−16J, total U5.68e−14J. Archived full initial/final and selected snapshots. Q50/Q48 code imported unmodified; no IX change.
