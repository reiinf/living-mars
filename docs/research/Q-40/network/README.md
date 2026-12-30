# Q40 — dynamic finite brine network (conditional numerical stand)

**GO for numerical counterexamples and integration experiments; NO-GO for IX or regional predictions.** Q38 separated thermal geometry and static hydraulic/contact factors. Q40 replaces the latter by evolving ice within a small explicit transport graph. This is not a calibrated pore-network, spatial Mars map, or physical permeability model.

## State and closures

Each finite compartment carries total water `w` (kg, liquid plus pure ice), total salt `s` (kg), conditional carbon inventory `D` (mol), thermochemical internal energy `E` (J), nominal void `V` (m³), dry solid heat capacity `C` (J/K), and dimensionless potential offset `z` (zero throughout the showcased runs). No infinite reservoirs or external source terms. In the network-only solver the carbon inventory is conserved, not generated; the common finite gas/water reservoir is a separate coupling layer.

Energy reference matches Q34/Q38: liquid water, salt, dry rock, and free CO₂ at 0°C; conditional solution reference −20,000 J/mol and 29 J/mol/K sensible heat:

`E=(C+4180 L+2100 I+850 s+29 D) T−334000 I−20000 D`.

Ice is bounded by water stock; pure-water latent plateau is exact. NaCl liquidus reused from Q32 within −15..0°C, all modeled salt rejected by pure ice. The phase solver rejects liquid molality >3 mol/kg (conditional chemistry support guard, **not** salt saturation/precipitation threshold). Dry/all-ice residues with salt or carbon are flagged as immobile bookkeeping inventories rather than asserted aqueous solutes. They retain the same nominal energy reference solely for bookkeeping; no physical solid-carbon mechanism is inferred. Rewetting which would require unsupported concentration is rejected, not assigned an invented precipitation law. Salt volume `s/2160` is a nominal additive-volume approximation, not an actual partial molar volume. `V−w/917−s/2160` reserves space for all water to freeze without overfilling.

For edge `i→j`, the sign follows `z+mobile liquid volume/V`. Hypothetical conductance is `G × min(a_i,a_j)^2`, with `a=max(0,1−I/(917 V f))` and `f` an assumed vulnerable throat-volume fraction. This does not resolve actual throat shape, direction-dependent ice distribution, pressure, capillary front or Darcy permeability. The potential is a dimensionless conservative mixing rule; it does not claim to solve mechanical energy or pressure work. The edge proposal is water mass, carrying upstream salt and mobile carbon in the proportions of the liquid inventory and matching liquid/salt/D energy. No ice is transported. Simultaneous sum of outbound proposals is capped by source liquid inventory; inbound volumes are independently capped by reserved destination void (outflow in the same step does not enlarge inbound allowance). The outgoing and incoming constraints share the same limited edge flux, so neither double-spending nor edge ordering creates matter. A hydraulic timestep guard rejects `dt sum(G) (1/1000+3 MW/2160)/V > 1/2` per node, using full unblocked G. For warm fixed-composition linear saturation, the unconstrained graph Laplacian is similar to a symmetric positive semidefinite matrix and Gershgorin discs bound its scaled eigenvalues within [0,1]; the Euler update cannot have sign-changing eigenmodes. This does not prove nonlinear freezing/concentration convergence; that is tested only on the stated cases. Pairwise solid/fluid heat exchange `dt K(T_i−T_j)` is equal and opposite, explicit with a timestep stability guard, and independent of blockage. There is no prescribed warming beyond the initial finite heat stock. No vapor, gas compression, carbonate precipitation, or Darcy calibration in this layer.

## Same initial stock and void, different graph

Two warm brine donors; four cold pores. Initial stock 6 kg total water, .06 kg salt, .002 mol D, 30 L nominal void, 60 kJ/K solid heat capacity; each cell nominal void 5 L. Initial equivalent porosity is identical because both the void and solid reference capacity are identical (no actual geometric porosity measured). Line and bypass have five equal nominal hydraulic edges and identical thermal graph; their geometry differs. Cut removes two links to isolate the target pair, but does not stop solid conduction. `none` is hydraulically closed with the same thermal network. All values hypothetical; hours are elapsed stand time.

| Graph | Target water, 1 h (kg) | Target water, 4 h (kg) | Target carbon at 4 h (mol) |
|---|---:|---:|---:|
| Line | 1.555493 | 2.092752 | .000780966 |
| Direct bypass | 3.150630 | 3.160387 | .001061395 |
| Cut | 0 | 0 | 0 |
| None | 0 | 0 | 0 |

The no-freeze line control delivers 1.99999993 kg at 4 h, less than the freezing line (2.09275 kg) by this conditional closure: mobile volume and freezing alter pressure-proxy redistribution and receiving capacity. **Not a physical claim that freezing enhances actual permeability.** Receiver water includes ice; D tracks carbon inventory, not species chemistry. Equal total porosity/stock alone does not determine target water or solute delivery. No claim is made that these graphs represent Mars.

A separate three-cell thaw test starts with 1.95 kg water and a frozen choke between finite warm donor and a large, finite warm solid. Aperture is zero at 15 min, target water/carbon both zero. First positive opening is 1395 s (15 s time resolution). After 4 h the choke has zero ice and aperture one, with .599854 kg target water and .000286389 mol target carbon. Thaw explicitly exhausts heat from finite initial stocks; there is no imposed boundary temperature or weather schedule. This is a closure counterexample, not an empirical reopening timescale.

## Verification

`verify.py` contains 20,566 assertions: analytical warm two-cell continuous exponential and exact explicit-discrete recurrence, halving error approximately first order; exact pure-water latent plateau; independent phase energy and salt liquidus reconstruction; joint multiple-source and multi-destination limiter, reordered edges and mirrored graph; direct oversized 1000s hydraulic-step refusal and monotone 100s relaxation; dry residual immobility and unsupported concentrated solution refusal; 36 seeded randomized networks ×30 steps with nonnegative phase/matter/capacity and energy checks; target cut; reopening; convergence. Largest random residuals: water 8.88e−16 kg, salt 4.16e−17 kg, D 8.67e−19 mol, energy 3.49e−10 J, independent phase root 1.83e−7 J. Scenario phase root <8e−7 J; mirrored trajectories max difference 4.44e−16. 4h line target at dt=60/30/15/7.5 s: 2.093801/2.092972/2.092752/2.092668 kg. Halving from 15 to 7.5 s shifts 0.000084 kg. These are numerical tests, not independent empirical validation.

Q25 and Q36 do not provide matched, time-resolved transport, ice topology, thermal state, saturation and chemistry for this finite multi-cell stand. Q25 carbonate/salt-freezing partition and Q36 dry-gas/CT measurements cannot serve as direct heldout calibration for a wet mobile brine network. No fit or heldout accuracy is claimed from those datasets. The empirical transfer barrier from Q38 still holds; realistic closure requires paired wet permeability, ice geometry, heat transfer and brine chemistry observations.

## API and reproduction

`Node(w,s,D,E,V,C,z=0.)`, `Edge(a,b,G,K,vulnerable=.1)`, `make(w,s,D,T,V,C,z=0.,freeze=True)`, `phase(node,freeze=True)`, `step(nodes,edges,dt,freeze=True) -> (new_nodes, diagnostics)`, `totals(nodes)`. Dataclasses are immutable, so the coupling layer can use `dataclasses.replace` with paired finite gas/condensed increments; phase provides void, liquid, temperature, mobile/immobile inventories and validation. The gas layer must debit gas enthalpy/stock when crediting nodes and apply the opposite for evaporation; all coupled transfers must obey donor inventory and receiver reserve, temperature/concentration guards, and no fabricated dry aqueous state. The network itself does not own those exchange kinetics.

Run from this directory (standard-library Python only, no downloads):

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python run.py
python verify.py
```

`results.json` contains scenario curves, phase/stock residuals, apertures and finite thaw. `verification.json` contains independent checks, analytic and convergence results. No other Q or live model file edited.
