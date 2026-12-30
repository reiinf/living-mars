# Q-38: finite pore topology counterexample

**Research only; no geographic IX inference.** Q-34 assumed an illustrative
complete neck closure at 1% occupation. Q-36 provided independent empirical
counterexamples. Here the cut size follows explicit finite network geometry,
rather than an invented occupation threshold.

A regular 6×6×6 lattice has 216 junctions (idealized zero volume) and 540
equal cylindrical tubes, total tube void 5 L. Tube length 0.1 m and radius
about 5.43 mm in a synthetic 0.5 m cube; this is NOT the Q-34 slab or a
reconstruction of sandstone/sand. Graph tube volumes are additive; junction
volumes are neglected. Identical remaining fraction q yields exactly 5q L
available and 5(1−q) L obstructed. No chemistry, phase conversion or flow
over time is simulated; identically assigned scalar water/salt/ice partitions
would preserve their totals. No mass supplied externally.

Boundary pressures normalized to 1 and 0 on opposing x faces with sealed
lateral boundaries. For an equal-length cylindrical residual lumen,
conductance proportional to a², where a is remaining tube area/volume fraction
(r⁴ law, one Newtonian continuum fluid, constant viscosity, laminar,
no slip). Kirchhoff equations solved only in components connected to both
boundaries; isolated or one-boundary components receive constant pressure.
Full G0=36/5. Relative geometry index only, not absolute gas/liquid permeability,
gas slip/confinement, multicompartment diffusion or geographic conductivity.

At identical q:
- Uniform: a=q for every tube, exact G/G0=q².
- Transverse baffle: distribute obstructing volume uniformly on one explicit
  x-layer cut before moving to next cuts. One cut has 36/540 = 6.6667% of original
  volume; when filled, spanning flow ceases. This fraction is graph-specific.
- Longitudinal corridors: preserve complete x lines first, then transverse
  bridges. This is a channelized limiting case, not an observed sandstone fabric.
- Random: equal total occupied/open volume, random whole tubes plus at most
  one partially open residual, reproducible seeds. A finite-size
  percolation control, not a population model.

Observable graph descriptors: total void, remaining area distribution,
orientation and spanning connectivity, volume of spanning component, restricted
planar minimum x-cut area (not the general graph minimum cut), shortest
face-to-face path, face-accessible volume, nonzero-flow volume, lumen interface
area. Spanning components include dead ends; nonzero flow uses 10⁻¹² cutoff.
Lumen surface ratio sums sqrt(a) for open cylindrical tubes; this is a geometric
interface proxy, NOT measured solid/liquid thermal contact when obstructions
occupy walls, nor heat capacity. Only bounded alternative contact geometries
are shared with the Q-38 conduction research.

| Open fraction q | uniform G/G0 | transverse | corridors | random connected /128 | random median G/G0 |
|---:|---:|---:|---:|---:|---:|
| .14 | .0196 | 0 | .416667 | 1 | 0 |
| .25 | .0625 | 0 | .75 | 62 | 0 |
| .30 | .09 | 0 | .888889 | 114 | .029906 |
| .50 | .25 | 0 | 1 | 128 | .258673 |
| .90 | .81 | 0 | 1 | 128 | .849696 |
| .95 | .9025 | .25 | 1 | 128 | .927686 |
| .99 | .9801 | .928663 | 1 | 128 | .984526 |

At q=.14, remaining liquid/open void is 0.7 L; closed void 4.3 L.
Uniform remaining lumen surface ratio .374166; longitudinal spanning
lumen surface .138889 (total .14032), transverse zero spanning area.
Exactly 15 complete x lines (75 tubes) plus one 0.6-full edge, 0.69444 L
spanning volume. Two connected endmembers differ >21× in geometry
conductance at identical volume; blocked pattern also exists. These
are constructed limiting cases, not probabilities for real pores.

## Empirical domain / heldout challenge

Q-36's primary [Gao & Lei 2024](https://doi.org/10.1029/2024GL111946)
micro-CT study of initially saturated Ottawa sand with KI solutions observed
connected liquid paths at q=.14 in some freezing protocols. Uniform and
corridor satisfy this minimal connected criterion; blocked does not, and
only 1/128 random seeds spans at q=.14. A universal 1%-occupation
complete-closure assumption cannot explain the specimen. This is not
segmentation of their archived CT voxels, nor calibration to real flow;
their geometry-derived permeability range 2×10⁻¹¹–3.7×10⁻¹⁰ m² was not
specifically paired to the .14 point. Nonliquid complement may include
drainable void, not directly measured ice volume.

Q-36's [Zhang et al 2019](https://doi.org/10.1007/s00603-019-02032-y),
Table 2: 12 paired dry N₂ permeability and relative porosity-loss observations
after mixed salt precipitation in confined terrestrial tight sandstone.
Use q=1−relative porosity loss as a conditional observational proxy only;
secondary cracking means this is not an actual reconstructed salt volume.
All 12 pairs preserved in the Q-36 archive. Six low initial-water cores are
the training split, six high held out. The broad deterministic envelope
contains both splits, but that is NOT predictive evidence: all heldout dry
permeability ratios are below uniform and below every one of the 48-seed
random samples; each transverse baffle predicts zero while every measured
ratio remains positive. No geometry selected using the holdout.

A separate challenge fits one latent localization alpha to the training
six only: a=(1−alpha)q+alpha*a_baffle, same finite open volume. Freeze
alpha, evaluate held-out six. Symmetric series solution cross-checked against
Kirchhoff for each paired observation. See results.json for exact trained
alpha and heldout MAE; alpha is not an independently measured descriptor.
This tests transfer among cores within the same terrestrial dry-gas dataset
only; does not justify transport to liquid, frozen KI sand, or Mars.

## Reproduction

From checkout root, with NumPy and SciPy:
```sh
OPENBLAS_NUM_THREADS=1 python docs/research/Q-38/topology/run.py
PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python docs/research/Q-38/topology/verify.py
```
No downloads. The result archive includes deterministic geometry descriptors,
128-seed percolation experiments, and 48-seed controls for each empirical pair.
Volume, analytical uniform/series/corridor, empty/full, Rayleigh monotone
opening, Kirchhoff inlet/outlet/internal and dissipation checks. No water
or gas transport dynamics are inferred; future coupling must obey finite
available fluid inventories and finite donors/receivers. No thermal contact
assumption is inferred from dry-gas geometry.

**Verdict:** no universal volume-only law proven. Need measured 3-D aperture,
directional connectivity and wall/contact distribution plus appropriate phase,
pressure and temperature before coupling to IX.
