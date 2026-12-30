# Independent source/physics review of Q39 balanced flat kernel

The new operator's local reference is computed from each evolving cell:
U_i=u_east/cosφ_i, A_i=(0.5 U_i²+Ω R U_i)/(Rgas T_i),
B_i=ln σ_i−A_i cos²φ_i. Face quadrature correction uses each adjacent
cell's reference separately and averages them into a common F, E and J
flux. Vertex identity construction is global mesh setup, not global state
rescaling. The public equilibrium helper is test-only; the stepping loop
never invokes it. Source subtraction for north momentum uses local
analytic equilibrium whose east velocity equals the local east component.
The integrator accepts only finite positive states, retries dt when needed,
and does not clip evolved atmosphere or wind. No silent global
mass/energy/absolute J rescale found in reviewed code.

This supports **well-balanced flat axisymmetric equilibrium**, not general
thermodynamic entropy stability or full Mars weather. The reference
quadrature correction is not demonstrated to form a globally entropy-stable
face flux for arbitrary states. The dry terrain branch explicitly delegates
to Q37; terrain angular-momentum stage ledger unavailable. Rotating
nonaxisymmetric perturbations, acoustic and forced tests establish limited
off-equilibrium response and conservation; they do not prove all perturbations
are stable. The moist extension is currently a separate sibling of Q37,
not coupled with the new well-balanced kernel. No evidence that this
fix improves the moist sibling's gradient-wind drift.

Passive tracer test: initial 0.001 + 0.0009 sin(4 z_unit) is axisymmetric and
should be exactly transported unchanged by the analytic solid-body zonal
wind on the continuum sphere. Shared donor face fluxes guarantee positivity
and mass conservation but smear the scalar on coarse triangles even when
dry flow is stationary exactly. Report concentration variance, weighted
mass ledger and maximum per-cell change distinctly. The benchmark does NOT
represent physical diffusion; lower variance here is numerical mixing.
