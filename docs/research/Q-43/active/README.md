# Q-43 active moisture transport: full face reconstruction

Research only, flat sphere. Not the canonical simulation, not observed Mars weather. This is a sibling of Q41/moist-core/coupled.py and uses the actual Q39 moist EOS/phase, mesh, balanced geometry and reference pressure force. The old Q41 method is the low control (piecewise constant composition, MUSCL for balance variables). No independent passive tracer trajectory.

## Formulation

The conserved state is `[σ, tangent momentum(3), E, W, V]`, with dry mass D=σ−W and ice I=W−V. At each cell, form the complete mass fraction partition c=(D,V,I)/σ. Use the existing Q39 local tangent least-squares geometry and reconstruct all three composition slopes using ONE cellwise limiter across faces and species, bounding each fraction by its own neighborhood extrema. A small inward multiplicative safety margin (16 machine eps) on the slope prevents exact-zero roundoff; no state clipping or global rescaling. Partition linear slopes sum to zero (up to roundoff), and actual face dry and ice fluxes are represented by residuals after checking their direct calculations. Reconstruct balance variables B,U,logT,residual velocity as in Q41. Face composition recomputes R*, C*, latent/reference contribution, acoustic speed, integrated pressure force and total energy. All actual common fluxes `[F,H,FW,FV,J,FD,FI]` are applied with opposite signs at adjoining cells. Geometry pressure source remains local as in Q41; full sphere integrated J has negligible numerical source residual on these tests. The Q39 phase projection changes only V at fixed σ,W,E and momentum. Same SSPRK2 phase/source weighting as Q41.

Important correction exposed by the exact-zero sharp front: initially reusing *cell* constituent fractions in Q41's local mass quadrature correction requested outgoing vapor from an empty cell when the neighboring reconstructed trace was zero (e.g. cell 0, outgoing 4.39e−11 kg/m²; cell 50, 1.16e−9 kg/m²). Updated scheme weights quadrature mass terms with the same reconstructed face fractions as numerical flux and applies corresponding sensible, latent and reference-energy correction. This is not a clip; common mass flux remains identical and the face energy-gauge term follows water flux exactly algebraically. Pressure work stays the local reference. Gross outgoing constituent guard rejects a step if finite stocks insufficient; exact zero with impossible sign fails closed rather than shrinking indefinitely.

The algorithm improves composition reconstruction; it is **not** identical to Q41's passive FCT scheme, nor a general guarantee of high-order accuracy, local maximum principle for concentration after full coupled update, positivity for arbitrary state, or discrete second law. Positivity/domain checked at every accepted stage, rejection reduces dt; no universal admissibility proof. Actual atmospheric circulation, cloud microphysics, real terrain and horizontal/vertical exchange are not established by this stand.

## Reproduction

From this directory, set `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1`.
- `python test.py > experiments.jsonl`: matched low/high, dry and constant composition vs original Q41, saturated and unsaturated sharp fronts including empty vapor and ice pools, smooth rotation, dt refinement, href gauge.
- `python long_test.py > long.jsonl`: longer common simulations and refinement norms.
- `test.py` independently reconstructs all conserved stage changes with np.add.at from actual flux ledgers and local J source, checks residual constituents/strict state; no reuse of numerical scatter implementation. All runs active phase, even when unsaturated.
- Smooth rotation is low-water unsaturated (`c_W=2e−6(1+0.85 x)`, nominal U=12 m/s,T=210 K); its analytic rotation reference is only approximate because moisture does affect EOS and velocity. Cloudy profile at T=188 K, W/σ=(0.005+0.004 x)/170. Zero-front case uses W/σ=1e−5 or exactly zero. Finite inventories; no imposed heat or exotic forcing.

## Short/medium controls (experiments.jsonl)

| Case | duration | variance retained low | high |
|---|---:|---:|---:|
| 80-cell unsaturated sharp | 7200 s | 56.52% | 78.07% |
| 80-cell cloudy | 7200 s | 73.09% | 89.20% |
| 80-cell exactly empty/active-cloud | 7200 s | 57.77% | 78.49% |
| 80-cell smooth | 1 sol | 1.68% | 84.91% |
| 320-cell smooth | 1 sol | 12.71% | 98.35% |
| 1280-cell smooth | 0.25 sol | 77.20% | 99.95% |

Dry and uniform-mixture low/high 80/3600 s state exactly equal to original Q41 (zero measured relative error). The independent ledger across 4940 actual Euler stages has maximum normalized local residual 4.48e−16; all published states nonnegative, finite and inside Q39's ice-only temperature domain. Saturation checks held. Energy reference shift +7 MJ/kg of water with all else unchanged resulted in max normalized state error 1.77e−11 upon shifting back. Full archive includes all ledgers, computational seconds and rejection counts. For 320/1 sol, 526 steps, low CPU ~3.80s, high ~4.14s in this shared executor (not a browser performance guarantee).

Important: variance retention alone is not proof of correct advection; long experiment additionally compares approximate rotating shape. Entropy QA separately reports frozen and phase-active limitations; no claim that this variant satisfies a general entropy inequality.

### Independent gauge/entropy challenge

The preceding +7 MJ/kg case is not a universal floating-point covariance bound. Independent `../entropy/audit_active.py` (seed 2026123043, +2312345.67 J/kg) found case10 frozen, 320 cells, 400 s, max normalized state difference 3.35402496e−7 (water and vapor absolute difference 3.35402496e−7 kg/m²; T difference 6.434e−8 K, velocity 7.175e−7 m/s, corrected E difference 1.00753 J/m² or 4.04e−8 normalized). Case0 had 7.975e−8 normalized momentum and W difference 6.703e−8 kg/m²; case4 W 6.853e−10. These are small in physical units for those finite states but materially above machine precision. Reconstruction/limiter sensitivity to ulps is a plausible cause, not a proven diagnosis. The energy-reference covariance is algebraic at the common face; no universal exact floating-point trajectory covariance claim. The constant-composition all-vapour entropy counterexample also persists at 1280/3600 s: −1.15656e−7 J/(kg·K), −1.15607e−7 with dt≤30 s. Therefore full moist entropy inequality remains NO-GO. See independent audit for details.

## Longer active runs (long.jsonl)

| Case | duration | variance low/high | approximate rotation L1 low/high | measured CPU seconds low/high |
|---|---:|---:|---:|---:|
| 320 | 3 sols | 0.20586% / 95.1971% | 8.12240e−7 / 1.91238e−8 (42.5× smaller) | 11.26 / 16.92 |
| 1280 | 1 sol | 35.5302% / 99.8002% | 3.42886e−7 / 1.94369e−9 (176.4× smaller) | 20.47 / 23.92 |

Temporal refinement of the same active 80-cell cloud case (3600 s): T RMS changes 1.39037e−7, 3.77759e−8, 9.05212e−9 K for successive cap pairs (120/60,60/30,30/15 s), ratios 3.68 and 4.17; water change 7.82743e−9, 1.97347e−9, 4.78759e−10 kg/m²; consistent with near second-order convergence in this test, not a proof for shocks. Independent local ledger across all short/long callbacks: 15492 Euler stages, maximum normalized residual 4.5743e−16. Maximum global residuals (total mass, water, dry, E, vapor phase ledger, absolute J): 7.76e−16,1.63e−15,7.76e−16,4.74e−15,1.63e−15,2.90e−16.

These controls increase confidence in the common transport operator, not in Mars climate. Long runs use very dilute all-vapour mixtures, so an energetic feedback test is separately supplied in the cloudy tests. Permanent atmospheric weather prediction, coupled vertical geometry and thermodynamic entropy constraints remain work, not a reason to alter IX now.
