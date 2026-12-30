# Independent Q84 audit

11 archived initial/final pairs independently reconstructed with longdouble direct pressure-integrated mean z, U=(cp−R)Tσ+KE, G, E_rot, J_abs=σ[R(xu_y−yu_x)+ΩR²(x²+y²)], E_inertial=E_rot+ΩJ. Endpoint relative mass≤5.578e−16, E_rot≤1.260e−16, layer work≤1.325e−16, separate axial≤7.602e−17, inertial energy−Ωτ≤7.307e−17. Analytic no-pulse zi+Ψ/g span≤1.464e−11m. Heldout actual 1280 flat ±10m/s solid body600s/25: + drift low/high .025936/.026351m/s, − .024825/.024605, J rel≤1.323e−17/inertial≤1.364e−15. Actual initial 20m/s mass divergence via .1s step lower RMS flat320 .000522740→1280 .000481028kg/m²/s, MOLA .00846904→.01197420; upper flat .000310978→.000273555, MOLA .000188048→.000126908. Terrain flow is NOT steady continuity; flat 1h error is nonzero. GO bounded mechanics, NO-GO general equilibrium preserving.

Verified SHA256:
* experiment.py 9c84528f5e7b1ecb5d0e43450905c52f23959e624db0a0e106582aa776d8ff93
* results.json 85cc62eee0b6f8cc6a72a6300e2f6528294a7fe716ccc074a40b8b48ab81e442
* spatial-320.npz 8ce404a9da4a71361ca036c5d944c331bda019a6ba4862f6d435ab06852ef7b9
* spatial-1280.npz 451584ca85b01a3fc8e1a987a40b5eb9d51d47b650fe8eac10c094bc83b417a8
Independent root test [reproducible script](root-qa.py) and [results](root-qa.json) passed opposite rotation and pressure pulse.
