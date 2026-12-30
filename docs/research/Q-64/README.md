# Q64 — browser-compatible detailed surface-water kernel (typed JavaScript)

**GO** for the exact closed-grid fixed-step numerical port on measured Node.js/V8; **NO-GO** WebAssembly, tested browser or mobile performance, physical runoff prediction or IX update. No compiler toolchain (clang executable, wasm-ld, emcc, wat2wasm) found; libclang alone does not provide frontend/linker. Use typed JavaScript, available natively in modern browsers, without native binaries, build service, WASM or dependencies in the simulation. The actual browser executable could not be launched: installed Chromium wrapper points to missing /usr/lib/chromium/chromium; Playwright browser cache absent. Browser source and real click/cancel test harness provided, but no browser test claimed. Node worker_threads validates actual browser worker module outside a browser; no device/phone claim.

## Exact inherited physics and states

Unchanged Q58/Q48 paired backward-Euler 37-bisection face update, four disjoint ordered cardinal face colors, alternating sweep per step. Same ν=1.5e−6 m²/s, n=.0545, g=3.71 m/s², density 1000 kg/m³; no fitting or new closure. Head H=z+V/A, donor overtops actual neighboring bed, paired update bounded by finite source stock, equal-head limit, overtopping depletion and explicit flux limit. Same common endpoint ULP rounded transfer; JS binary64 spacing computed from exponent bits on verified little-endian host. No instantaneous pool, diagonals or remote teleport. The same Q52 exact maximum-head pruning retains 765 Valles and 569 Hellas faces. Validity mask, geometry, stock and basin mask copied and validated. Private typed arrays; input step/time/resource caps, finite state/geometry, shape and bounds, nonnegative stock, invalid cells, shared memory, callback ledger mutation and comparison guards. No raw native pointers. Public run result is a detached copy of retained initial state, and progress callback receives a copy of the row.

No source, rain, phase conversion, evaporation or infiltration in this specific inherited benchmark. Immobile mode preserves stock; no fake new liquid. Model is hydrostatic/quasi-steady friction, not calibrated true wave propagation. The Q52 1.01-capacity stocks of 23.762 million m³ Valles and 3.918 million Hellas are deliberate experiments, not IX geographical water. The crop edge is closed; Hellas runoff reaching edge does not imply onward path.

Actual MESA terrain inputs only: pack.py validates both exact archived Q52 NPZ SHA-256 values before producing disposable little-endian binaries (not committed). Header defines shape, dy and z/area/dx/initial/reference/mask arrays. Valles fixture 527179 bytes SHA 6c9fd0042d67b1906bd414dc3d6a14e2417d08fe9c78c73e710eb780d29545f9; Hellas 87584 bytes SHA 4814e582488095f4b745c1e185a796200ec54ee91d391b4e2771d70f8c20a039. Both Node direct runner and actual worker check fixture digest before solving.

## Measured exactness and cost

Node v24.24.0 / V8 13.6.233.17-node.66, one solver per run; 1 h at dt=.46875 s, 7680 fixed steps, actual Q52 reference cells.

| Site | Cells | Direct Node CPU wall (s) | Node worker solve (s) | Outside m³ | Unequal binary64 cells | Core typed-array bytes |
|---|---:|---:|---:|---:|---:|---:|---:|
| valles | 15931 | 9.327 | 8.413 | 3753.263173 | 0 | 560038 |
| hellas | 2640 | 7.423 | 7.924 | 135.886765 | 0 | 103440 |

Both full fields match Q52 checkpoint byte-for-byte, direct and worker; L1/L∞ and relative outside error zero. State SHA Valles d5854e4c08ffb3a711dddd0a260d78258d7c61a2854f3d17371136c82f7c294a; Hellas 06491f3169ecffb0781f1489d8dc0eed2ce88178d390c21cd046e4983236fa68. Maximum recorded compensated stock residual zero and PE residual 1.3821e−5 J (Hellas); summation rounding differs from Python but actual per-cell values identical. Root independently replayed full Node maps: 10.565/8.484 s and zero cell differences, demonstrating timing variation under load. Previous Q58 native measured 12.753/7.848 s in another run, so no claimed direct same-run speed ratio. Core bytes include owned z/A/initial/valid/mask/faces, run v and 3 counters only; exclude fixture file/buffer, transient color lists, JS engine, runtime and browser/UI.

| Site | Node worker end-to-end (s) | Main-thread 50 ms timer ticks | Max observed tick gap (ms) | Progress messages |
|---|---:|---:|---:|---:|
| valles | 8.581 | 169 | 92.905 | 7 |
| hellas | 8.029 | 158 | 109.196 | 7 |

Worker source executed unchanged via lightweight Node worker_threads self/fetch bridge, local allowlisted HTTP server only. Cancellation (terminate worker and start fresh), invalid site and corrupted fixture rejected as expected. Timer probes show separate execution in this Node process; gaps are not UI frame timing, and no browser or phone performance can be inferred. The real browser page uses separate module worker, progress/cancel buttons, worker identity guard, text results, and mobile-width viewport in Playwright harness (unexecuted due unavailable browser). No user-facing live entry/production changes.

2070 own assertions: 400 independently bracketed unequal-area scalar pairs and reflections; max normalized transfer discrepancy 7.421e−12, maximum paired mass residual 4.974e−14 m³, PE residual 3.374e−9 J, exact mirrors; synthetic dry/exact sill, two-sill cascade, separated perched recipient, inactive/immobile and diagonal missing-cell path. Adversarial fixture header/length, wrong dtype, NaN/negative/wrong-size stock, shared buffer, mask, finite geometry, controller resource/time limits, callback/pruning-result mutation, comparison invalid inputs and aggregate overflow.

## Reproduce

From Q64 directory with Python/NumPy, Node 24 (or equivalent modern V8):
```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python pack.py /tmp/q64-data
node node-run.mjs /tmp/q64-data node-results.json
node worker-run.mjs /tmp/q64-data worker-results.json
node verify.mjs verification.json
```

With a real Chromium and Playwright installed, run the exact click/cancel entry:
```sh
# CHROMIUM_EXECUTABLE=/path/to/chrome optional; no install attempted here
node browser-run.mjs /tmp/q64-data browser-results.json
```
Browser harness serves only local code and generated fixtures on a temporary loopback HTTP port, opens the supplied index page and clicks its buttons. Interactive entry can also be tested manually: copy index.html, page.mjs, worker.mjs, model.mjs to a fresh temporary directory, generate pack.py output into its data/ subdirectory, use python -m http.server 8765 --bind 127.0.0.1 in the fresh directory and open http://127.0.0.1:8765/ in a real browser. The browser uses native Web Crypto on a local secure context; no external service. No .wasm, compiled library or duplicate terrain shipped. Actual browser failure documented browser-status.json. Do not treat Node runtime as browser or mobile measurement.
