# Q323 · Ordinary hero and the first Mars frame

Q322 kept the detailed map steady across the package handoff, but it started
its tests too late. Cold entry first displayed a baked *photograph of a globe*
with another longitude, while the normal labels were hidden. Switching to the
Viking canvas then changed the visible hemisphere. The outer viewport itself
did not move.

## What changes

The published HTML is the ordinary Q308 hero. It already contains the stage,
archive revision and clock policy for the **verified** release, its last observed
metrics, normal rotation caption, layer switch, crater buttons and the original
logo. No decorative “on the snapshot” mode is introduced. Data controls are
inert (including keyboard focus) until they are functional. Error, expired
horizon and clock-rollback states are deliberately different from live.

The initial globe is drawn into the same canvas that the active globe uses.
Its 640 × 320 overview texture is made from the catalog-verified Viking map at
build time. It replaces the differently oriented fixed poster; it is not an
extra network request. The small painter uses the same orthographic projection,
center, radius, albedo transform, directional illumination and shared solar
module as the detailed map. The original source image is fetched once. The
first camera longitude is retained even if a minute boundary passes before
the detailed image decodes. Sharpening is expected; switching hemispheres is
not. Climate stocks remain the previous verified observation until the package
is ready. No new planetary calculation, synthetic history or future scrub range
is added.

Only Q319's build recipe and release guard integrate this step. There are no
changes to the IX solver, scheduling, credentials, permissions or archive content.

## Verification

Run the existing Q319 production recipe with its pinned Playwright, Chromium
and esbuild. It now runs Q323's generated first-frame check before the existing
graph audit and Q323's browser test after the Q318/Q322 stages. To save local
screenshots and per-RAF telemetry when verifying an already staged release:

    node verify-first-frame.cjs STAGED_SITE PLAYWRIGHT_DIR CHROME_EXECUTABLE OUTPUT_DIR

The test starts at the real root route with the full module, raster JPEG and
active pointer independently withheld. It checks all required hero text and
geometry, one persistent canvas, a deliberately crossed minute boundary,
normal and reduced motion, actual rotation/keyboard interaction, rollback,
expired horizon, and a separate cold visit with a real wall clock and simulated
8 Mbit/s / 80 ms latency. The checked-in receipt describes a local replay of a
real published release, not evidence that these renderer changes were deployed.
