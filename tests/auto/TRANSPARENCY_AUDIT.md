# Transparency correctness and performance audit

Select a mode with `setTransparencyMode(mode)`, then call `render()`.

- `single` uses nearest-layer blending by default.
- `weighted` uses weighted blended OIT.
- `hybrid` peels the nearest layers and blends the remaining fragments by weight.
  Choose the number of layers with `setDepthPeelLayers(n)` (default 2, any positive safe integer).
- `exact` counts visible transparent fragments up front and peels every distinct
  surface depth. The hybrid layer setting has no effect on this mode.

`getEffectiveTransparencyMode()` reports the mode actually used after rendering.

## Correctness

- Explicit numeric opacity zero stays zero when collecting model materials.
  Invisible source materials do not prime depth and obscure visible objects.
- All multilayer modes draw animated per-atom alpha values of exactly one with
  opaque depth before accumulation. Fractional values remain in OIT. Cached
  alpha maxima avoid rescanning unchanged buffers and invalidate on upload.
- All multilayer modes use premultiplied scene color through meshes, labels,
  volumes, and antialiasing, followed by conversion for transparent canvas export.
  Floating labels join the scene before this final conversion. WebGL 2 fallback
  preserves this presentation across the failing frame and subsequent frames.
- Sprite blending and shared-context depth state are restored after weighted
  passes. Resolve textures retain linear filtering across target swaps.
- Hybrid and exact allocate two RGBA16F color targets and two DEPTH_COMPONENT32F depth
  targets only when transparent geometry is present. The depths alternate between
  passes, one color holds the current peel, and the other accumulates completed
  peels in front-to-back order. Storage is independent of the configured count.
  The private peel depth test selects the nearest remaining fragment even for
  custom meshes that set `depthTest: false`. The browser suite verifies that
  toggling this setting on a three-layer mesh preserves its sorted colors.
  Each layer needs one transparent geometry pass and one fullscreen accumulation
  pass. In hybrid mode the weighted passes exclude all peeled layers, and the final resolve
  composites the accumulated front over the remainder.
  A 0.99 front layer therefore attenuates all rear contributions to 1% without
  an opacity cutoff. Peel colors stay premultiplied and use half-float alpha.
- Exact counts fractional-alpha fragments that pass the same discard and
  opaque-depth checks as the peels. It sums unit contributions in the first
  RGBA16F peel target, then alternates between that target and a smaller R16F
  texture to find the maximum over 4×4 blocks, including partial edge blocks.
  One synchronous 1×1 readback gives a conservative pass count for the current
  view. The count is recomputed on each render with transparent geometry.
  At the half-float limit of 2,048 consecutive integers, the renderer peels a
  batch and counts again behind the last depth to avoid truncating deep scenes.
  It composites the completed peels directly over the scene. A fresh exact
  viewer skips weighted targets and both weighted passes.
- If a peeling target, shader, or count readback fails, the renderer discards
  partial peels and replays weighted rendering. Unsupported weighted capabilities or failed weighted
  resources/shaders fall back to single-layer depth priming and blending.
  Partial weighted sums are discarded. Per-atom geometry uses legacy sorting.
  Failed initialization is cached until an explicit mode request retries it.
- Fallback warns once per explicit request and fallback destination, naming the
  requested mode and failure reason. `getEffectiveTransparencyMode()` reports
  `weighted` or `single` while the requested mode stays `hybrid` or `exact`.

## Original single mode

The explicit-zero correction is intentional: invisible source materials should
not hide visible objects. Internal zero-opacity depth-prime clones for visible
translucent materials are retained.

Nonzero opacity retains the original shaders, depth primes, blending, per-atom
sorting, depth flags, outlines, and sprite order. Legacy squared material alpha
in several shaders and linear per-atom alpha remain unchanged. Existing
cross-model sorting and transparent-background color attenuation also remain.
Analytic straight-alpha export assertions apply to multilayer WebGL 2 rendering.
Single export tests check backward compatibility and visibility.

Default single rendering allocates no OIT targets, scans no alpha maxima, uploads
no weighted uniforms, and executes no additional GPU passes. Transparent-object
detection runs only for multilayer requests. Framebuffer sizes remain native.
The [single-only performance control](../perf/transparency-results/README.md#earlier-comparisons)
records identical pixels and draw workloads against the original implementation.
The [benchmark](../webgl/transparency-benchmark.cjs) supports all four modes.

## Render tests

All manual scenes are deterministic and local, with reference PNGs in
`tests/glcheck/reference-images`. Four galleries link single, weighted, and hybrid viewers.

| Scenario | Coverage |
| --- | --- |
| [testweightedtransparency.js](tests/testweightedtransparency.js) | Overlapping transparent shapes and sphere/stick opacity cases inspired by PR #866. |
| [testtransparencygrid.js](tests/testtransparencygrid.js) | Spheres, sticks, cartoons, VDW surfaces, custom shapes, and labels. |
| [testindividualopacity.js](tests/testindividualopacity.js) | Opacity sweeps through 0, .25, .5, .75, and 1 for spheres, half-bonds/caps, chains, separate line/cross models, triangles, and surfaces; animated alpha updates. |
| [testtransparentbackground.js](tests/testtransparentbackground.js) | Transparent canvases, individual spheres, shapes, embedded/floating translucent labels, and a separate HTML checkerboard. |
| [testvolumetrictransparency.js](tests/testvolumetrictransparency.js) | Synthetic linear-gradient volume containing a regular sphere grid with opacity varying by row. |
| [Nine PR #866 tests](RENDER_TEST_NOTES.md#pr-866-comparisons) | Single, hybrid, and exact views of spheres and sticks at 0.99 opacity, plus orange spheres at 0.3 in front of blue at 0.99. |
| [testdepthpeellayers.js](tests/testdepthpeellayers.js) | Linked hybrid views at 1, 2, 4, 8, and 16 peels with eight overlapping layers of spheres, per-half sticks, and cards. |
| [testexacttransparency.js](tests/testexacttransparency.js) | Linked hybrid at 2 peels, exact and hybrid at 16 peels with four overlapping PR #866 model copies. |
| [setDepthPeelLayers API example](../../src/GLViewer.ts) | Configurable hybrid layers; generated into all render harnesses. |
| [setTransparencyMode API example](../../src/GLViewer.ts) | Two overlapping transparent spheres with hybrid blending; generated into all render harnesses. |

The PR #866 fixtures use a local SDF molecule candidate; provenance and the
visually approximated palette/camera are documented in
[the render notes](RENDER_TEST_NOTES.md).

`npm run test:transparency:browser` runs five numerical browser suites:

- [weighted-transparency-browser.cjs](../webgl/weighted-transparency-browser.cjs):
  transmission, many layers, occlusion, exports, styles, shared grids, resize,
  mode changes, stable redraws, forced fallback, and warnings.
- [hybrid-transparency-browser.cjs](../webgl/hybrid-transparency-browser.cjs):
  calibrated source-over opacity sweeps, configurable exact layers, weighted remainder,
  adaptive fragment counts, complete peeling, one-pixel readback, odd-sized edges,
  mixed near-opaque layers, same-mesh layers, imposters/caps, transparent exports,
  grids, mode changes, resizing, repeat/order stability, and failure/recovery.
- [individual-opacity-browser.cjs](../webgl/individual-opacity-browser.cjs):
  individual opacity and updates, opaque transitions, bond halves/caps, multiple
  geometry groups, zero-opacity visibility, cartoons, and VDW surfaces.
- [transparent-background-browser.cjs](../webgl/transparent-background-browser.cjs):
  analytic multilayer RGBA, legacy single exports, labels, volumes, background
  alpha, antialiasing, shader failures, fallback, and recovery.
- [render-harness-browser.cjs](../webgl/render-harness-browser.cjs): sequential
  gallery cleanup, restored container/surface settings, disposed grids, round
  subsequent spheres, failure recovery, and duplicate/late callbacks.

## Limits

Sphere and stick styles support individual atom alpha, including half-bonds and
joint caps. Line/cross opacity is material/model-wide; cartoon tests vary it by
chain. Weighted blending approximates sorted transparency and can visibly mix
nearly opaque layers. Hybrid preserves the requested nearest distinct depth layers,
while deeper layers remain approximate. Exact peels all distinct surface depths.
Overlapping atoms, mesh front/back faces, and bond caps can consume several
layers within one model. Coincident fragments can increase the count, but share
one depth and retain depth-test tie ambiguity. A single pixel with many fragments
can force many passes for the entire viewport.
All multilayer modes omit transparent outlines. Volumetric raymarching composites separately after transparent meshes
and tests opaque depth; arbitrary transparent mesh/volume samples are not
interleaved. WebGL 1 fallback uses legacy presentation.

## Initial two-layer validation

The hybrid implementation is checked with numerical browser comparisons to
ordinary source-over blending, resource/failure unit tests, the existing single
and weighted suites, and all nine reference images. In the diagnostic red/blue
plane scene, hybrid opacity 0.99 renders RGB (243, 0, 2), versus weighted
(135, 0, 111); the opaque reference is (245, 0, 0). Hybrid at 0.999 matches the
opaque reference at 8-bit output precision.

Development/production builds, TypeScript, and documentation generation passed.
The full Jest suite passed 105 suites, 1,298 tests, and 35 snapshots, including
allocation, framebuffer, shader failure/retry, resize, reuse, and disposal checks.
Production browser checks passed the analytic hybrid cases, all three capability
backends, individual opacities across all modes, and 40 label/20 volume PNG cases.
The 0.99 foreground check explicitly requires a nonzero rear contribution, so an
artificial opaque cutoff cannot satisfy it.
All five production browser suites, including sequential gallery cleanup, passed.
All nine render-reference comparisons passed, with expected effective modes and
no fallback/browser/WebGL errors. All eight retained single/weighted gallery
panels are pixel-identical to their pre-hybrid references. The three PR #866
fixtures now select hybrid; their original opacities, colors, molecule, and camera
settings are preserved.

## Initial two-layer performance

The [three-mode benchmark](../perf/transparency-results/README.md#earlier-comparisons) uses
six overlapping models (4,908 atoms), spheres, sticks, cartoons, two computed
VDW surfaces, and twelve shapes at 800×600. Chromium/ANGLE SwiftShader completed
frames in median/p95 times of 80.00/89.77 ms for single, 123.35/204.40 ms for
weighted, and 262.30/350.88 ms for hybrid. Draw counts were 42, 47, and 89.
Hybrid adds 11.52 MB of peel targets to weighted's 7.68 MB at this resolution.
These are software-renderer measurements, not hardware GPU timing guarantees.

The [fresh single-only control](../perf/transparency-results/README.md#earlier-comparisons)
compares with the production bundle saved immediately before the hybrid changes.
Baseline/current median completed-frame times were 81.90/81.80 ms; pixels,
42 draws, 406,738 submitted triangles, and six shader programs matched exactly.
Neither viewer initialized weighted or hybrid resources. Paired round median
ratios ranged from 0.989 to 1.056; p95 timing was noisier. Together with the
unchanged shader and pass counts, this supports no observed median single-mode
regression on this scene. Bundle hashes and all samples are retained in the reports.

## Configurable layer validation

`setDepthPeelLayers()` and the `depthPeelLayers` viewer option default to 2.
The UI control is enabled in hybrid mode; scene/session export, renderer
recreation, and the `depthpeellayers` URL option preserve the setting. Values
must be positive safe integers. Changing the count reuses existing targets and
programs; single and weighted modes retain their previous passes and allocation.

Development/production builds, TypeScript, documentation, and all three render
harness generators passed. The full Jest run passed 105 suites, 1,343 tests,
and 35 snapshots. Eighteen renderer tests cover depth parity, framebuffer
feedback, resource reuse, accumulator clearing, unchanged other modes, and
allocation/shader fallback and recovery. Six API/UI suites passed 290 tests.

Production browser checks compare six known-color layers to analytic source-over
at 1, 2, 3, 4, 6, 8, and 16 peels, with background alpha 0, 0.35, and 1. Tests
also cover runtime count changes, independent 1/3/8-count shared viewers,
accumulator shader failure/retry, and constant texture/program allocations.
All five production browser suites passed, including individual atom opacity,
40 label/20 volume cases, and the sequential render-harness lifecycle.

All eleven transparency render-reference comparisons passed, including the new
linked 1/2/4/8/16 gallery and API example. The eight retained single/weighted
gallery cells are pixel-identical to their prior references. In the eight-layer
gallery, 8 and 16 peels produce identical scene pixels below the labels.

The previous nine reference images were retained. A fresh pre-change production
bundle reproduces the PR866 references exactly. Default-two-layer accumulation
introduces half-float rounding differences of at most one 8-bit channel level
before antialiasing. Adaptive antialiasing amplifies those differences at nine
isolated edge pixels across the three PR866 scenes (maximum 28 levels); average
channel differences remain below 0.005 levels. With antialiasing disabled while
retaining identical 800×800 resolution, all three scenes differ by at most one
level. The new references are only the layer-count gallery and setter example.

## Configurable layer performance

The [configurable benchmark](../perf/transparency-results/README.md#earlier-comparisons)
uses the same 4,908-atom scene at 800×600 on Chromium/ANGLE SwiftShader. Median
completed-frame times were 78.40 ms for single, 122.75 ms for weighted, and
210.45/276.90/411.95/669.85/1253.40 ms for hybrid at 1/2/4/8/16 layers.
Every count used 11.52 MB of hybrid targets plus 7.68 MB of weighted targets.

The pre-change fixed-two-layer bundle measured 261.40 ms versus 276.90 ms for
the configurable two-layer path. Paired-round median ratio was 1.058, ranging
1.028–1.101. The additional cost is two fullscreen accumulation draws; transparent
geometry is unchanged (89 to 91 total draws, four additional triangles).
The two hybrid images differ by at most one 8-bit channel level without AA.

Single baseline/current pixels and workloads match exactly: 42 draws and 406,738
triangles, with no optional targets initialized in either diagnostic. Baseline
median time was 77.05 ms versus current 78.40 ms; paired ratios ranged
0.994–1.075 and p95 varied substantially, so this does not establish a timing
regression. These software-renderer timings are not hardware GPU guarantees.

The configured hybrid count is a fixed pass budget. Empty later layers still execute.

## Exact mode validation

All 12 transparency render comparisons passed. The
[new gallery](../glcheck/reference-images/tests-glcheck-render-tests-testexacttransparency.html.png)
starts with 14 fragments at the busiest pixel. Exact selected 14 peels and
matched hybrid at 16 peels pixel-for-pixel below the captions. Hybrid at two
peels differed at 23,755 pixels. All 11 earlier cases matched fresh captures
from the production bundle saved before adding exact mode.

The full Jest run passed 105 suites, 1,361 tests and 35 snapshots. The generated
`testexacttransparency` Jest case passed separately. Mock WebGL tests cover
saturated 2,048-layer batches with zero or three remaining layers.
All five production browser suites passed, including calibrated source-over
comparisons, opaque occlusion, an odd viewport's final texel, grids, count
readback failure and recovery, individual opacity, 56 label cases and 28 volume
cases. Only exact mode performs the count readback.

## Exact mode performance

The [four-mode comparison](../perf/transparency-results/README.md#exact-mode) uses
the same 4,908-atom scene at 800×600. Chromium/ANGLE SwiftShader measured median
completed frames of 74.70 ms for single, 117.60 ms for weighted, 276.40 ms
for two-peel hybrid and 3723.70 ms for exact. Every measured exact frame
selected 53 peels and issued 1,197 draws. The single upfront readback took
80.45 ms at the median and 85.76 ms at p95, including waits for prior work.
These measurements are specific to this scene and software renderer.

Exact requested 11.52 MB of peel targets and a 60,000-byte reduction texture.
Its diagnostic frame allocated no weighted targets. The single baseline and
current single both used six programs, zero optional transparency targets,
42 draws and 406,738 triangles. Their exported images matched exactly.
