# Render test notes for 3Dmol.js contributors

## Overview
Automated "render tests" come from every `@example` in JSDoc under `src/` and from
manual JavaScript scenarios in `tests/auto/tests`. Source discovery is recursive.
The generated HTML and JavaScript harness files are build outputs; edit the source
examples instead.

GitHub Actions executes these tests in two ways after pushes:
1. glcheck runs each test, exporting the canvas image, and comparing it to a reference image (located in tests/glcheck/reference-images)
2. jest runs the tests with coverage checking enabled.

The test files are pre-processed by python code to produce the actual test cases that will get executed by the test harnesses:
1. glcheck: `glcheck/generate_glcheck_render_tests.py` creates tests/glcheck/render-tests/*
2. jest: `jest/generate_jest_render_tests.py` creates tests/jest/render.test.js

glcheck uses Puppeteer to render the canvas, whereas jest uses jsdom.
This can lead to slight differences in test behavior.

## Running test suites
1. glcheck: `npm run glcheck`
2. jest coverage: `npm run cover`

## Running individual tests:
To run test `MYTEST`:
1. glcheck
```
npm run generate:glcheck
npx glcheck --config ./tests/glcheck/glcheck.config.json --only tests/glcheck/render-tests/MYTEST.html
```

2. jest
```
npm run generate:jest
npx jest --coverage --testNamePattern "MYTEST"
```

3. browser
If you set up a way to serve tests/auto/generate_test.cgi, you can view the render test results in the browser:
eg: https://3dmol.org/tests/auto/generate_test.cgi?test=testclick

Run `npm run generate:tests` before publishing the browser tests. It creates
`tests/auto/build.js` for the comparison harness and `tests/auto/examples.json`
for the single-example CGI. Deploy both generated files with the test pages;
they are build artifacts and are not committed. Regenerate them after editing
examples. With the manifest present, the CGI needs only Python 3, so Node and
TypeScript need not be available to the web server. A development checkout
without the manifest falls back to live extraction and requires those build
dependencies on the CGI process's PATH. Extraction errors produce an error page
and a traceback in the server log instead of a blank response.

## Multiple examples and deterministic scenes

Every `@example` in one JSDoc block is extracted independently. Keep the original
example first: its existing test name and reference image stay valid. Additional
examples receive ordinal suffixes (`_2`, `_3`, ...). Optional HTML captions appear
in documentation but are removed from the JavaScript. Only JSDoc margin stars are
removed; multiplication, exponentiation, strings, templates, and regular
expressions are preserved. The extraction regression tests run with the ordinary
Jest suite and exercise the browser, Jest, and glcheck generators.

Each scenario must initialize its own scene using the supplied `viewer`. Prefer
inline data or local fixtures to live downloads. End with one `viewer.render()`
after all required asynchronous work, using an async function or a completion
handler when necessary. Keep animations finite. Do not catch and ignore errors:
a completion flag alone cannot establish that the scene is correct.
The harness rewrites the exact call `viewer.render()` to signal completion;
use `viewer.render( )` for intermediate draws that must not finish the test.
The generators require Node and the installed TypeScript dependency in addition
to Python. Run `npm ci` before generating tests in a fresh checkout.

The manual embed scenarios can include `@data`, `@div`, and `@script` block-comment
directives to set up inline data, an embedded-viewer container, and a callback.
`embed_style_order.js` uses these to test inline XYZ loading, configuration
precedence, and lexicographic style suffixes without downloading a molecule.
The generated glcheck pages use the locally installed jQuery dependency.

For a new scenario, generate the glcheck pages and run glcheck with `--only`
pointing to that page and `--capture-missing true`. Inspect the new PNG under
`tests/glcheck/reference-images`, then rerun with capture disabled to verify it
matches. Commit the new image with the example; leave existing reference images
unchanged unless their expected behavior was deliberately changed and reviewed.

Run `npm run test:examples:browser` for the Python README grid export and real
viewer/UI lifecycle assertions. These checks run as part of `npm test`, use
local bundles and inline molecule data, and need Python 3 and Chromium through
Puppeteer. Existing surface cancellation and empty-selection unit tests provide
assertions that a single rendered image cannot establish.

Run `npm run test:transparency:browser` for the real-browser transparency
suites in `tests/webgl`: `weighted-transparency-browser.cjs`,
`hybrid-transparency-browser.cjs`, `individual-opacity-browser.cjs`, and
`transparent-background-browser.cjs`. They cover overlapping layers, opaque
occlusion, opacity endpoints, animated alpha updates, stable redraws, reversed
draw order, transparent PNGs, and the near-opaque sphere and double-bond/joint-cap
cases from PR #866. Hybrid tests check configurable exact transparent depth layers,
odd/even peel counts, runtime changes, target reuse, and the weighted tail.
Weighted and hybrid tests also check WebGL 1 and missing-float-target
fallback, warn-once diagnostics, resizing, and linked grids. Label and volume
tests check RGBA compositing on transparent and partially transparent backgrounds.
Exact mode tests also check the upfront count, changing overlap, complete peeling
without a weighted remainder, and the last pixel of an odd-sized viewport.
These checks run in `npm test` and use numeric pixel tolerances.

`tests/webgl/render-harness-browser.cjs` also runs the interactive comparison
harness through grid galleries and failing tests, followed by a single-viewer
control. Between tests the harness destroys all viewers, restores the original
container and surface-generation setting, and ignores duplicate completion
callbacks. Preview images keep their natural aspect ratio.
Run `npm run generate:tests` before running this browser suite directly.

Sixteen manual transparency render tests have glcheck reference images.

- `testweightedtransparency`: weighted spheres, sticks, and overlapping shapes.
- `testtransparencygrid`: linked single/weighted/hybrid viewers with identical
  scenes containing spheres, sticks, cartoons, molecular surfaces, and shapes.
  The intersecting VDW surfaces change depth order near their centers; hybrid
  rendering exposes that boundary as a polygon matching the surface mesh.
- `testindividualopacity`: linked three-mode opacity sweeps for spheres,
  individual stick halves/caps, per-chain cartoons, separate line/cross models,
  custom triangles, and computed VDW surfaces.
- `testtransparentbackground`: linked three-mode alpha-zero canvases containing
  individual spheres, overlapping shapes, and embedded/floating translucent
  labels. The HTML checkerboard is a viewing aid, not part of the exported PNG.
- `testvolumetrictransparency`: a synthetic linear-gradient volume surrounding
  a regular sphere grid, with a different per-atom opacity on each row, in all three
  linked modes.
- `testdepthpeellayers`: five linked hybrid viewers with 1, 2, 4, 8, and 16 exact
  layers. Each displays eight overlapping sphere imposters, sticks with individual
  half-bond opacities, and flat colored cards. The first panels expose the weighted
  remainder; eight and sixteen peels converge when all visible layers are captured.
- [`testexacttransparency`](tests/testexacttransparency.js) links hybrid at two
  peels, exact, and hybrid at sixteen peels. Four overlapping copies of the
  PR #866 fixture use per-atom sphere opacities of 0.3, 0.25, 0.99 and 0.99.
  In the initial view, exact selects fourteen peels and matches the sixteen-peel
  image below the captions.

### PR #866 comparisons

Each row recreates a scene from [PR #866](https://github.com/3dmol/3Dmol.js/pull/866).
Only the transparency mode changes across each row. The standalone JavaScript
tests use animated per-atom opacity and add the nearer orange model first.
Single-layer rendering shows the farther blue model in front where the models
overlap. Hybrid and exact preserve the orange foreground. The mixed-opacity
row makes the difference between hybrid and exact easiest to see.

| Scene (orange / blue opacity) | Single layer | Hybrid (2 peels) | Exact |
| --- | --- | --- | --- |
| Spheres (0.99 / 0.99) | [testsinglepr866spheres](tests/testsinglepr866spheres.js)<br>![single spheres](../glcheck/reference-images/tests-glcheck-render-tests-testsinglepr866spheres.html.png) | [testhybridpr866spheres](tests/testhybridpr866spheres.js)<br>![hybrid spheres](../glcheck/reference-images/tests-glcheck-render-tests-testhybridpr866spheres.html.png) | [testexactpr866spheres](tests/testexactpr866spheres.js)<br>![exact spheres](../glcheck/reference-images/tests-glcheck-render-tests-testexactpr866spheres.html.png) |
| Sticks (0.99 / 0.99) | [testsinglepr866sticks](tests/testsinglepr866sticks.js)<br>![single sticks](../glcheck/reference-images/tests-glcheck-render-tests-testsinglepr866sticks.html.png) | [testhybridpr866sticks](tests/testhybridpr866sticks.js)<br>![hybrid sticks](../glcheck/reference-images/tests-glcheck-render-tests-testhybridpr866sticks.html.png) | [testexactpr866sticks](tests/testexactpr866sticks.js)<br>![exact sticks](../glcheck/reference-images/tests-glcheck-render-tests-testexactpr866sticks.html.png) |
| Spheres (0.30 / 0.99) | [testsinglepr866mixed](tests/testsinglepr866mixed.js)<br>![single mixed](../glcheck/reference-images/tests-glcheck-render-tests-testsinglepr866mixed.html.png) | [testhybridpr866mixed](tests/testhybridpr866mixed.js)<br>![hybrid mixed](../glcheck/reference-images/tests-glcheck-render-tests-testhybridpr866mixed.html.png) | [testexactpr866mixed](tests/testexactpr866mixed.js)<br>![exact mixed](../glcheck/reference-images/tests-glcheck-render-tests-testexactpr866mixed.html.png) |

Open an interactive view with `tests/auto/generate_test.cgi?test=testexactpr866mixed`
on a CGI-enabled server. Substitute any name from the table. To run all nine,
use `npm run generate:glcheck` followed by
`npm run test:glcheck -- --only 'tests/glcheck/render-tests/test*pr866*.html'`.

Hybrid mode defaults to two exact transparent depth layers and uses weighted
blending for the remaining layers, preserving near-opaque foregrounds.
`setDepthPeelLayers(count)` changes the number of exact layers. Counts are positive
integers, independent of the number of molecules; no power-of-two restriction applies.

All nine load [the local SDF](data/pr866-overlap.sdf), an image-based molecule candidate copied
from the existing `data/v2000.mol`: its 23 heavy atoms, 24 bonds, formal charges,
stereochemical records, and coordinates are unchanged. Its visible topology
closely matches the figure, but the PR provides neither scene source nor a
molecule identifier, so this is not a verified identification. The PR specifies
orange/blue and the opacities; orange `0xf2b84b`, blue `0x3b92e6`, model offsets,
and camera settings are visual approximations. These tests use the harness's
standard viewer and completion callback; they do not create HTML/div fixtures.

### API examples and regression checks

The `setTransparencyMode` API example also generates the
`GLViewer_ts_setTransparencyMode` render test, showing overlapping hybrid
transparent spheres. The `setDepthPeelLayers` example generates
`GLViewer_ts_setDepthPeelLayers` and demonstrates selecting the layer count.

Adding exact mode preserved all eleven prior reference images and produced
identical pixels in fresh renders of those
scenarios. In `testdepthpeellayers`, the eight- and sixteen-peel scene pixels match
exactly (excluding their different captions). A fresh before/after comparison
of the three PR #866 scenes when introducing configurable hybrid layers found at
most one 8-bit channel level of change with
antialiasing disabled at the same resolution. With adaptive antialiasing enabled,
those small half-float rounding changes can alter a few edge-filter decisions.
The sequential harness also checks cleanup after the peel-count gallery by
rendering another round single-viewer sphere.

See [the transparency audit](TRANSPARENCY_AUDIT.md) for compatibility details,
test results, limitations, and measured performance. Run
`npm run benchmark:transparency -- --baseline /path/to/original/3Dmol-min.js --output /tmp/transparency-results`
to compare the same scene across all modes and an original single-mode bundle.
Add `--peel-layers 1,2,4,8,16` to measure each count separately. An optional
`--baseline-modes single,hybrid` also measures the supplied baseline's default
hybrid implementation, so the cost of refactoring two-layer compositing can be
compared directly. Peel counts affect only current hybrid conditions.
