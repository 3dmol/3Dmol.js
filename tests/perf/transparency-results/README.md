# Transparency performance

Build with `npm run build:prod`, then run `npm run benchmark:transparency`.
The [benchmark](../../webgl/transparency-benchmark.cjs) writes a report, raw
samples and screenshots to `tests/perf/transparency-results/local/`. Use
`--output` to keep separate runs. The measurements below summarize past runs.

## Rotating protein and ligand on a hardware GPU

The [4CSV scene](../../auto/data/4csv.pdb) shows 1,968 kinase atoms as a cartoon,
37 imatinib atoms as sticks, and a protein solvent-excluded surface at 35% opacity.
The binding-pocket close-up restricts that
surface to protein atoms within 6 Å of imatinib and adds a ligand van der Waals
surface at 30% opacity. Both use local data and hide water.

Headless Chromium used ANGLE Vulkan on an NVIDIA GeForce GTX 1080 Ti.
The 800×600 CSS viewport at device pixel ratio 1 draws at 1600×1200 by default.
The native run sets `upscale: false`. Antialiasing and fog remain on in both.

**Completed frame times in milliseconds, median / 95th percentile**

| Mode | Whole protein, default | Whole protein, native | Pocket, default | Whole protein, direct canvas |
| --- | ---: | ---: | ---: | ---: |
| Single | 13.4 / 16.1 | 6.4 / 7.7 | 12.3 / 13.9 | 1.4 / 1.7 |
| Weighted | 13.5 / 17.8 | 6.4 / 8.0 | 12.7 / 14.4 | 1.7 / 3.7 |
| Hybrid, 2 peels | 15.0 / 22.0 | 7.2 / 9.5 | 13.6 / 15.6 | 2.3 / 2.5 |
| Exact | 22.0 / 31.7 | 10.1 / 15.2 | 15.35 / 18.0 | 5.4 / 6.3 |

Exact selected 10–16 peels for the whole protein at default resolution
(median 12), 10–14 at native resolution and 9–15 in the pocket. Each exact
frame read one pixel to obtain the count. The default whole-protein read took
1.6 ms at the median, including waits for previously submitted work. This time
is included in the table. At native resolution, 143 of 144 exact frames fit
within a 60 Hz frame budget (1/60 second), compared with 58 of 288 at default
resolution.

The default path transfers an OffscreenCanvas image to a visible bitmap canvas.
The direct control disabled OffscreenCanvas in the benchmark at the same
1600×1200 drawing resolution. The four initial PNGs matched the default path
byte-for-byte. The large timing difference makes canvas presentation worth
investigating on this browser. The control changes the whole presentation path
and does not isolate the cost of any individual API call.

### Measurement and reproduction

Each mode rotates through the same 36 orientations in 10° steps, four times per
run, with six warmups before each block. Mode order rotates across rounds.
The default whole-protein column pools two runs, giving 288 samples per mode. Each other column
has 144 samples. Exact round medians varied from 16.2 to 30.2 ms in the two
default runs despite identical counts at each angle. Only completed runs with
the requested mode and no WebGL errors are included. Some headless launches
lost their WebGL context during initial checks and were restarted.

Times include one rotation and redraw, GPU completion and a one-pixel
verification read. They exclude parsing, surface generation, mode changes,
shader warmup and the wait for requestAnimationFrame. These measurements
describe serial frame cost. Browser scheduling and display refresh also affect
visible frame rates.

Reproduce the default run with

```sh
npm run benchmark:transparency -- --backend vulkan --scene protein --width 800 --height 600 --rounds 4 --samples 36 --warmup 6 --output /tmp/3dmol-protein
```

For the other columns, add `--upscale false`, replace `--scene protein` with
`--scene pocket`, or add `--presentation direct`. Use separate output directories.
The Vulkan option rejects software fallback. The original benchmark defaults
to the dense scene and SwiftShader.

## Dense scene on a software renderer

The benchmark compares `single`, `weighted`, `hybrid`, and `exact` on an offline scene with six
molecular models (4,908 atoms), sphere and stick representations, two cartoons,
two computed VDW surfaces, and twelve custom shapes. It records frame timings,
draw counts, resource usage, and screenshots.

### Exact mode

The four-mode benchmark used an 800×600 viewport and
Chromium/ANGLE SwiftShader. Each mode has 18 measured frames across three rounds.

| Mode | Completed-frame median / p95 | Draws | Extra render targets |
| --- | ---: | ---: | ---: |
| single | 74.70 / 89.94 ms | 42 | 0 MB |
| weighted | 117.60 / 139.89 ms | 47 | 7.68 MB |
| hybrid, 2 peels | 276.40 / 333.05 ms | 91 | 19.20 MB |
| exact, 53 peels | 3723.70 / 4430.09 ms | 1,197 | 11.58 MB |

Exact found a maximum of 53 fragments at a pixel and submitted 10,187,192
triangles per frame. One 1×1 readback per frame took a median of 80.45 ms,
including waits for preceding work. The readback is part of the frame time.
The busiest pixel determines the pass count for the entire viewer.
These software-renderer timings can differ substantially on hardware GPUs.

The table shows the extra targets needed by each mode starting from a fresh
viewer. Switching modes on the same viewer retains previously allocated targets.
The baseline captured immediately before adding exact measured 76.20 ms for
single. Single, weighted and two-peel hybrid images matched the corresponding
images in the prior configurable-peel benchmark byte-for-byte.

## Earlier comparisons

The configurable-peel comparison measured the
same scene at 800×600 on Chromium/ANGLE SwiftShader (software rendering).

| Mode / peel count | Completed-frame median | Draws |
| --- | ---: | ---: |
| single | 78.40 ms | 42 |
| weighted | 122.75 ms | 47 |
| hybrid, 1 | 210.45 ms | 69 |
| hybrid, 2 | 276.90 ms | 91 |
| hybrid, 4 | 411.95 ms | 135 |
| hybrid, 8 | 669.85 ms | 223 |
| hybrid, 16 | 1253.40 ms | 399 |

All hybrid counts use the same 19.20 MB of extra render targets (7.68 MB weighted
plus 11.52 MB peeling). The previous fixed-two-layer bundle measured 261.40 ms;
configurable two-layer rendering measured about 6% slower in paired rounds
because it adds two fullscreen accumulation draws. Single pixels and draw counts
are identical; median times were 77.05 ms before and 78.40 ms after, with noisy
p95 timings. These measurements do not predict hardware GPU performance.

Hybrid executes the requested number of passes even when later layers are empty.
To reproduce the count sweep, use `--modes single,weighted,hybrid --peel-layers 1,2,4,8,16`.

The earlier fixed-two-layer hybrid comparison gave the following results.

| Mode | Completed-frame median / p95 | Draws |
| --- | ---: | ---: |
| single | 80.00 / 89.77 ms | 42 |
| weighted | 123.35 / 204.40 ms | 47 |
| hybrid | 262.30 / 350.88 ms | 89 |

Hybrid uses 19.20 MB of additional render targets, including weighted's 7.68 MB.
It trades two additional geometry passes for accurate compositing of the nearest
two transparent depth layers. Deeper layers remain approximate.

The fresh single-only hybrid control compares
against the production bundle saved immediately before hybrid was implemented.
Baseline/current median completed-frame times were 81.90/81.80 ms, with identical
pixels, 42 draws, 406,738 triangles, six shader programs, and no weighted or hybrid
resources. Timing tails varied; these measurements show no median slowdown and
do not predict hardware GPU performance. Reports include raw samples and hashes.

Run all four modes after building the production bundle.

```sh
npm run benchmark:transparency -- --current build/3Dmol-min.js --modes single,exact,weighted,hybrid --rounds 3 --warmup 3 --samples 6 --output /tmp/transparency-benchmark
```

The original single-only control used a baseline built from `c854444b`.
Neither viewer initialized weighted rendering. Original
and current single used identical pixels, 42 draws, 406,738 triangles, six shader
programs, and no OIT resources. Median completed-frame times were 80.05 ms and
79.00 ms respectively on Chromium/ANGLE SwiftShader. These historical software
renderer measurements are not hardware GPU performance guarantees.
