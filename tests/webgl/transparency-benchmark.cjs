// Reproducible offline transparency benchmark. Build both bundles before running.
// node tests/webgl/transparency-benchmark.cjs --baseline /tmp/baseline/build/3Dmol-min.js
// --scene protein or pocket rotates 4CSV through a full turn per sample block.
// --backend vulkan requests hardware WebGL and rejects software fallbacks.
// Results include all raw samples, scene images, hardware details, and a Markdown report.
const assert = require('node:assert/strict');
const crypto = require('node:crypto');
const fs = require('node:fs');
const os = require('node:os');
const path = require('node:path');
const puppeteer = require('puppeteer');
const UPNG = require('upng-js');

const root = path.resolve(__dirname, '../..');
const args = Object.fromEntries(process.argv.slice(2).reduce((entries, value, index, values) => {
    if (value.startsWith('--')) entries.push([value.slice(2), values[index + 1]]);
    return entries;
}, []));
const options = {
    scene: args.scene || 'dense',
    backend: args.backend || 'swiftshader',
    upscale: args.upscale === undefined ? !!args.scene && args.scene !== 'dense' : args.upscale === 'true',
    current: path.resolve(args.current || path.join(root, 'build/3Dmol-min.js')),
    baseline: args.baseline && path.resolve(args.baseline),
    baselineModes: (args['baseline-modes'] || 'single').split(','),
    output: path.resolve(args.output || path.join(root, 'tests/perf/transparency-results/local')),
    presentation: args.presentation || 'bitmap', baselineRevision: args['baseline-revision'] || null,
    frameLoop: args['frame-loop'] || 'raf',
    modes: (args.modes || 'single,exact,weighted,hybrid').split(','),
    peelLayers: args['peel-layers'] === undefined ? null : args['peel-layers'].split(',').map(Number),
    width: Number(args.width || 800), height: Number(args.height || 600),
    rounds: Number(args.rounds || 8), samples: Number(args.samples || 16), warmup: Number(args.warmup || 10)
};
assert.ok(['dense', 'protein', 'pocket'].includes(options.scene), 'scene must be dense, protein or pocket');
assert.ok(['swiftshader', 'vulkan'].includes(options.backend), 'backend must be swiftshader or vulkan');
assert.ok(args.upscale === undefined || ['true', 'false'].includes(args.upscale), 'upscale must be true or false');
const rotating = options.scene !== 'dense';
assert.ok(['bitmap', 'direct'].includes(options.presentation), 'presentation must be bitmap or direct');
assert.ok(['raf', 'microtask'].includes(options.frameLoop), 'frame-loop must be raf or microtask');
assert.ok(options.modes.includes('single') && options.modes.every(mode => ['single', 'weighted', 'hybrid', 'exact'].includes(mode)) &&
    new Set(options.modes).size === options.modes.length, 'modes must include single and may include weighted,hybrid,exact without duplicates');
assert.ok(options.baselineModes.includes('single') && options.baselineModes.every(mode => ['single', 'hybrid'].includes(mode)) &&
    new Set(options.baselineModes).size === options.baselineModes.length, 'baseline-modes must include single and may include hybrid without duplicates');
assert.ok(args['baseline-modes'] === undefined || options.baseline, '--baseline-modes requires a baseline bundle');
const freshSingleOnly = options.modes.length === 1 && options.baselineModes.length === 1;
if (options.peelLayers !== null) {
    assert.ok(options.modes.includes('hybrid'), '--peel-layers requires hybrid in --modes');
    assert.ok(options.peelLayers.length && options.peelLayers.every(value => Number.isSafeInteger(value) && value > 0) &&
        new Set(options.peelLayers).size === options.peelLayers.length, '--peel-layers must contain distinct positive safe integers');
}
for (const key of ['width', 'height', 'rounds', 'samples', 'warmup']) {
    assert.ok(Number.isInteger(options[key]) && options[key] > 0, `${key} must be a positive integer`);
}
const fixture = rotating ? 'tests/auto/data/4csv.pdb' : 'tests/test_structs/1YCR.pdb';
const pdb = fs.readFileSync(path.join(root, fixture), 'utf8');
const hash = buffer => crypto.createHash('sha256').update(buffer).digest('hex');
const quantile = (values, p) => {
    const sorted = values.slice().sort((a, b) => a - b), index = (sorted.length - 1) * p;
    return sorted[Math.floor(index)] + (sorted[Math.ceil(index)] - sorted[Math.floor(index)]) * (index % 1);
};
function summarize(values) {
    if (!values.length) return null;
    return { count: values.length, median: quantile(values, 0.5), p95: quantile(values, 0.95), min: Math.min(...values), max: Math.max(...values) };
}
const fixed = value => value == null ? 'unavailable' : value.toFixed(2);
const shellQuote = value => "'" + value.replace(/'/g, "'\\''") + "'";

async function initialize(page, bundle) {
    await page.setViewport({ width: options.width, height: options.height, deviceScaleFactor: 1 });
    await page.setContent(`<style>body{margin:0}#viewer{position:relative;width:${options.width}px;height:${options.height}px}</style><div id="viewer"></div>`);
    // Direct canvas uses the renderer's existing non-OffscreenCanvas path. This
    // optional comparison separates command submission from bitmap presentation.
    if (options.presentation === 'direct') await page.evaluate(() => { window.OffscreenCanvas = undefined; });
    await page.addScriptTag({ path: bundle });
    return page.evaluate(async ({ pdb, fixture, width, height, scene, rotating, upscale }) => {
        $3Dmol.setSyncSurface(true);
        const viewer = $3Dmol.createViewer('viewer', {
            backgroundColor: '#f4f4f4', backgroundAlpha: 1, antialias: rotating, upscale,
            disableFog: !rotating, autoDestroy: false, transparencyMode: 'single'
        });
        const models = [];
        let atomicRepresentations = 0, stickAtoms = 0, cartoonAtoms = 0, bonds = 0;
        if (rotating) {
            const model = viewer.addModel(pdb, 'pdb');
            models.push(model);
            const protein = { hetflag: false }, ligand = { resn: 'STI' };
            const pocket = { ...protein, within: { distance: 6, sel: ligand } };
            cartoonAtoms = model.selectedAtoms(protein).length;
            const drug = model.selectedAtoms(ligand);
            stickAtoms = drug.length;
            bonds = drug.reduce((sum, atom) => sum + atom.bonds.length, 0) / 2;
            if (!cartoonAtoms || !stickAtoms) throw new Error('Expected a protein and bound ligand');
            model.setStyle({}, {});
            model.setStyle(protein, { cartoon: { color: '#427ca5' } });
            model.setStyle(ligand, { stick: { radius: 0.26, colorscheme: 'orangeCarbon' } });
            await viewer.addSurface('SES', { color: '#96bcd4', opacity: 0.35 },
                scene === 'pocket' ? pocket : protein, protein);
            if (scene === 'pocket') {
                await viewer.addSurface('VDW', { color: '#f0a930', opacity: 0.3 }, ligand);
            }
            viewer.zoomTo(scene === 'pocket' ? pocket : protein);
            viewer.zoom(0.9);
            viewer.rotate(30, 'z');
        } else {
            const offsets = [[-6, -2, -6], [5, 1, -2], [-1, -4, 3], [3, 4, 8], [0, 0, 0], [-4, 2, 5]];
            const colors = ['#c82d39', '#2475c8', '#26a56a', '#a256c7', '#777777', '#e7ad28'];
            for (let m = 0; m < offsets.length; m++) {
                const model = viewer.addModel(pdb, 'pdb'), atoms = model.selectedAtoms({});
                const center = atoms.reduce((sum, atom) => sum.map((value, axis) => value + atom[['x', 'y', 'z'][axis]]), [0, 0, 0]).map(value => value / atoms.length);
                for (const atom of atoms) for (let axis = 0; axis < 3; axis++) atom[['x', 'y', 'z'][axis]] += offsets[m][axis] - center[axis];
                if (m < 4) {
                    atomicRepresentations += atoms.length;
                    bonds += atoms.reduce((sum, atom) => sum + atom.bonds.length, 0) / 2;
                    if (m < 2) {
                        model.setOpacityAnimated(true);
                        for (let group = 0; group < 4; group++) {
                            const opacity = [0.25, 0.5, 0.75, 0.98][group];
                            model.setStyle({ index: atoms.filter(atom => atom.index % 4 === group).map(atom => atom.index) }, {
                                sphere: { radius: 0.68, opacity, color: colors[m] },
                                stick: { radius: 0.16, opacity, color: colors[m] }
                            });
                        }
                    } else {
                        model.setStyle({}, { sphere: { radius: 0.68, opacity: 0.55, color: colors[m] },
                            stick: { radius: 0.16, opacity: 0.55, color: colors[m] } });
                    }
                } else {
                    cartoonAtoms += atoms.length;
                    model.setStyle({}, { cartoon: { color: colors[m], opacity: m === 4 ? 1 : 0.45 } });
                }
                models.push(model);
            }
            for (const [model, color, opacity] of [[0, '#df7881', 0.25], [2, '#67bf9b', 0.35]]) {
                await viewer.addSurface($3Dmol.SurfaceType.VDW, { color, opacity }, { model });
            }
            for (let i = 0; i < 6; i++) {
                viewer.addSphere({ center: { x: (i % 3 - 1) * 9, y: (Math.floor(i / 3) - 0.5) * 10, z: (i - 2) * 4 },
                    radius: 5.2, color: colors[i], opacity: 0.2 + i * 0.09 });
            }
            for (let i = 0; i < 4; i++) {
                viewer.addCylinder({ start: { x: -17, y: -11 + i * 6, z: -8 + i * 4 },
                    end: { x: 17, y: 10 - i * 4, z: 9 - i * 3 }, radius: 0.9,
                    color: colors[i], opacity: 0.4, fromCap: 1, toCap: 1 });
            }
            for (const x of [-12, 12]) viewer.addSphere({ center: { x, y: -9, z: 4 }, radius: 2.2, color: '#777777' });
            viewer.setProjection('perspective');
            viewer.zoomTo(); viewer.rotate(18, 'y'); viewer.rotate(-10, 'x'); viewer.zoom(1.12);
            stickAtoms = atomicRepresentations;
        }
        viewer.render();
        const renderer = viewer.getRenderer(), gl = renderer.getContext();
        const timer = gl.getExtension('EXT_disjoint_timer_query_webgl2');
        const debug = gl.getExtension('WEBGL_debug_renderer_info');
        window.benchmark = { viewer, renderer, gl, timer, initialView: viewer.getView() };
        const shaderGroups = {};
        for (const record of viewer.scene.__webglObjects) {
            const id = record.object.material.shaderID;
            shaderGroups[id] = (shaderGroups[id] || 0) + 1;
        }
        return {
            device: { version: gl.getParameter(gl.VERSION), shadingLanguage: gl.getParameter(gl.SHADING_LANGUAGE_VERSION),
                vendor: gl.getParameter(debug ? debug.UNMASKED_VENDOR_WEBGL : gl.VENDOR),
                renderer: gl.getParameter(debug ? debug.UNMASKED_RENDERER_WEBGL : gl.RENDERER),
                timerQueryAvailable: !!timer, contextAttributes: gl.getContextAttributes(),
                presentation: renderer._bitmap ? 'bitmap' : 'direct',
                floatColorAttachments: !!gl.getExtension('EXT_color_buffer_float'),
                userAgent: navigator.userAgent, drawingBuffer: [gl.drawingBufferWidth, gl.drawingBufferHeight] },
            scene: { fixture, models: models.length,
                atoms: models.reduce((sum, model) => sum + model.selectedAtoms({}).length, 0),
                sphereAtoms: atomicRepresentations, stickAtoms, bonds, cartoonAtoms,
                molecularSurfaces: scene === 'protein' ? 1 : 2, customShapes: rotating ? 0 : 12, renderRecords: viewer.scene.__webglObjects.length,
                distinctGeometries: new Set(viewer.scene.__webglObjects.map(record => record.object.geometry.id)).size,
                perAtomAlphaRecords: viewer.scene.__webglObjects.filter(record => record.object.geometry.alpha).length,
                shaderGroups, camera: viewer.getView(), viewport: [width, height],
                antialias: rotating, upscale, ambientOcclusion: false, fog: rotating }
        };
    }, { pdb, fixture, width: options.width, height: options.height, scene: options.scene, rotating, upscale: options.upscale });
}

async function sample(page, mode, warmup, count, peelLayers) {
    // Baseline/current use separate realms. Equalize visibility/compositor
    // scheduling instead of comparing a foreground tab with a background tab.
    await page.bringToFront();
    return page.evaluate(async ({ mode, warmup, count, frameLoop, peelLayers, rotating }) => {
        const { viewer, renderer, gl, timer, initialView } = window.benchmark;
        if (viewer.setTransparencyMode) viewer.setTransparencyMode(mode);
        else if (mode !== 'single') throw new Error('The baseline only supports single-layer transparency');
        if (peelLayers !== undefined) {
            if (!viewer.setDepthPeelLayers) throw new Error('The bundle does not support configurable depth peeling');
            viewer.setDepthPeelLayers(peelLayers);
            if (viewer.getDepthPeelLayers() !== peelLayers) throw new Error('Requested depth peel count was not applied');
        }
        // rotate() draws synchronously. Restore the same starting orientation
        // for every mode and round, with setup and mode changes outside timing.
        if (rotating) viewer.setView(initialView, true);
        const draw = () => renderer.render(viewer.scene, viewer.camera);
        const pixel = new Uint8Array(4);
        const readback = () => gl.readPixels(0, 0, 1, 1, gl.RGBA, gl.UNSIGNED_BYTE, pixel);
        const nextFrame = () => frameLoop === 'raf' ? new Promise(resolve => requestAnimationFrame(resolve)) : Promise.resolve();
        for (let i = 0; i < warmup; i++) { await nextFrame(); draw(); gl.finish(); readback(); }
        const expected = viewer.getEffectiveTransparencyMode?.() || 'single';
        if (expected !== mode) throw new Error(`Requested ${mode}, got ${expected}; this is not a measurement of the requested mode`);
        const samples = [], queries = [];
        gl.finish(); readback();
        // Time only the renderer's count readback. The benchmark's own final
        // one-pixel read drains the frame separately and uses UNSIGNED_BYTE.
        const originalRead = gl.readPixels;
        let countReads, countReadMs;
        if (mode === 'exact') gl.readPixels = function (...args) {
            if (!countReads || args[2] !== 1 || args[3] !== 1 || args[5] !== gl.FLOAT) return originalRead.apply(this, args);
            const before = performance.now();
            originalRead.apply(this, args);
            countReadMs += performance.now() - before;
            countReads.push(args[6][0]);
        };
        for (let i = 0; i < count; i++) {
            // Yield to normal browser presentation/GC work between frames.
            // Microtask-only loops are retained as an explicit diagnostic option.
            await nextFrame();
            if (mode === 'exact') { countReads = []; countReadMs = 0; }
            const query = timer && gl.createQuery();
            if (query) gl.beginQuery(timer.TIME_ELAPSED_EXT, query);
            const start = performance.now();
            if (rotating) viewer.rotate(360 / count, 'y');
            else draw();
            const submitted = performance.now();
            if (query) gl.endQuery(timer.TIME_ELAPSED_EXT);
            gl.finish();
            const finished = performance.now();
            // Some Chromium/backend combinations return from finish before the
            // command buffer has visibly drained. A synchronous readback makes
            // that cost observable instead of calling submission time GPU time.
            readback();
            const drained = performance.now();
            const frame = { submitMs: submitted - start, finishMs: finished - start, drainedMs: drained - start };
            if (gl.isContextLost()) throw new Error('Lost WebGL context during timed frame');
            if ((viewer.getEffectiveTransparencyMode?.() || 'single') !== mode) throw new Error('Unexpected transparency fallback');
            if (rotating) frame.angle = (i + 1) * 360 / count;
            if (mode === 'exact') {
                const peels = renderer._hybridLayer;
                if (countReads.length !== 1 || countReads[0] !== peels) throw new Error('Expected one count matching executed peels');
                Object.assign(frame, { countReads, countReadMs, peels });
                countReads = null;
            }
            samples.push(frame);
            if (query) queries.push({ query, sample: samples[samples.length - 1] });
            // Retire temporary renderer materials before queuing the next frame.
            await Promise.resolve();
        }
        if (mode === 'exact') gl.readPixels = originalRead;
        let disjoint = false;
        for (let attempt = 0; queries.length && attempt < 100; attempt++) {
            await new Promise(resolve => setTimeout(resolve, 1));
            disjoint ||= !!gl.getParameter(timer.GPU_DISJOINT_EXT);
            for (let i = queries.length - 1; i >= 0; i--) {
                const { query, sample } = queries[i];
                if (gl.getQueryParameter(query, gl.QUERY_RESULT_AVAILABLE)) {
                    sample.gpuMs = gl.getQueryParameter(query, gl.QUERY_RESULT) / 1e6;
                    gl.deleteQuery(query); queries.splice(i, 1);
                }
            }
        }
        for (const { query } of queries) gl.deleteQuery(query);
        if (disjoint) for (const sample of samples) delete sample.gpuMs;
        return { mode, samples, visibilityState: document.visibilityState,
            timerDisjoint: disjoint, timerUnavailableSamples: samples.filter(sample => sample.gpuMs === undefined).length,
            glError: gl.getError() };
    }, { mode, warmup, count, frameLoop: options.frameLoop, peelLayers, rotating });
}

async function diagnose(page, mode, peelLayers) {
    await sample(page, mode, options.warmup, 1, peelLayers);
    return page.evaluate(() => {
        const { viewer, renderer, gl } = window.benchmark;
        const calls = { total: 0, indexed: 0, arrays: 0, instanced: 0, triangles: 0, lines: 0, points: 0 };
        const originals = {};
        for (const name of ['drawElements', 'drawArrays', 'drawElementsInstanced', 'drawArraysInstanced']) {
            if (!gl[name]) continue;
            originals[name] = gl[name];
            gl[name] = function (...args) {
                const indexed = name.includes('Elements'), instances = name.includes('Instanced') ? args[indexed ? 4 : 3] : 1;
                const vertices = args[indexed ? 1 : 2] * instances;
                calls.total++; calls[indexed ? 'indexed' : 'arrays']++;
                if (instances !== 1) calls.instanced++;
                if (args[0] === gl.TRIANGLES) calls.triangles += vertices / 3;
                else if (args[0] === gl.LINES) calls.lines += vertices / 2;
                else if (args[0] === gl.POINTS) calls.points += vertices;
                return originals[name].apply(this, args);
            };
        }
        try { renderer.render(viewer.scene, viewer.camera); gl.finish(); }
        finally { for (const [name, original] of Object.entries(originals)) gl[name] = original; }
        const canvas = document.createElement('canvas'), source = viewer.getCanvas();
        canvas.width = source.width; canvas.height = source.height;
        canvas.getContext('2d').drawImage(source, 0, 0);
        return { calls, shaderPrograms: renderer.info.memory.programs,
            oitInitialized: !!(renderer._oitFramebuffer || renderer._oitAccumTexture || renderer._oitRevealTexture || renderer._oitCompositeTexture),
            rendererInfo: { ...renderer.info.render }, image: canvas.toDataURL('image/png'),
            effectiveMode: viewer.getEffectiveTransparencyMode?.() || 'single',
            depthPeelLayers: viewer.getDepthPeelLayers?.() ?? null,
            extraOitTargetBytes: renderer._oitFramebuffer ? renderer._oitWidth * renderer._oitHeight * 16 : 0,
            extraHybridTargetBytes: renderer._hybridFramebuffer ? renderer._hybridWidth * renderer._hybridHeight * 24 : 0,
            extraReductionTargetBytes: renderer._exactReductionTexture ?
                2 * Math.ceil(renderer._hybridWidth / 4) * Math.ceil(renderer._hybridHeight / 4) : 0,
            exactPeels: viewer.getEffectiveTransparencyMode?.() === 'exact' ? renderer._hybridLayer : null,
            hybridInitialized: !!renderer._hybridFramebuffer,
            glError: gl.getError() };
    });
}

function pixelComparison(left, right) {
    const a = UPNG.decode(left.buffer.slice(left.byteOffset, left.byteOffset + left.byteLength));
    const b = UPNG.decode(right.buffer.slice(right.byteOffset, right.byteOffset + right.byteLength));
    assert.equal(a.width, b.width); assert.equal(a.height, b.height);
    const x = new Uint8Array(UPNG.toRGBA8(a)[0]), y = new Uint8Array(UPNG.toRGBA8(b)[0]);
    let changedChannels = 0, changedPixels = 0, sum = 0, max = 0;
    for (let i = 0; i < x.length; i += 4) {
        let changed = false;
        for (let c = 0; c < 4; c++) { const delta = Math.abs(x[i + c] - y[i + c]);
            if (delta) { changedChannels++; changed = true; } sum += delta; max = Math.max(max, delta); }
        if (changed) changedPixels++;
    }
    return { width: a.width, height: a.height, changedPixels, changedChannels, maxChannelDifference: max,
        meanAbsoluteChannelDifference: sum / x.length, identical: changedPixels === 0 };
}

(async () => {
    fs.mkdirSync(options.output, { recursive: true });
    const hardware = options.backend === 'vulkan';
    const launchArgs = hardware ? ['--no-sandbox', '--enable-gpu', '--use-gl=angle', '--use-angle=vulkan',
        '--enable-features=Vulkan', '--disable-vulkan-surface', '--disable-software-rasterizer', '--ignore-gpu-blocklist']
        : ['--no-sandbox', '--enable-unsafe-swiftshader'];
    const env = { ...process.env };
    if (hardware) delete env.DISPLAY;
    const browser = await puppeteer.launch({ headless: true, args: launchArgs, env });
    const pages = [], errors = [];
    const watchErrors = page => {
        page.on('pageerror', error => errors.push(error.message));
        page.on('console', message => { if (message.type() === 'error') errors.push(message.text()); });
    };
    const result = { timestamp: new Date().toISOString(), options, benchmarkSha256: hash(fs.readFileSync(__filename)),
        fixtureSha256: hash(Buffer.from(pdb)), host: { platform: os.platform(), arch: os.arch(),
        cpus: os.cpus().length, cpuModel: os.cpus()[0]?.model, totalMemoryBytes: os.totalmem(), node: process.version },
        browserVersion: await browser.version(), launchArgs, bundles: {}, conditions: {}, schedule: [] };
    try {
        const current = await browser.newPage(); pages.push(current);
        watchErrors(current);
        console.log(`Constructing ${options.scene} scene from ${fixture}...`);
        const currentInfo = await initialize(current, options.current);
        console.log(currentInfo.device.renderer, currentInfo.device.drawingBuffer);
        if (hardware) {
            assert.match(currentInfo.device.renderer, /vulkan/i);
            assert.doesNotMatch(currentInfo.device.renderer, /swiftshader|llvmpipe|lavapipe|software/i);
        }
        result.bundles.current = { sha256: hash(fs.readFileSync(options.current)), ...currentInfo };
        const conditions = options.modes.flatMap(mode => mode === 'hybrid' && options.peelLayers !== null
            ? options.peelLayers.map(peelLayers => ({ id: 'current-hybrid-' + peelLayers, page: current, mode, peelLayers }))
            : [{ id: 'current-' + mode, page: current, mode }]);
        if (options.baseline) {
            const baseline = await browser.newPage(); pages.push(baseline);
            watchErrors(baseline);
            console.log('Constructing identical baseline scene...');
            result.bundles.baseline = { sha256: hash(fs.readFileSync(options.baseline)), ...await initialize(baseline, options.baseline) };
            assert.deepEqual(result.bundles.baseline.scene, currentInfo.scene, 'Baseline and current scenes must match');
            conditions.unshift(...options.baselineModes.map(mode => ({ id: 'baseline-' + mode, page: baseline, mode })));
        }
        const images = {};
        for (const condition of conditions) {
            const details = await diagnose(condition.page, condition.mode, condition.peelLayers);
            assert.equal(details.glError, 0);
            assert.equal(details.effectiveMode, condition.mode);
            assert.ok(details.calls.total > 0, 'Frame submitted no draws');
            if (freshSingleOnly) {
                assert.equal(details.oitInitialized, false, 'A fresh single-mode viewer must not initialize OIT resources');
                assert.equal(details.extraOitTargetBytes, 0);
                assert.equal(details.hybridInitialized, false);
                assert.equal(details.extraHybridTargetBytes, 0);
                assert.equal(details.extraReductionTargetBytes, 0);
            }
            if (condition.mode === 'exact') {
                assert.ok(details.exactPeels > 0 && details.extraReductionTargetBytes > 0);
                console.log(`Count pass selected ${details.exactPeels} peels`);
            }
            const image = Buffer.from(details.image.split(',')[1], 'base64');
            images[condition.id] = image;
            fs.writeFileSync(path.join(options.output, condition.id + '.png'), image);
            delete details.image;
            result.conditions[condition.id] = { mode: condition.mode, ...details, rounds: [], samples: [] };
            console.log(`${condition.id}: ${details.calls.total} draws, ${details.calls.triangles} submitted triangles`);
        }
        if (images['baseline-single']) {
            result.singlePixelComparison = pixelComparison(images['baseline-single'], images['current-single']);
            if (freshSingleOnly) {
                assert.deepEqual(result.conditions['baseline-single'].calls, result.conditions['current-single'].calls);
                assert.equal(result.conditions['baseline-single'].shaderPrograms, result.conditions['current-single'].shaderPrograms);
                assert.equal(result.singlePixelComparison.identical, true);
            }
        }
        // Rotate all conditions, including the baseline, so temperature, clocks,
        // driver caching and background load do not always favor the same mode.
        for (let round = 0; round < options.rounds; round++) {
            const order = conditions.map((_, i) => conditions[(i + round) % conditions.length]);
            result.schedule.push(order.map(condition => condition.id));
            for (const condition of order) {
                const measured = await sample(condition.page, condition.mode, options.warmup, options.samples, condition.peelLayers);
                assert.equal(measured.glError, 0);
                assert.equal(measured.visibilityState, 'visible');
                const entry = result.conditions[condition.id];
                if (condition.mode === 'exact' && !rotating) {
                    for (const frame of measured.samples) assert.deepEqual(frame.countReads, [entry.exactPeels],
                        'The fixed benchmark scene should need one stable readback per exact frame');
                }
                entry.rounds.push({ round: round + 1, submitMs: summarize(measured.samples.map(sample => sample.submitMs)),
                    finishMs: summarize(measured.samples.map(sample => sample.finishMs)),
                    drainedMs: summarize(measured.samples.map(sample => sample.drainedMs)),
                    gpuMs: summarize(measured.samples.flatMap(sample => sample.gpuMs === undefined ? [] : [sample.gpuMs])),
                    timerDisjoint: measured.timerDisjoint });
                entry.samples.push(...measured.samples.map(sample => ({ round: round + 1, ...sample })));
                console.log(`round ${round + 1}/${options.rounds} ${condition.id}: submit ${fixed(entry.rounds.at(-1).submitMs.median)} ms; drained ${fixed(entry.rounds.at(-1).drainedMs.median)} ms`);
            }
        }
        for (const entry of Object.values(result.conditions)) {
            entry.submitMs = summarize(entry.samples.map(sample => sample.submitMs));
            entry.finishMs = summarize(entry.samples.map(sample => sample.finishMs));
            entry.drainedMs = summarize(entry.samples.map(sample => sample.drainedMs));
            if (entry.mode === 'exact') {
                entry.countReadMs = summarize(entry.samples.map(sample => sample.countReadMs));
                entry.peelCounts = summarize(entry.samples.map(sample => sample.peels));
            }
            entry.gpuMs = summarize(entry.samples.flatMap(sample => sample.gpuMs === undefined ? [] : [sample.gpuMs]));
        }
        result.comparisons = {};
        for (const [name, entry] of Object.entries(result.conditions)) {
            const reference = result.conditions[name === 'current-single' && options.baseline ? 'baseline-single' : 'current-single'];
            const ratios = entry.rounds.map((round, i) => round.drainedMs.median / reference.rounds[i].drainedMs.median);
            result.comparisons[name] = { reference: name === 'current-single' && options.baseline ? 'baseline-single' : 'current-single',
                pairedRoundDrainedMedianRatios: ratios, median: quantile(ratios, 0.5), min: Math.min(...ratios), max: Math.max(...ratios) };
        }
        const baselineHybrid = result.conditions['baseline-hybrid'];
        if (baselineHybrid) {
            result.hybridBaselineComparisons = {};
            for (const [name, entry] of Object.entries(result.conditions)) {
                if (!name.startsWith('current-') || entry.mode !== 'hybrid') continue;
                const ratios = entry.rounds.map((round, i) => round.drainedMs.median / baselineHybrid.rounds[i].drainedMs.median);
                result.hybridBaselineComparisons[name] = { reference: 'baseline-hybrid', pairedRoundDrainedMedianRatios: ratios,
                    median: quantile(ratios, 0.5), min: Math.min(...ratios), max: Math.max(...ratios) };
            }
        }
        assert.deepEqual(errors, []);
        result.errors = errors;
        fs.writeFileSync(path.join(options.output, 'results.json'), JSON.stringify(result, null, 2) + '\n');
        const rows = Object.entries(result.conditions).map(([name, entry]) =>
            `| ${name} | ${fixed(entry.submitMs.median)} / ${fixed(entry.submitMs.p95)} | ${fixed(entry.finishMs.median)} / ${fixed(entry.finishMs.p95)} | ${fixed(entry.drainedMs.median)} / ${fixed(entry.drainedMs.p95)} | ${fixed(entry.gpuMs?.median)} / ${fixed(entry.gpuMs?.p95)} | ${entry.calls.total} | ${entry.calls.triangles.toLocaleString('en-US')} |`);
        const hybridConditions = Object.entries(result.conditions).filter(([name, entry]) => name.startsWith('current-') && entry.mode === 'hybrid');
        const weighted = result.conditions['current-weighted'] || hybridConditions[0]?.[1];
        const exact = result.conditions['current-exact'];
        const scene = currentInfo.scene;
        const description = rotating
            ? `4CSV contains one kinase cartoon (${scene.cartoonAtoms} protein atoms) and bound imatinib (${scene.stickAtoms} atoms in sticks). Water is hidden. ` +
                (options.scene === 'pocket'
                    ? 'The close-up shows the protein solvent-excluded surface within 6 Å of imatinib at 35% opacity and a 30% opacity ligand van der Waals surface.'
                    : 'The full protein has a solvent-excluded surface at 35% opacity.')
            : `The scene contains ${scene.models} overlapping models, ${scene.atoms} atoms, ${scene.sphereAtoms} spheres, ${scene.bonds} bonds rendered as sticks, two cartoons, two computed VDW surfaces and 12 shapes. Two sphere/stick models have per-atom opacities 0.25/0.5/0.75/0.98 and two use uniform 0.55 opacity. One cartoon and two shapes are opaque.`;
        const report = [
            '# Transparency rendering benchmark', '',
            `Measured ${result.timestamp} with ${result.browserVersion} on ${result.host.cpuModel} (${result.host.cpus} logical CPUs, ${result.host.platform}/${result.host.arch}).`, '',
            `WebGL used ${currentInfo.device.renderer} from ${currentInfo.device.vendor}.`,
            `Presentation used ${currentInfo.device.presentation === 'bitmap' ? 'the default OffscreenCanvas → ImageBitmap → visible canvas path' : 'a direct WebGL canvas with OffscreenCanvas disabled'}.`, '',
            `The ${options.width}×${options.height} CSS viewport used a device pixel ratio of 1, a ${currentInfo.device.drawingBuffer.join('×')} drawing buffer and a perspective camera. Antialiasing and fog were ${scene.antialias ? 'enabled' : 'disabled'}. Ambient occlusion was disabled.`,
            description, '',
            `Each condition received ${options.warmup} excluded warmup frames before every block, then ${options.samples} measured frames per round for ${options.rounds} rounds (${options.samples * options.rounds} samples per condition). The condition order rotated each round, and its browser tab was brought to the foreground before warmup. Shader compilation, molecular parsing, geometry construction, surface generation and mode switching are excluded.`, '',
            options.frameLoop === 'raf' ? 'The benchmark awaits requestAnimationFrame between frames to allow normal compositor and garbage-collection work. Timings exclude this scheduling wait.' : 'The microtask-only diagnostic loop can defer browser presentation and garbage collection until a block finishes.', '',
            rotating ? `Each block starts from the same view and rotates the molecule by ${360 / options.samples}° around Y per measured frame. Draw and triangle counts refer to the initial view. Exact work varies with orientation.` : 'Each sample redraws the same scene and camera.', '',
            'Each sample starts after the preceding frame has completed. “Submit” measures one redraw, including driver and bitmap presentation waits. “Finish” adds gl.finish() and “drained” adds a synchronous one-pixel readPixels to ensure queued work completes. GPU query timings appear only for nondisjoint results.', '',
            '| Condition | Submit median / p95 (ms) | Finish median / p95 (ms) | Drained median / p95 (ms) | GPU median / p95 (ms) | GL draws | Submitted triangles |',
            '| --- | ---: | ---: | ---: | ---: | ---: | ---: |', ...rows, '',
            `The GPU timer extension was ${currentInfo.device.timerQueryAvailable ? 'available' : 'unavailable'}.`, '',
            ...(exact ? [
                `Exact selected ${rotating ? exact.peelCounts.min + '–' + exact.peelCounts.max + ' peels (median ' + exact.peelCounts.median + ', initial view ' + exact.exactPeels + ')' : exact.exactPeels + ' peels'} with one 1×1 readback in every measured frame. The readback took ${fixed(exact.countReadMs.median)} ms at the median and ${fixed(exact.countReadMs.p95)} ms at p95. This interval is included in submit time and can include waits for prior work in the same frame, including opaque geometry, counting and reduction.`, '',
                `Exact uses ${exact.extraHybridTargetBytes.toLocaleString('en-US')} bytes of peel targets and ${exact.extraReductionTargetBytes.toLocaleString('en-US')} bytes for the R16F reduction texture. It reuses one peel target for the initial count. Target sizes exclude the existing scene buffers and driver overhead.`, ''
            ] : []),
            ...(weighted ? [`Weighted uses ${weighted.extraOitTargetBytes.toLocaleString('en-US')} extra bytes for RGBA16F accumulation, RGBA8 revealage and RGBA8 resolve.`, ''] : []),
            ...(freshSingleOnly ? [`The single-only control initialized no optional transparency targets and used ${result.conditions['current-single'].shaderPrograms} shader programs in the current viewer.`, ''] : []),
            ...(hybridConditions.length ? [`Hybrid adds ${hybridConditions[0][1].extraHybridTargetBytes.toLocaleString('en-US')} bytes for two RGBA16F color and two DEPTH_COMPONENT32F depth targets, in addition to the weighted targets. Hybrid and exact share those peel targets.`,
                ...hybridConditions.filter(([, entry]) => entry.depthPeelLayers !== null).map(([name, entry]) =>
                    `${name} peels ${entry.depthPeelLayers} layers and blends the remainder with weighted OIT.`), ''] : []),
            ...(weighted || exact ? ['These sizes describe fresh allocations per mode. The benchmark switches modes on one viewer, which retains previously allocated targets. The raw diagnostics include retained targets.', ''] : []),
            ...Object.entries(result.comparisons).filter(([name]) => name.startsWith('current-')).map(([name, value]) =>
                `The median ratio of drained times across paired rounds for ${name} / ${value.reference} was ${value.median.toFixed(3)}× (range ${value.min.toFixed(3)}–${value.max.toFixed(3)}×).`), '',
            ...Object.entries(result.hybridBaselineComparisons || {}).map(([name, value]) =>
                `Paired round drained-median ratio, ${name} / ${value.reference}: median ${value.median.toFixed(3)}×, range ${value.min.toFixed(3)}–${value.max.toFixed(3)}×.`),
            ...(baselineHybrid ? ['The baseline hybrid condition uses its bundle\'s default peel count; only current hybrid conditions apply --peel-layers.', ''] : []),
            ...(options.baselineRevision ? [`The baseline was built from revision \`${options.baselineRevision}\` in a separate git archive with the same installed dependencies.`] : []),
            options.baseline ? `Baseline and current single images differ at ${result.singlePixelComparison.changedPixels} pixels.` : 'No baseline bundle was supplied.', '',
            'Compare the rendered images for ' + conditions.map(condition => `[${condition.id.replace(/^current-/, '').replace(/^baseline-/, 'baseline ')}](${condition.id}.png)`).join(', ') + '.', '',
            'All per-frame measurements, per-round distributions, GL statistics, scene configuration, device details and bundle hashes are in [results.json](results.json). Software rendering and hardware GPUs can have different bottlenecks. Submit and drained times overlap and must not be added.', '',
            options.baseline ? 'Reproduce with the current and baseline production bundles.' : 'Reproduce with the current production bundle.', '',
            '```sh',
            ...(options.baselineRevision ? [
                'transparency_baseline=$(mktemp -d /tmp/3dmol-transparency-baseline.XXXXXX)',
                `git archive ${options.baselineRevision} | tar -x -C "$transparency_baseline"`,
                'ln -s "$PWD/node_modules" "$transparency_baseline/node_modules"',
                '(cd "$transparency_baseline" && npm run build:prod)'
            ] : []),
            `node tests/webgl/transparency-benchmark.cjs --current ${shellQuote(path.relative(root, options.current))}${options.baseline ? ` --baseline ${options.baselineRevision ? '"$transparency_baseline/build/3Dmol-min.js"' : shellQuote(options.baseline)}${options.baselineModes.length === 1 ? '' : ` --baseline-modes ${options.baselineModes.join(',')}`}` : ''} --output ${shellQuote(path.relative(root, options.output) || '.')} --scene ${options.scene} --backend ${options.backend} --upscale ${options.upscale} --presentation ${options.presentation} --frame-loop ${options.frameLoop} --modes ${options.modes.join(',')}${options.peelLayers === null ? '' : ` --peel-layers ${options.peelLayers.join(',')}`} --width ${options.width} --height ${options.height} --rounds ${options.rounds} --samples ${options.samples} --warmup ${options.warmup}${options.baselineRevision ? ` --baseline-revision ${shellQuote(options.baselineRevision)}` : ''}`,
            '```', ''
        ].join('\n');
        fs.writeFileSync(path.join(options.output, 'README.md'), report);
        console.log(`Wrote ${options.output}/README.md and results.json`);
    } finally { for (const page of pages) await page.close(); await browser.close(); }
})().catch(error => { console.error(error); process.exitCode = 1; });
