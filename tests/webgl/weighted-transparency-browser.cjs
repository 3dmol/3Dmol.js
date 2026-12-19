// Run after building: node tests/webgl/weighted-transparency-browser.cjs [path/to/3Dmol.js]
// Local pixel assertions test weighted OIT independently of GPU-specific screenshots.
const assert = require('node:assert/strict');
const path = require('node:path');
const puppeteer = require('puppeteer');
const bundle = path.resolve(process.argv[2] || path.join(__dirname, '../../build/3Dmol.js'));

(async () => {
    const browser = await puppeteer.launch({ headless: true, args: ['--no-sandbox', '--enable-unsafe-swiftshader'] });
    try {
        for (const backend of ['weighted', 'webgl1', 'no-float']) {
            const page = await browser.newPage(), errors = [], warnings = [];
            page.on('pageerror', error => errors.push(error.message));
            page.on('console', message => {
                if (message.type() === 'error') errors.push(message.text());
                if (message.type() === 'warn' && /weighted transparency/i.test(message.text())) warnings.push(message.text());
            });
            await page.setViewport({ width: 512, height: 320, deviceScaleFactor: 1 });
            await page.setContent('<style>body{margin:0}#viewer{position:relative;width:256px;height:256px}</style><div id="viewer"></div>');
            await page.evaluate(backend => {
                if (backend === 'webgl1') {
                    window.OffscreenCanvas = undefined;
                    const getContext = HTMLCanvasElement.prototype.getContext;
                    HTMLCanvasElement.prototype.getContext = function (type, options) {
                        return type === 'webgl2' ? null : getContext.call(this, type, options);
                    };
                } else if (backend === 'no-float') {
                    const getExtension = WebGL2RenderingContext.prototype.getExtension;
                    WebGL2RenderingContext.prototype.getExtension = function (name) {
                        return name === 'EXT_color_buffer_float' ? null : getExtension.call(this, name);
                    };
                }
            }, backend);
            await page.addScriptTag({ path: bundle });
            const result = await page.evaluate(async () => {
                const viewer = $3Dmol.createViewer('viewer', { backgroundColor: 'black',
                    transparencyMode: 'weighted', antialias: false, disableFog: true });
                viewer.setProjection('orthographic');
                const renderer = viewer.getRenderer(), gl = renderer.getContext();
                function capture(v = viewer) {
                    const source = v.getCanvas(), canvas = document.createElement('canvas');
                    canvas.width = source.width; canvas.height = source.height;
                    const context = canvas.getContext('2d', { willReadFrequently: true });
                    context.drawImage(source, 0, 0);
                    return { width: canvas.width, height: canvas.height,
                        pixels: new Uint8ClampedArray(context.getImageData(0, 0, canvas.width, canvas.height).data) };
                }
                function stats(image, cell = 0, columns = 1) {
                    const sum = [0, 0, 0, 0], min = [255, 255, 255, 255], max = [0, 0, 0, 0];
                    let samples = 0, mixed = 0, red = 0, blue = 0, black = 0;
                    const width = image.width / columns, cx = (cell + 0.5) * width, cy = image.height / 2;
                    for (let y = Math.floor(cy - 24); y < cy + 24; y++) for (let x = Math.floor(cx - 24); x < cx + 24; x++) {
                        const offset = 4 * (y * image.width + x), color = image.pixels.subarray(offset, offset + 4);
                        for (let c = 0; c < 4; c++) {
                            sum[c] += color[c]; min[c] = Math.min(min[c], color[c]); max[c] = Math.max(max[c], color[c]);
                        }
                        if (color[0] > 20 && color[2] > 20) mixed++;
                        if (color[0] > 20 && color[2] < 10) red++;
                        if (color[2] > 20 && color[0] < 10) blue++;
                        if (color[0] < 5 && color[1] < 5 && color[2] < 5) black++;
                        samples++;
                    }
                    return { mean: sum.map(value => value / samples), span: max.map((value, c) => value - min[c]),
                        mixed: mixed / samples, red: red / samples, blue: blue / samples, black: black / samples };
                }
                function difference(a, b, start = 0, end = a.width) {
                    if (a.width !== b.width || a.height !== b.height) return { max: Infinity, changed: Infinity };
                    let max = 0, changed = 0;
                    for (let y = 0; y < a.height; y++) for (let x = start; x < end; x++) {
                        const offset = 4 * (y * a.width + x);
                        for (let c = 0; c < 4; c++) {
                            const delta = Math.abs(a.pixels[offset + c] - b.pixels[offset + c]);
                            max = Math.max(max, delta); if (delta > 2) changed++;
                        }
                    }
                    return { max, changed };
                }
                function triangle(v, z, color, opacity) {
                    v.addCustom({ vertexArr: [{ x: -12, y: -12, z }, { x: 12, y: -12, z }, { x: 0, y: 18, z }],
                        normalArr: Array.from({ length: 3 }, () => ({ x: 0, y: 0, z: 1 })), faceArr: [0, 1, 2], color, opacity });
                }
                function reset() { viewer.removeAllModels(); viewer.removeAllShapes(); viewer.removeAllSurfaces(); }
                function orderCheck() {
                    viewer.render(); const first = capture();
                    viewer.render(); const repeated = capture();
                    viewer.scene.__webglObjects.reverse(); renderer.render(viewer.scene, viewer.camera);
                    return { stats: stats(first), repeated: difference(first, repeated), reversed: difference(first, capture()) };
                }
                function layers(front, back, opaqueZ) {
                    reset(); triangle(viewer, 2, 'red', front); triangle(viewer, -2, 'blue', back);
                    if (opaqueZ !== undefined) triangle(viewer, opaqueZ, 'green', 1);
                    viewer.zoomTo(); viewer.zoom(1.6);
                    return orderCheck();
                }
                const overlap = layers(0.5, 0.5), effectiveMode = renderer.getEffectiveTransparencyMode();
                viewer.setBackgroundColor('white', 1); viewer.render();
                const white = stats(capture());
                viewer.setBackgroundColor('black', 1);
                const endpoints = [layers(0, 1), layers(1, 0.5)];
                const opaqueFront = layers(0.5, 0.5, 4), opaqueMiddle = layers(0.5, 0.5, 0);
                reset();
                for (let layer = 0; layer < 16; layer++) triangle(viewer, 2 - layer * 0.25,
                    layer % 2 ? 'blue' : 'red', 0.2);
                viewer.zoomTo(); viewer.zoom(1.6);
                const manyLayers = orderCheck();
                viewer.setBackgroundColor('white', 1); viewer.render(); const manyWhite = stats(capture());
                viewer.setBackgroundColor('black', 1);

                // Straight-alpha PNG output must neither darken nor blend the source twice.
                reset(); triangle(viewer, 0, 'red', 1); viewer.zoomTo(); viewer.zoom(1.6);
                viewer.setBackgroundColor('black', 0); viewer.render(); const opaqueRed = stats(capture());
                reset(); triangle(viewer, 0, 'red', 0.5); viewer.render(); const alphaRed = stats(capture());
                triangle(viewer, -2, 'blue', 0.5); viewer.render(); const alphaLayers = stats(capture());
                viewer.setBackgroundColor('black', 1);

                const models = [];
                for (const style of ['sphere', 'stick']) {
                    reset();
                    for (const [z, color] of [[1.5, 'red'], [-1.5, 'blue']]) {
                        const model = viewer.addModel();
                        model.addAtoms([
                            { elem: 'C', x: -0.7, y: 0, z, bonds: [1], bondOrder: [2] },
                            { elem: 'O', x: 0.7, y: 0, z, bonds: [0], bondOrder: [2] }
                        ]);
                        model.setOpacityAnimated(true);
                        model.setStyle({ index: 0 }, { [style]: { color, radius: style === 'sphere' ? 1.2 : 0.4, opacity: 0.95 } });
                        model.setStyle({ index: 1 }, { [style]: { color, radius: style === 'sphere' ? 1.2 : 0.4, opacity: 0.3 } });
                    }
                    viewer.zoomTo(); viewer.zoom(1.6); models.push({ style, ...orderCheck() });
                }
                viewer.setProjection('perspective'); const perspective = orderCheck();
                viewer.setProjection('orthographic');

                reset(); $3Dmol.setSyncSurface(true);
                const jobs = [];
                for (const [z, color] of [[2, 'red'], [-2, 'blue']]) {
                    const model = viewer.addModel('1\nsurface\nC 0 0 ' + z + '\n', 'xyz');
                    model.setStyle({}, {});
                    jobs.push(viewer.addSurface('VDW', { color, opacity: 0.5 }, { model: model.getID() }));
                }
                await Promise.all(jobs); viewer.zoomTo(); viewer.zoom(1.6);
                const surfaces = orderCheck();

                const modes = {};
                for (const mode of ['single', 'weighted']) {
                    viewer.setTransparencyMode(mode); viewer.render(); modes[mode] = capture();
                }
                const switchRestored = {};
                for (const mode of ['single', 'weighted']) {
                    viewer.setTransparencyMode(mode); viewer.render(); switchRestored[mode] = difference(modes[mode], capture());
                }
                const weightedBeforeResize = capture();
                viewer.container.style.width = '320px'; viewer.container.style.height = '192px';
                viewer.resize(); viewer.render(); const resized = capture();
                viewer.container.style.width = '256px'; viewer.container.style.height = '256px';
                viewer.resize(); viewer.render(); const resizeRestored = difference(weightedBeforeResize, capture());

                // Two viewports share one canvas/context and have independently selected modes.
                const host = document.createElement('div'); host.style.cssText = 'position:relative;width:512px;height:256px';
                document.body.appendChild(host);
                const grid = $3Dmol.createViewerGrid(host, { rows: 1, cols: 2, control_all: true },
                    { backgroundColor: 'black', antialias: true, disableFog: true })[0];
                const modeNames = ['single', 'weighted'];
                grid.forEach((v, i) => {
                    v.setTransparencyMode(modeNames[i]); v.setProjection('orthographic');
                    triangle(v, 2, 'red', 0.5); triangle(v, -2, 'blue', 0.5); v.zoomTo(); v.zoom(1.6);
                });
                const view = grid[0].getView();
                grid.forEach(v => v.setView(view));
                grid.forEach(v => grid.forEach(other => { if (v !== other) v.linkViewer(other); }));
                grid.forEach(v => v.render()); const gridBefore = capture(grid[0]);
                const gridStats = grid.map((v, i) => stats(gridBefore, i, 2));
                // Bypass linked redraws so neighboring cells cannot repaint and conceal
                // an incorrectly sized weighted composite viewport or scissor rectangle.
                grid[1].getRenderer().render(grid[1].scene, grid[1].camera);
                const gridAfter = capture(grid[0]);
                const otherCellsUnchanged = difference(gridBefore, gridAfter, 0, gridBefore.width / 2);
                grid[1].rotate(12, 'y'); grid[1].render();
                const linked = grid.map(v => v.getView());
                const gridModes = grid.map(v => v.getTransparencyMode());
                const sharedGrid = grid.every(v => v.getCanvas() === grid[0].getCanvas() && v.getRenderer().getContext() === grid[0].getRenderer().getContext());

                // Exercise the same shared-canvas mode transition as the comparison gallery.
                // Establish each reference with known GPU depth state, then let a legacy
                // floating label disable it without changing the target renderer's caches.
                // Use a fresh grid: disposing a previous grid scene before addLabel's
                // immediate draw also triggers an unrelated, pre-existing GL1 sprite
                // attribute-buffer bug, including in single-mode-only scenes.
                const depthHost = document.createElement('div');
                depthHost.style.cssText = 'position:relative;width:512px;height:256px';
                document.body.appendChild(depthHost);
                const depthGrid = $3Dmol.createViewerGrid(depthHost, { rows: 1, cols: 2 },
                    { backgroundColor: 'black', antialias: true, disableFog: true })[0];
                const gridGL = depthGrid[0].getRenderer().getContext(), gridErrors = [];
                function checkGrid(where) { const error = gridGL.getError(); if (error) gridErrors.push({ where, error }); }
                checkGrid('before transition setup');
                depthGrid.forEach((v, i) => {
                    v.setTransparencyMode(modeNames[i]); v.setProjection('orthographic');
                    v.addSphere({ center: { x: 0, y: 0, z: 1 }, radius: 1.2, color: 'green' });
                    v.addSphere({ center: { x: 0, y: 0, z: -1 }, radius: 1.2, color: 'blue' });
                    v.addSphere({ center: { x: 1.3, y: 0, z: 0 }, radius: 0.8, color: 'red', opacity: 0.4 });
                    v.zoomTo();
                    checkGrid('zoom ' + i);
                });
                depthGrid[0].addLabel('floating', { useScreen: true, position: { x: 10, y: 10, z: 0 },
                    inFront: true, fontColor: 'white', showBackground: false });
                checkGrid('label creation');
                depthGrid.forEach((v, i) => { v.render(); checkGrid('initial render ' + i); });
                const gridDepthChecks = [];
                for (let cell = 1; cell < 2; cell++) {
                    const target = depthGrid[cell], targetRenderer = target.getRenderer();
                    gridGL.depthMask(true); gridGL.enable(gridGL.DEPTH_TEST);
                    targetRenderer.render(target.scene, target.camera);
                    checkGrid('reference ' + cell);
                    const reference = capture(target), cellWidth = reference.width / 2;
                    for (let frame = 0; frame < 3; frame++) {
                        depthGrid[0].getRenderer().render(depthGrid[0].scene, depthGrid[0].camera);
                        checkGrid('legacy ' + cell + '/' + frame);
                        targetRenderer.render(target.scene, target.camera);
                        checkGrid('target ' + cell + '/' + frame);
                        gridDepthChecks.push({ mode: modeNames[cell],
                            ...difference(reference, capture(target), cell * cellWidth, (cell + 1) * cellWidth) });
                    }
                }
                const gridError = gridErrors.length ? gridErrors[0].error : 0;
                const secondHost = document.createElement('div'); secondHost.style.cssText = 'position:relative;width:180px;height:220px';
                document.body.appendChild(secondHost);
                const second = $3Dmol.createViewer(secondHost, { transparencyMode: 'weighted', backgroundColor: 'white',
                    antialias: true, ambientOcclusion: { strength: 1, radius: 5 }, disableFog: true });
                second.addSphere({ center: { x: 0, y: 0, z: 0 }, radius: 1, color: 'green' });
                second.addSphere({ center: { x: -0.5, y: 0, z: 1 }, radius: 1.3, color: 'red', opacity: 0.5 });
                second.addSphere({ center: { x: 0.5, y: 0, z: -1 }, radius: 1.3, color: 'blue', opacity: 0.5 });
                second.zoomTo(); second.render();
                const postprocessBefore = capture(second), postprocessRepeated = [];
                for (let frame = 0; frame < 3; frame++) {
                    second.render(); postprocessRepeated.push(difference(postprocessBefore, capture(second)));
                }
                const sharedContext = second.getRenderer().getContext() === gl;
                viewer.render(); const sharedRestored = difference(weightedBeforeResize, capture());
                const returnValue = { effectiveMode, requestedMode: viewer.getTransparencyMode(), overlap, white, endpoints, manyLayers, manyWhite,
                    opaqueFront, opaqueMiddle, opaqueRed, alphaRed, alphaLayers, models, perspective, surfaces,
                    switchRestored, resized: [resized.width, resized.height], resizeRestored, gridStats,
                    otherCellsUnchanged, linked, gridModes, sharedGrid, sharedContext, sharedRestored, postprocessRepeated, gridDepthChecks,
                    gridError, gridErrors, glError: gl.getError() };
                second.destroy(); depthGrid.forEach(v => v.destroy()); grid.forEach(v => v.destroy()); viewer.destroy();
                return returnValue;
            });
            const fallback = backend !== 'weighted';
            const near = (actual, expected, tolerance, message) => assert.ok(Math.abs(actual - expected) < tolerance,
                `${backend}: ${message}; expected ${expected}, received ${actual}`);
            assert.equal(result.requestedMode, 'weighted');
            assert.equal(result.effectiveMode, fallback ? 'single' : 'weighted');
            if (!fallback) {
                assert.ok(result.overlap.stats.mean[0] > 20 && result.overlap.stats.mean[2] > 20, 'Both transparent layers must remain visible');
                for (let c = 0; c < 3; c++) near(result.white.mean[c] - result.overlap.stats.mean[c], 255 * 0.25, 3,
                    'Two half-transparent layers must retain 25% background transmission');
                for (let c = 0; c < 3; c++) near(result.manyWhite.mean[c] - result.manyLayers.stats.mean[c], 255 * Math.pow(0.8, 16), 4,
                    'Sixteen weighted layers must retain the product of their transmissions');
                assert.equal(result.overlap.stats.mixed, 1, 'Weighted overlap must blend both colors at every interior pixel');
                assert.ok(result.overlap.stats.span.slice(0, 3).every(value => value <= 2), 'Weighted flat layers must be smooth');
                near(result.alphaRed.mean[3], 127.5, 2, 'One half-transparent layer must export alpha 0.5');
                near(result.alphaRed.mean[0], result.opaqueRed.mean[0], 2, 'Straight-alpha export must preserve the unattenuated foreground color');
                near(result.alphaLayers.mean[3], 191.25, 3, 'Two half-transparent layers must export alpha 0.75');
            } else {
                assert.ok(result.overlap.stats.mean[0] > 40 && result.overlap.stats.mean[2] < 2,
                    'Unsupported weighted rendering must draw only the nearest transparent layer');
                assert.ok(result.overlap.stats.span.slice(0, 3).every(value => value <= 2), 'Legacy fallback must remain smooth');
                for (let c = 0; c < 3; c++) near(result.white.mean[c] - result.overlap.stats.mean[c], 255 * 0.75, 3,
                    'Fallback retains legacy squared material opacity for the closest half-transparent layer');
                for (let c = 0; c < 3; c++) near(result.manyWhite.mean[c] - result.manyLayers.stats.mean[c], 255 * 0.96, 3,
                    'Fallback transmission comes from the nearest opacity-0.2 layer, not all sixteen layers');
                near(result.alphaRed.mean[3], 255 * 0.25, 2, 'Fallback exports legacy material alpha');
                near(result.alphaLayers.mean[3], result.alphaRed.mean[3], 2, 'The hidden rear layer must not add alpha in fallback');
                if (backend === 'no-float') near(result.alphaRed.mean[0], result.opaqueRed.mean[0], 3,
                    'WebGL2 fallback retains weighted-request straight-alpha presentation');
                assert.ok(warnings.some(message => /falling back to single-layer transparency/i.test(message)));
            }
            assert.ok(result.endpoints[0].stats.mean[2] > 200 && result.endpoints[0].stats.mean[0] < 2, 'Zero-opacity foreground must not occlude blue background');
            assert.ok(result.endpoints[1].stats.mean[0] > 200 && result.endpoints[1].stats.mean[2] < 2, 'Opaque red foreground must occlude blue background');
            assert.ok(result.opaqueFront.stats.mean[1] > 80 && result.opaqueFront.stats.mean[0] < 2 && result.opaqueFront.stats.mean[2] < 2, 'Opaque foreground must hide both transparent layers');
            assert.ok(result.opaqueMiddle.stats.mean[0] > 40 && result.opaqueMiddle.stats.mean[1] > 30 && result.opaqueMiddle.stats.mean[2] < 2, 'Opaque middle geometry must occlude only the rear transparent layer');
            for (const check of [result.overlap, ...result.endpoints, result.opaqueFront, result.opaqueMiddle, result.manyLayers, ...result.models, result.perspective, result.surfaces]) {
                assert.equal(check.repeated.max, 0, `Repeated frames must be stable: ${JSON.stringify(check)}`);
                if (!fallback) assert.ok(check.reversed.max <= 2, `Weighted rendering must be order independent: ${JSON.stringify(check)}`);
            }
            if (fallback) for (const check of [result.overlap, ...result.endpoints, result.opaqueFront, result.opaqueMiddle, result.manyLayers, result.surfaces]) {
                assert.ok(check.reversed.max <= 2, `Legacy depth priming must select the same closest uniform-material layer: ${JSON.stringify(check)}`);
            }
            assert.ok(result.surfaces.stats.mean[0] > 15, 'The front molecular surface must remain visible');
            if (!fallback) assert.ok(result.surfaces.stats.mean[2] > 15, 'Weighted rendering must also show the rear molecular surface');
            for (const [mode, diff] of Object.entries(result.switchRestored)) assert.equal(diff.max, 0, `${mode} must restore its pixels after mode switching`);
            assert.deepEqual(result.resized, [320, 192]);
            assert.equal(result.resizeRestored.max, 0, 'Resize must rebuild weighted targets and restore the original pixels');
            assert.equal(result.otherCellsUnchanged.max, 0, 'Weighted compositing must not overwrite neighboring grid viewports');
            assert.equal(result.sharedGrid, true);
            assert.deepEqual(result.gridModes, ['single', 'weighted']);
            assert.deepEqual(result.linked[0], result.linked[1]);
            assert.ok(result.gridStats[0].mean[0] > 40 && result.gridStats[0].mean[2] < 2, 'Single grid cell must show the nearest layer');
            if (!fallback) assert.ok(result.gridStats[1].mixed > 0.99 && result.gridStats[1].span[0] < 3, 'Weighted grid cell must blend smoothly');
            else for (let c = 0; c < 4; c++) near(result.gridStats[1].mean[c], result.gridStats[0].mean[c], 2,
                'Weighted fallback grid cell must match single-layer blending');
            assert.equal(result.sharedContext, backend !== 'webgl1');
            for (const diff of result.postprocessRepeated) assert.equal(diff.max, 0, 'Repeated weighted/AO/antialiased frames must not alternate target filtering');
            for (const diff of result.gridDepthChecks) assert.equal(diff.max, 0,
                `${diff.mode} grid depth occlusion must survive a preceding single-mode floating label`);
            assert.equal(result.sharedRestored.max, 0, 'Shared-context grid rendering must not corrupt weighted targets');
            assert.equal(result.gridError, 0, JSON.stringify(result.gridErrors)); assert.equal(result.glError, 0); assert.deepEqual(errors, []);
            await page.close();
            console.log(`${backend}: weighted transparency, transmission, straight alpha, depth occlusion, models/surfaces, resizing, mode switching, and linked two-mode grid passed.`);
        }
    } finally { await browser.close(); }
})().catch(error => { console.error(error); process.exitCode = 1; });
