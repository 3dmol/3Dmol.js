// Run after building: node tests/webgl/hybrid-transparency-browser.cjs [bundle]
// Numerical pixels validate hybrid's weighted tail and exact's up-front count and full peeling.
const assert = require('node:assert/strict');
const path = require('node:path');
const puppeteer = require('puppeteer');
const bundle = path.resolve(process.argv[2] || path.join(__dirname, '../../build/3Dmol.js'));

(async () => {
    const browser = await puppeteer.launch({ headless: true, args: ['--no-sandbox', '--enable-unsafe-swiftshader'] });
    try {
        for (const backend of ['hybrid', 'webgl1', 'no-float']) {
            const page = await browser.newPage(), errors = [], warnings = [];
            page.on('pageerror', error => errors.push(error.message));
            page.on('console', message => {
                if (message.type() === 'error') errors.push(message.text());
                if (message.type() === 'warn' && /transparency/i.test(message.text())) warnings.push(message.text());
            });
            await page.setViewport({ width: 600, height: 300, deviceScaleFactor: 1 });
            await page.setContent('<style>body{margin:0}#viewer{position:relative;width:192px;height:192px}</style><div id="viewer"></div>');
            await page.evaluate(backend => {
                if (backend === 'webgl1') {
                    window.OffscreenCanvas = undefined;
                    const original = HTMLCanvasElement.prototype.getContext;
                    HTMLCanvasElement.prototype.getContext = function (type, options) {
                        return type === 'webgl2' ? null : original.call(this, type, options);
                    };
                } else if (backend === 'no-float') {
                    const original = WebGL2RenderingContext.prototype.getExtension;
                    WebGL2RenderingContext.prototype.getExtension = function (name) {
                        return name === 'EXT_color_buffer_float' ? null : original.call(this, name);
                    };
                }
            }, backend);
            await page.addScriptTag({ path: bundle });
            const result = await page.evaluate(async backend => {
                const viewer = $3Dmol.createViewer('viewer', { transparencyMode: 'hybrid',
                    backgroundColor: 'black', antialias: false, upscale: false, disableFog: true });
                viewer.setProjection('orthographic');
                const renderer = viewer.getRenderer(), gl = renderer.getContext(), glErrors = [];
                const rgb = [0xff0000, 0x00ff00, 0x0000ff];
                function check(where, context = gl) {
                    const error = context.getError(); if (error) glErrors.push({ where, error });
                }
                function triangle(v, z, color, opacity) {
                    return v.addCustom({ vertexArr: [{ x: -12, y: -12, z }, { x: 12, y: -12, z }, { x: 0, y: 18, z }],
                        normalArr: Array.from({ length: 3 }, () => ({ x: 0, y: 0, z: 1 })), faceArr: [0, 1, 2], color, opacity });
                }
                function capture(v = viewer, source = v.getCanvas()) {
                    const canvas = document.createElement('canvas'); canvas.width = source.width; canvas.height = source.height;
                    const context = canvas.getContext('2d', { willReadFrequently: true }); context.drawImage(source, 0, 0);
                    return { width: canvas.width, height: canvas.height,
                        pixels: new Uint8ClampedArray(context.getImageData(0, 0, canvas.width, canvas.height).data) };
                }
                function mean(image, cell = 0, columns = 1) {
                    const sum = [0, 0, 0, 0], cx = Math.floor((cell + 0.5) * image.width / columns), cy = Math.floor(image.height / 2);
                    for (let y = cy - 4; y < cy + 4; y++) for (let x = cx - 4; x < cx + 4; x++)
                        for (let c = 0; c < 4; c++) sum[c] += image.pixels[4 * (y * image.width + x) + c];
                    return sum.map(value => value / 64);
                }
                function coveredAlpha(image) {
                    let count = 0, minimum = 255;
                    const cx = Math.floor(image.width / 2), cy = Math.floor(image.height / 2);
                    for (let y = cy - 4; y < cy + 4; y++) for (let x = cx - 4; x < cx + 4; x++) {
                        const alpha = image.pixels[4 * (y * image.width + x) + 3];
                        if (alpha) { count++; minimum = Math.min(minimum, alpha); }
                    }
                    return { count, minimum };
                }
                function diff(a, b, start = 0, end = a.width) {
                    if (a.width !== b.width || a.height !== b.height) return Infinity;
                    let maximum = 0;
                    for (let y = 0; y < a.height; y++) for (let x = start; x < end; x++)
                        for (let c = 0; c < 4; c++) maximum = Math.max(maximum,
                            Math.abs(a.pixels[4 * (y * a.width + x) + c] - b.pixels[4 * (y * a.width + x) + c]));
                    return maximum;
                }
                function clear() { viewer.removeAllModels(); viewer.removeAllShapes(); viewer.removeAllSurfaces(); }
                triangle(viewer, 0, rgb[0], 0.5); viewer.zoomTo(); viewer.zoom(1.6); viewer.setSlab(-30, 30);
                function scene(layers, backgroundAlpha = 1) {
                    clear(); viewer.setBackgroundColor('black', backgroundAlpha);
                    layers.forEach(([z, color, opacity]) => triangle(viewer, z, color, opacity));
                    viewer.render(); check('scene'); return mean(capture());
                }
                function order() {
                    viewer.render(); const first = capture(); viewer.render(); const repeated = diff(first, capture());
                    viewer.scene.__webglObjects.reverse(); renderer.render(viewer.scene, viewer.camera);
                    const reversed = diff(first, capture()); check('order'); return { repeated, reversed };
                }
                // Track only this viewer's transparent geometry passes. The count pass
                // must precede exactly one 1x1 read, followed by one pass per layer.
                function traceFrame(v = viewer) {
                    const r = v.getRenderer(), context = r.getContext(), events = [];
                    const draw = r.renderObjects, read = context.readPixels;
                    r.renderObjects = function (...args) {
                        if (args[2] === 'transparent') events.push('draw');
                        return draw.apply(this, args);
                    };
                    context.readPixels = function (...args) {
                        read.apply(this, args);
                        events.push({ width: args[2], height: args[3], count: args[6][0] });
                    };
                    try { v.render(); } finally { r.renderObjects = draw; context.readPixels = read; }
                    check('traced frame', context);
                    return { events, mode: v.getEffectiveTransparencyMode() };
                }
                const opaque = rgb.map(color => scene([[0, color, 1]], 0));
                const sweeps = [0, 0.5, 0.9, 0.99, 0.999, 1].map(alpha => ({ alpha,
                    pixel: scene([[6, rgb[0], alpha], [2, rgb[2], 0.5]], 0), ...order() }));
                const effective = viewer.getEffectiveTransparencyMode();
                const cases = [
                    { name: 'two unequal layers', layers: [[6, rgb[0], 0.3], [2, rgb[2], 0.8]] },
                    { name: 'front near opaque', layers: [[6, rgb[0], 0.99], [2, rgb[2], 0.8]] },
                    { name: 'second near opaque', layers: [[6, rgb[0], 0.3], [4, rgb[1], 0.99], [0, rgb[2], 0.6]] },
                    { name: 'three half layers', layers: [[6, rgb[0], 0.5], [4, rgb[1], 0.5], [0, rgb[2], 0.5]] },
                    { name: 'opaque middle', layers: [[6, rgb[0], 0.3], [4, rgb[1], 1], [0, rgb[2], 0.8]] },
                    { name: 'opaque front', layers: [[6, rgb[0], 1], [4, rgb[1], 0.9], [0, rgb[2], 0.8]] }
                ].map(test => ({ ...test, pixel: scene(test.layers, 0), ...order() }));
                const image = new Image(); image.src = viewer.pngURI(); await image.decode();
                const pngDifference = diff(capture(), capture(viewer, image));

                const tailLayers = [[2, rgb[2], 0.4], [0, rgb[1], 0.6], [-2, rgb[0], 0.2]];
                viewer.setTransparencyMode('weighted'); const weightedTail = scene(tailLayers, 0);
                viewer.setTransparencyMode('hybrid');
                const tails = [0.4, 0.99].map(secondAlpha => ({ secondAlpha,
                    pixel: scene([[6, rgb[0], 0.3], [4, rgb[1], secondAlpha], ...tailLayers], 0), ...order() }));

                // Several fragments of one mesh must peel just like separate objects.
                clear();
                const vertices = [], normals = [], faces = [], colors = [];
                for (let layer = 0; layer < 3; layer++) {
                    const z = 6 - 3 * layer;
                    vertices.push({ x: -12, y: -12, z }, { x: 12, y: -12, z }, { x: 0, y: 18, z });
                    for (let vertex = 0; vertex < 3; vertex++) {
                        normals.push({ x: 0, y: 0, z: 1 }); colors.push($3Dmol.CC.color(rgb[layer]));
                    }
                    faces.push(3 * layer, 3 * layer + 1, 3 * layer + 2);
                }
                viewer.addCustom({ vertexArr: vertices, normalArr: normals, faceArr: faces, color: colors, opacity: 0.5 });
                viewer.render(); const sameMesh = { pixel: mean(capture()), ...order() };
                viewer.setProjection('perspective'); const perspective = order(); viewer.setProjection('orthographic');
                viewer.setTransparencyMode('exact');
                const adaptive = { mesh: { ...traceFrame(), pixel: mean(capture()) }, cases: [] };
                if (backend === 'hybrid') {
                    // The private depth test must select the next layer even
                    // when an explicit mesh disables its normal depth test.
                    const material = viewer.scene.__webglObjects[0].object.material;
                    material.depthTest = false;
                    renderer.render(viewer.scene, viewer.camera);
                    adaptive.meshNoDepthTest = mean(capture());
                    material.depthTest = true;
                    check('peel depth test');
                }
                viewer.setTransparencyMode('hybrid');

                let fallback;
                if (backend === 'hybrid') {
                    viewer.setTransparencyMode('weighted');
                    const expected = scene([[6, rgb[0], 0.3], [4, rgb[1], 0.99], [0, rgb[2], 0.6]], 0);
                    viewer.setTransparencyMode('hybrid');
                    renderer.releaseHybridTransparency();
                    const prepare = renderer.prepareHybridTransparency, createTexture = gl.createTexture;
                    renderer.prepareHybridTransparency = function (...args) {
                        renderer.prepareHybridTransparency = prepare;
                        let fail = true;
                        gl.createTexture = function () { if (fail) { fail = false; return null; } return createTexture.call(gl); };
                        try { return prepare.apply(this, args); } finally { gl.createTexture = createTexture; }
                    };
                    const originalWarn = console.warn, messages = [];
                    console.warn = (...args) => { messages.push(args.join(' ')); originalWarn(...args); };
                    viewer.render(); const pixel = mean(capture()), effective = viewer.getEffectiveTransparencyMode();
                    viewer.render(); viewer.render();
                    const repeated = mean(capture()), warningCount = messages.length;
                    viewer.setTransparencyMode('hybrid'); viewer.render();
                    fallback = { expected, pixel, repeated, effective, warningCount, messages,
                        recovered: viewer.getEffectiveTransparencyMode(), recoveredPixel: mean(capture()) };
                    console.warn = originalWarn; check('allocation fallback');
                }

                const peelLayers = [
                    [10, rgb[0], 0.18], [6, rgb[1], 0.27], [2, rgb[2], 0.36],
                    [-2, rgb[0], 0.45], [-6, rgb[1], 0.6], [-10, rgb[2], 0.72]
                ];
                const configured = [], accumulatorFallback = {};
                if (backend === 'hybrid') {
                    viewer.setTransparencyMode('hybrid'); viewer.setDepthPeelLayers(2);
                    scene(peelLayers, 0);
                    const textures = [...renderer._hybridColorTextures, ...renderer._hybridDepthTextures];
                    const programs = [renderer._hybridCompositeProgram, renderer._hybridAccumProgram];
                    for (const backgroundAlpha of [0, 0.35, 1]) for (const count of [1, 3, 2, 8, 4, 16, 1, 6]) {
                        viewer.setDepthPeelLayers(count);
                        viewer.setTransparencyMode('weighted');
                        const tail = scene(peelLayers.slice(count), backgroundAlpha);
                        viewer.setTransparencyMode('hybrid');
                        const pixel = scene(peelLayers, backgroundAlpha), stability = order();
                        const current = [...renderer._hybridColorTextures, ...renderer._hybridDepthTextures];
                        const textureReuse = current.length === 4 && current.every((texture, i) => texture === textures[i]);
                        const programReuse = programs[0] === renderer._hybridCompositeProgram && programs[1] === renderer._hybridAccumProgram;
                        configured.push({ count, backgroundAlpha, pixel, tail, ...stability,
                            requested: viewer.getDepthPeelLayers(), effective: viewer.getEffectiveTransparencyMode(), textureReuse, programReuse });
                    }
                    viewer.setDepthPeelLayers(3);
                    viewer.setTransparencyMode('weighted'); const expected = scene(peelLayers, 0);
                    viewer.setTransparencyMode('hybrid'); renderer.releaseHybridTransparency();
                    const build = renderer.buildProgram, messages = [], warn = console.warn;
                    renderer.buildProgram = function (fragment, ...args) {
                        if (fragment.includes('hybridPeelColor')) {
                            renderer.buildProgram = build;
                            return null;
                        }
                        return build.call(this, fragment, ...args);
                    };
                    console.warn = (...args) => { messages.push(args.join(' ')); warn(...args); };
                    viewer.render();
                    Object.assign(accumulatorFallback, { expected, pixel: mean(capture()),
                        effective: viewer.getEffectiveTransparencyMode(), count: viewer.getDepthPeelLayers() });
                    viewer.render();
                    accumulatorFallback.repeated = mean(capture()); accumulatorFallback.messages = messages;
                    viewer.setTransparencyMode('hybrid'); viewer.render();
                    accumulatorFallback.recovered = viewer.getEffectiveTransparencyMode();
                    accumulatorFallback.recoveredPixel = mean(capture());
                    console.warn = warn; renderer.buildProgram = build;
                    check('accumulator fallback');

                    // Changing depth complexity and background alpha must affect this
                    // frame, even when hybrid is configured to peel only one layer.
                    viewer.setDepthPeelLayers(1); viewer.setTransparencyMode('exact');
                    clear(); triangle(viewer, 0, rgb[0], 1);
                    adaptive.opaqueOnly = traceFrame();
                    const occluded = [[10, rgb[0], 0], [6, rgb[1], 1], [2, rgb[2], 0.6]];
                    for (const [layers, count, alpha] of [
                        [peelLayers, 6, 0], [occluded, 0, 0], [peelLayers.slice(0, 1), 1, 0.35],
                        [[peelLayers[0], ...occluded], 1, 0], [peelLayers.slice(0, 5), 5, 1],
                        [peelLayers, 6, 0.35], [peelLayers, 6, 1], [peelLayers, 6, 0]
                    ]) {
                        clear(); viewer.setBackgroundColor('black', alpha);
                        layers.forEach(([z, color, opacity]) => triangle(viewer, z, color, opacity));
                        adaptive.cases.push({ layers, count, alpha, ...traceFrame(), pixel: mean(capture()), ...order() });
                    }
                    adaptive.configured = viewer.getDepthPeelLayers();
                    adaptive.otherModes = {};
                    for (const mode of ['single', 'weighted', 'hybrid']) {
                        viewer.setTransparencyMode(mode); adaptive.otherModes[mode] = traceFrame();
                    }

                    // An unsuccessful readPixels leaves the destination untouched.
                    // Discard the count, replay weighted, and allow an explicit retry.
                    viewer.setTransparencyMode('exact');
                    renderer.releaseWeightedTransparency();
                    viewer.render(); adaptive.weightedAllocated = !!renderer._oitFramebuffer;
                    const read = gl.readPixels, failedReads = [];
                    console.warn = (...args) => { failedReads.push(args.join(' ')); warn(...args); };
                    gl.readPixels = () => {};
                    viewer.render();
                    adaptive.failure = { mode: viewer.getEffectiveTransparencyMode(), pixel: mean(capture()), expected, messages: failedReads };
                    gl.readPixels = read;
                    viewer.render(); adaptive.failure.repeated = mean(capture());
                    viewer.setTransparencyMode('exact');
                    adaptive.retry = { ...traceFrame(), pixel: mean(capture()) };
                    console.warn = warn;

                    // The deepest stack covers just the top-right pixel, exercising
                    // both trailing texels of a non-square, odd-sized max reduction.
                    clear(); viewer.container.style.width = '193px'; viewer.container.style.height = '129px';
                    viewer.resize(); viewer.setBackgroundColor('black', 0);
                    const origin = viewer.modelToScreen({ x: 0, y: 0, z: 0 });
                    const corner = [[192.1, 0.9], [192.9, 0.9], [192.5, 0.1]].map(([x, y]) =>
                        viewer.screenOffsetToModel(x - origin.x, y - origin.y));
                    for (const [z, color, opacity] of peelLayers) viewer.addCustom({
                        vertexArr: corner.map(({ x, y }) => ({ x, y, z })),
                        normalArr: corner.map(() => ({ x: 0, y: 0, z: 1 })), faceArr: [0, 1, 2], color, opacity
                    });
                    adaptive.edge = traceFrame();
                    const edge = capture();
                    adaptive.edge.dimensions = [edge.width, edge.height];
                    adaptive.edge.pixel = Array.from(edge.pixels.slice(4 * (edge.width - 1), 4 * edge.width));
                    adaptive.edge.covered = edge.pixels.filter((value, i) => i % 4 === 3 && value).length;
                    clear(); viewer.container.style.width = viewer.container.style.height = '192px'; viewer.resize();
                    viewer.setTransparencyMode('hybrid');
                    viewer.setDepthPeelLayers(2);
                }

                const models = [];
                if (backend === 'hybrid') for (const style of ['sphere', 'stick']) {
                    clear(); viewer.setBackgroundColor('black', 0);
                    const model = viewer.addModel();
                    model.addAtoms([6, 0].flatMap((z, layer) => [
                        { elem: 'C', x: -0.7, y: 0, z, bonds: [layer * 2 + 1], bondOrder: [2] },
                        { elem: 'O', x: 0.7, y: 0, z, bonds: [layer * 2], bondOrder: [2] }
                    ]));
                    model.setOpacityAnimated(true);
                    model.setStyle({ index: [0, 1] }, { [style]: { color: 'red', radius: style === 'sphere' ? 1.5 : 0.65, opacity: 0.99 } });
                    model.setStyle({ index: [2, 3] }, { [style]: { color: 'blue', radius: style === 'sphere' ? 1.5 : 0.65, opacity: 0.5 } });
                    viewer.zoomTo(); viewer.zoom(1.4); viewer.render();
                    const samples = [];
                    for (const alpha of [0, 0.5, 0.9, 0.99, 0.999, 1]) {
                        model.syncAtomOpacities(atom => atom.index < 2 ? alpha : 0.5); viewer.render();
                        const image = capture();
                        samples.push({ alpha, pixel: mean(image), coveredAlpha: coveredAlpha(image), ...order() });
                    }
                    models.push({ style, samples, shaders: [...new Set(viewer.scene.__webglObjects.map(record => record.object.material.shaderID))] });
                }
                viewer.setDepthPeelLayers(3);
                clear(); triangle(viewer, 6, rgb[0], 0.3); triangle(viewer, 4, rgb[1], 0.99); triangle(viewer, 0, rgb[2], 0.6);
                viewer.zoomTo(); viewer.zoom(1.6);
                const modes = {}, restored = {};
                for (const mode of ['single', 'weighted', 'hybrid']) { viewer.setTransparencyMode(mode); viewer.render(); modes[mode] = capture(); }
                for (const mode of ['single', 'weighted', 'hybrid']) {
                    viewer.setTransparencyMode(mode); viewer.render(); restored[mode] = diff(modes[mode], capture());
                }
                viewer.container.style.width = '240px'; viewer.container.style.height = '160px';
                viewer.resize(); viewer.render(); const resized = capture();
                viewer.container.style.width = viewer.container.style.height = '192px'; viewer.resize(); viewer.render();
                const resizeRestored = diff(modes.hybrid, capture()); check('resize');

                const host = document.createElement('div'); host.style.cssText = 'position:relative;width:576px;height:192px';
                document.body.appendChild(host);
                const grid = $3Dmol.createViewerGrid(host, { rows: 1, cols: 3, control_all: true },
                    { backgroundColor: 'black', antialias: true, upscale: false, disableFog: true })[0];
                const modeNames = ['single', 'weighted', 'hybrid'];
                grid.forEach((v, i) => {
                    v.setTransparencyMode(modeNames[i]); v.setProjection('orthographic');
                    triangle(v, 6, rgb[0], 0.3); triangle(v, 4, rgb[1], 0.99); triangle(v, 0, rgb[2], 0.6);
                    v.zoomTo(); v.zoom(1.6);
                });
                grid[0].addLabel('modes', { useScreen: true, position: { x: 15, y: 15, z: 0 }, inFront: true,
                    fontColor: 'white', showBackground: false });
                grid.forEach(v => grid.forEach(other => { if (other !== v) v.linkViewer(other); }));
                grid.forEach(v => v.render()); const gridBefore = capture(grid[0]);
                const gridPixels = grid.map((v, i) => mean(gridBefore, i, 3));
                for (let i = 0; i < 3; i++) {
                    grid[0].getRenderer().render(grid[0].scene, grid[0].camera);
                    grid[2].getRenderer().render(grid[2].scene, grid[2].camera);
                }
                const gridAfter = capture(grid[0]);
                const neighboringCells = diff(gridBefore, gridAfter, 0, gridBefore.width * 2 / 3);
                const stableCell = diff(gridBefore, gridAfter, gridBefore.width * 2 / 3, gridBefore.width);
                const gridView = grid[0].getView();
                grid[2].rotate(12, 'y'); grid[2].render();
                const linked = grid.map(v => v.getView()); check('grid', grid[0].getRenderer().getContext());
                let layerGrid;
                if (backend === 'hybrid') {
                    const counts = [1, 3, 8];
                    grid.forEach(v => v.setView(gridView));
                    grid.forEach((v, i) => {
                        v.removeAllShapes(); v.setTransparencyMode('hybrid'); v.setDepthPeelLayers(counts[i]);
                        v.setBackgroundColor('black', 0);
                        peelLayers.forEach(([z, color, alpha]) => triangle(v, z, color, alpha));
                        v.zoomTo(); v.zoom(1.6); v.setSlab(-30, 30); v.render();
                    });
                    grid.forEach(v => v.render());
                    const isolatedHost = document.createElement('div');
                    isolatedHost.style.cssText = 'position:relative;width:192px;height:192px';
                    document.body.appendChild(isolatedHost);
                    const isolated = $3Dmol.createViewer(isolatedHost, { backgroundColor: 'black', backgroundAlpha: 0,
                        transparencyMode: 'hybrid', antialias: true, upscale: false, disableFog: true });
                    isolated.setProjection('orthographic');
                    peelLayers.forEach(([z, color, alpha]) => triangle(isolated, z, color, alpha));
                    const referencePixels = grid.map((v, i) => {
                        isolated.setDepthPeelLayers(counts[i]); isolated.setView(v.getView()); isolated.setSlab(-30, 30);
                        isolated.render(); return mean(capture(isolated));
                    });
                    check('independent peel grid reference', isolated.getRenderer().getContext());
                    isolated.destroy(); isolatedHost.remove();
                    const before = capture(grid[0]);
                    const pixels = grid.map((v, i) => mean(before, i, 3));
                    grid[1].setDepthPeelLayers(2); grid[1].render();
                    grid[1].setDepthPeelLayers(3); grid[1].render();
                    const after = capture(grid[0]);
                    layerGrid = { counts: grid.map(v => v.getDepthPeelLayers()), pixels, referencePixels,
                        restored: diff(before, after), effective: grid.map(v => v.getEffectiveTransparencyMode()) };
                    check('peel-count grid', grid[0].getRenderer().getContext());
                    grid[1].setTransparencyMode('exact');
                    adaptive.grid = traceFrame(grid[1]);
                    const changed = capture(grid[0]);
                    adaptive.grid.pixel = mean(changed, 1, 3);
                    adaptive.grid.left = diff(after, changed, 0, changed.width / 3);
                    adaptive.grid.right = diff(after, changed, 2 * changed.width / 3, changed.width);
                    grid[1].setTransparencyMode('hybrid'); grid[1].render();
                    adaptive.grid.restored = diff(after, capture(grid[0]));
                }
                const output = { opaque, sweeps, effective, cases, pngDifference, weightedTail, tails, sameMesh, perspective, fallback,
                    models, peelLayers, configured, accumulatorFallback, layerGrid, adaptive, restored, resized: [resized.width, resized.height], resizeRestored, gridPixels,
                    neighboringCells, stableCell, linked, glErrors, requested: viewer.getTransparencyMode() };
                grid.forEach(v => v.destroy()); viewer.destroy(); return output;
            }, backend);
            const near = (actual, expected, tolerance, description) => assert.ok(Math.abs(actual - expected) <= tolerance,
                `${backend}: ${description}; expected ${expected}, received ${actual}`);
            assert.equal(result.requested, 'hybrid');
            assert.equal(result.effective, backend === 'hybrid' ? 'hybrid' : 'single', JSON.stringify({ warnings, errors }));
            const premult = pixel => pixel.slice(0, 3).map(value => value * pixel[3] / 255).concat(pixel[3]);
            function exact(layers) {
                const output = [0, 0, 0, 0]; let transmission = 1;
                for (const [, color, alpha] of layers) {
                    const colorIndex = [0xff0000, 0x00ff00, 0x0000ff].indexOf(color);
                    for (let c = 0; c < 3; c++) output[c] += result.opaque[colorIndex][c] * alpha * transmission;
                    transmission *= 1 - alpha;
                }
                output[3] = (1 - transmission) * 255; return output;
            }
            function vector(actual, expected, description, tolerance = 3) {
                actual.forEach((value, c) => near(value, expected[c], tolerance, `${description} channel ${c}`));
            }
            function checkExact(frame, count, expected, description) {
                assert.equal(frame.mode, 'exact', description);
                assert.deepEqual(frame.events, ['draw', { width: 1, height: 1, count }, ...Array(count).fill('draw')],
                    description + ' must count once, read once and peel to completion without a weighted tail');
                vector(premult(frame.pixel), expected, description);
            }
            const adaptive = result.adaptive;
            if (backend === 'hybrid') {
                for (const test of result.cases) {
                    vector(premult(test.pixel), exact(test.layers), test.name);
                    assert.equal(test.repeated, 0, test.name + ' repeats');
                    assert.ok(test.reversed <= 2, test.name + ' order invariance');
                }
                for (const sample of result.sweeps) {
                    vector(premult(sample.pixel), exact([[6, 0xff0000, sample.alpha], [2, 0x0000ff, 0.5]]), 'alpha ' + sample.alpha);
                    assert.ok(sample.reversed <= 2, 'sweep order invariance'); assert.equal(sample.repeated, 0);
                }
                for (const test of result.tails) {
                    const front = exact([[6, 0xff0000, 0.3], [4, 0x00ff00, test.secondAlpha]]), tail = premult(result.weightedTail);
                    const expected = front.map((value, c) => value + tail[c] * 0.7 * (1 - test.secondAlpha));
                    vector(premult(test.pixel), expected, 'weighted tail behind two exact layers, second alpha ' + test.secondAlpha);
                    assert.ok(test.reversed <= 2); assert.equal(test.repeated, 0);
                }
                vector(premult(result.sameMesh.pixel), exact([[6, 0xff0000, 0.5], [3, 0x00ff00, 0.5], [0, 0x0000ff, 0.5]]),
                    'three fragments within one custom mesh');
                assert.equal(result.sameMesh.repeated, 0); assert.ok(result.sameMesh.reversed <= 2);
                assert.equal(result.perspective.repeated, 0); assert.ok(result.perspective.reversed <= 2);
                assert.equal(result.fallback.effective, 'weighted'); assert.equal(result.fallback.recovered, 'hybrid');
                assert.equal(result.fallback.warningCount, 1); assert.match(result.fallback.messages[0], /hybrid.*weighted/i);
                vector(result.fallback.pixel, result.fallback.expected, 'failed hybrid target replays weighted', 1);
                vector(result.fallback.repeated, result.fallback.pixel, 'cached weighted fallback is stable', 0);
                vector(premult(result.fallback.recoveredPixel), exact([[6, 0xff0000, 0.3], [4, 0x00ff00, 0.99], [0, 0x0000ff, 0.6]]),
                    'explicit hybrid retry restores exact layers');
                const highFront = result.sweeps.find(sample => sample.alpha === 0.99).pixel;
                assert.ok(highFront[2] > 0.5 && highFront[2] < 3,
                    'A 99% front layer must preserve about 1% rear transmission without an opaque cutoff');
                for (const model of result.models) {
                    if (model.style === 'stick') {
                        assert.ok(model.shaders.includes('stickimposter')); assert.ok(model.shaders.includes('sphereimposter'));
                    }
                    for (const sample of model.samples) {
                        assert.ok(sample.reversed <= 2, `${model.style} order invariance`); assert.equal(sample.repeated, 0);
                        if (sample.alpha >= 0.99) assert.ok(sample.pixel[2] <= 3, `${model.style}: near-opaque front blocks blue`);
                        if (sample.alpha === 0) assert.ok(sample.pixel[2] > 30 && sample.pixel[0] < 3, `${model.style}: invisible front exposes blue`);
                        if (sample.alpha === 1) {
                            assert.ok(sample.coveredAlpha.count > 0, `${model.style}: opaque endpoint covers pixels`);
                            assert.equal(sample.coveredAlpha.minimum, 255, `${model.style}: opaque endpoint is solid at every covered pixel`);
                        }
                    }
                }
                const exactAll = exact(result.peelLayers);
                checkExact(adaptive.mesh, 3, exact([[6, 0xff0000, 0.5], [3, 0x00ff00, 0.5], [0, 0x0000ff, 0.5]]),
                    'Exact counts fragments from a single mesh');
                assert.deepEqual(adaptive.opaqueOnly, { mode: 'exact', events: [] }, 'Opaque-only frames skip counting');
                vector(adaptive.meshNoDepthTest, adaptive.mesh.pixel, 'Peeling with material depth test disabled');
                for (const test of adaptive.cases) {
                    const expected = exact(test.layers);
                    expected[3] += (255 - expected[3]) * test.alpha;
                    checkExact(test, test.count, expected, `Exact ${test.count} layers, background alpha ${test.alpha}`);
                    assert.equal(test.repeated, 0); assert.ok(test.reversed <= 2, 'Exact order invariance');
                }
                assert.equal(adaptive.configured, 1, 'Exact mode preserves the configured hybrid count');
                for (const [mode, trace] of Object.entries(adaptive.otherModes)) {
                    assert.equal(trace.mode, mode);
                    assert.ok(trace.events.every(event => event === 'draw'), mode + ' must avoid count readbacks');
                }
                assert.equal(adaptive.weightedAllocated, false, 'Successful exact renders skip weighted targets');
                assert.equal(adaptive.failure.mode, 'weighted');
                assert.equal(adaptive.failure.messages.length, 1);
                assert.match(adaptive.failure.messages[0], /exact.*weighted/i);
                vector(adaptive.failure.pixel, adaptive.failure.expected, 'Count failure replays weighted', 1);
                vector(adaptive.failure.repeated, adaptive.failure.pixel, 'Count failure stays on weighted', 0);
                checkExact(adaptive.retry, 6, exactAll, 'Explicit retry after failed count');
                assert.deepEqual(adaptive.edge.dimensions, [193, 129]);
                assert.equal(adaptive.edge.covered, 1, 'Only one pixel should contain the maximum depth');
                checkExact(adaptive.edge, 6, exactAll, 'Last texel in both axes of odd-sized buffer');
                checkExact(adaptive.grid, 6, exactAll, 'Shared grid center cell');
                assert.equal(adaptive.grid.left, 0); assert.equal(adaptive.grid.right, 0);
                assert.equal(adaptive.grid.restored, 0, 'Exact mode restores viewport and grid state');
                for (const test of result.configured) {
                    const front = exact(result.peelLayers.slice(0, test.count));
                    const transmission = result.peelLayers.slice(0, test.count).reduce((value, layer) => value * (1 - layer[2]), 1);
                    const tail = premult(test.tail);
                    vector(premult(test.pixel), front.map((value, c) => value + transmission * tail[c]),
                        `${test.count} exact layers plus weighted tail at background alpha ${test.backgroundAlpha}`);
                    if (test.count >= result.peelLayers.length) {
                        const expected = exactAll.slice(); expected[3] += (255 - expected[3]) * test.backgroundAlpha;
                        vector(premult(test.pixel), expected, `${test.count} layers matches complete source-over`);
                    }
                    assert.equal(test.requested, test.count); assert.equal(test.effective, 'hybrid');
                    assert.equal(test.textureReuse, true, 'Layer changes reuse four textures');
                    assert.equal(test.programReuse, true, 'Layer changes do not compile programs');
                    assert.equal(test.repeated, 0, 'Configured count repeats'); assert.ok(test.reversed <= 2, 'Configured count order invariance');
                }
                const lowCount = result.configured.find(test => test.count === 1 && test.backgroundAlpha === 0);
                assert.ok(premult(lowCount.pixel).slice(0, 3).some((value, c) => Math.abs(value - exactAll[c]) > 4),
                    'Six-layer fixture distinguishes a one-peel weighted remainder from full sorting');
                const acc = result.accumulatorFallback;
                assert.equal(acc.effective, 'weighted'); assert.equal(acc.recovered, 'hybrid'); assert.equal(acc.count, 3);
                assert.equal(acc.messages.length, 1); assert.match(acc.messages[0], /hybrid.*weighted/i);
                vector(acc.pixel, acc.expected, 'Failed accumulator shader replays weighted', 1);
                vector(acc.repeated, acc.pixel, 'Accumulator fallback repeats', 0);
                const three = result.configured.find(test => test.count === 3 && test.backgroundAlpha === 0);
                vector(acc.recoveredPixel, three.pixel, 'Explicit mode retry recovers configured count', 1);
                assert.deepEqual(result.layerGrid.counts, [1, 3, 8]);
                assert.deepEqual(result.layerGrid.effective, ['hybrid', 'hybrid', 'hybrid']);
                assert.equal(result.layerGrid.restored, 0, 'Shared grid count switching restores pixels without touching neighbors');
                result.layerGrid.pixels.forEach((pixel, i) => {
                    vector(premult(pixel), premult(result.layerGrid.referencePixels[i]), `Grid cell ${i} uses its own peel count`);
                });
                assert.ok(result.gridPixels[2][1] > result.gridPixels[2][0] * 1.8, 'Hybrid grid resolves exact green second layer');
            } else {
                assert.equal(adaptive.mesh.mode, 'single', 'Unsupported exact uses legacy blending');
                assert.ok(warnings.some(message => /single-layer/i.test(message)));
                const sample = result.sweeps.find(value => value.alpha === 0.5).pixel;
                near(sample[3], 255 * 0.25, 2, 'Unsupported hybrid retains legacy alpha');
                assert.ok(sample[0] > 30 && sample[2] < 3, 'Unsupported hybrid uses nearest-layer legacy blending');
            }
            assert.equal(result.pngDifference, 0);
            Object.values(result.restored).forEach(value => assert.equal(value, 0, 'Mode switch restores pixels'));
            assert.deepEqual(result.resized, [240, 160]); assert.equal(result.resizeRestored, 0);
            assert.equal(result.neighboringCells, 0); assert.equal(result.stableCell, 0);
            assert.deepEqual(result.linked[0], result.linked[2]); assert.deepEqual(result.linked[1], result.linked[2]);
            assert.deepEqual(result.glErrors, []); assert.deepEqual(errors, []);
            console.log(`${backend}: hybrid and exact layers, fixed-memory reuse, opacity endpoints, tail, occlusion, model imposters, RGBA, order, grids, resize, fallback and mode switching passed.`);
            await page.close();
        }
    } finally { await browser.close(); }
})().catch(error => { console.error(error); process.exitCode = 1; });
