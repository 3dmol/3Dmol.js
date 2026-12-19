// Run after building: node tests/webgl/transparent-background-browser.cjs [bundle]
// Check straight-alpha PNG output after labels, volumes, OIT, and presentation.
const assert = require('node:assert/strict');
const path = require('node:path');
const puppeteer = require('puppeteer');
const bundle = path.resolve(process.argv[2] || path.join(__dirname, '../../build/3Dmol.js'));

(async () => {
    const browser = await puppeteer.launch({ headless: true, args: ['--no-sandbox', '--enable-unsafe-swiftshader'] });
    try {
        const page = await browser.newPage(), errors = [];
        page.on('pageerror', error => errors.push(error.message));
        page.on('console', message => { if (message.type() === 'error') errors.push(message.text()); });
        await page.setViewport({ width: 256, height: 256, deviceScaleFactor: 1 });
        await page.setContent('<style>body{margin:0}#viewer{position:relative;width:256px;height:256px}</style><div id="viewer"></div>');
        await page.addScriptTag({ path: bundle });
        const results = await page.evaluate(async () => {
            const results = { labels: [], volumes: [], fallback: null };
            const red = document.createElement('canvas');
            red.width = red.height = 96;
            red.getContext('2d').fillStyle = 'rgba(255,0,0,0.5)';
            red.getContext('2d').fillRect(0, 0, 96, 96);
            const labelAlpha = red.getContext('2d').getImageData(40, 40, 1, 1).data[3] / 255;
            results.labelAlpha = labelAlpha;
            function capture(viewer, image = viewer.getCanvas(), individual = false) {
                const canvas = document.createElement('canvas');
                canvas.width = image.width; canvas.height = image.height;
                const context = canvas.getContext('2d', { willReadFrequently: true });
                context.drawImage(image, 0, 0);
                const sum = [0, 0, 0, 0], samples = [], data = context.getImageData(0, 0, canvas.width, canvas.height).data;
                for (let y = canvas.height / 2 - 4; y < canvas.height / 2 + 4; y++) {
                    for (let x = canvas.width / 2 - 4; x < canvas.width / 2 + 4; x++) {
                        samples.push(Array.from(data.subarray(4 * (y * canvas.width + x), 4 * (y * canvas.width + x) + 4)));
                        for (let c = 0; c < 4; c++) sum[c] += data[4 * (y * canvas.width + x) + c];
                    }
                }
                return individual ? samples : sum.map(value => value / 64);
            }
            async function png(viewer) {
                const image = new Image();
                image.src = viewer.pngURI(); await image.decode();
                return capture(viewer, image);
            }
            function reset(viewer, backgroundAlpha) {
                viewer.removeAllModels(); viewer.removeAllShapes(); viewer.removeAllSurfaces(); viewer.removeAllLabels();
                viewer.setBackgroundColor('blue', backgroundAlpha);
                // Establish a fixed orthographic view without leaving geometry behind.
                viewer.addBox({ center: { x: 0, y: 0, z: 0 }, dimensions: { w: 4, h: 4, d: 4 }, opacity: 0 });
                viewer.zoomTo(); viewer.zoom(1.4); viewer.removeAllShapes();
            }
            function geometry(viewer) {
                viewer.addCustom({
                    vertexArr: [{ x: -12, y: -12, z: -3 }, { x: 12, y: -12, z: -3 }, { x: 0, y: 18, z: -3 }],
                    normalArr: Array.from({ length: 3 }, () => ({ x: 0, y: 0, z: 1 })),
                    faceArr: [0, 1, 2], color: 'green', opacity: 0.25
                });
            }
            function label(viewer, inFront) {
                viewer.addLabel('', { backgroundImage: red, showBackground: false,
                    backgroundWidth: 96, backgroundHeight: 96, alignment: 'center',
                    useScreen: true, inFront, position: { x: 128, y: 128, z: 0 }, resolution: 1 });
            }
            function volume(viewer) {
                const data = new $3Dmol.VolumeData('', 'cube');
                Object.assign(data, { size: { x: 4, y: 4, z: 4 }, unit: { x: 1, y: 1, z: 1 },
                    origin: { x: -2, y: -2, z: -2 }, data: new Float32Array(64).fill(0.5) });
                viewer.addVolumetricRender(data, { subsamples: 1, transferfn: [
                    { value: 0, color: 'red', opacity: 0.2 }, { value: 1, color: 'red', opacity: 0.2 }
                ] });
            }
            for (const mode of ['single', 'weighted', 'hybrid', 'exact']) {
                for (const antialias of mode !== 'single' ? [false, true] : [false]) {
                    const viewer = $3Dmol.createViewer('viewer', { transparencyMode: mode,
                        backgroundColor: 'blue', antialias, disableFog: true });
                    viewer.setProjection('orthographic');
                    for (const backgroundAlpha of [0, 0.4]) for (const withGeometry of [false, true]) {
                        for (const inFront of [false, true]) {
                            reset(viewer, backgroundAlpha);
                            if (withGeometry) geometry(viewer);
                            viewer.render();
                            const base = capture(viewer), basePixels = capture(viewer, undefined, true);
                            label(viewer, inFront); viewer.render();
                            const first = capture(viewer), exported = await png(viewer);
                            viewer.render(); const repeated = capture(viewer);
                            results.labels.push({ mode, effective: viewer.getEffectiveTransparencyMode(), antialias, backgroundAlpha, withGeometry, inFront,
                                base, basePixels, first, exported, repeated, glError: viewer.getRenderer().getContext().getError() });
                        }
                        reset(viewer, backgroundAlpha);
                        if (withGeometry) geometry(viewer);
                        viewer.render(); const base = capture(viewer), basePixels = capture(viewer, undefined, true);
                        volume(viewer); viewer.render();
                        const first = capture(viewer), exported = await png(viewer);
                        viewer.render(); const repeated = capture(viewer);
                        results.volumes.push({ mode, effective: viewer.getEffectiveTransparencyMode(), antialias, backgroundAlpha, withGeometry, base, basePixels,
                            first, exported, repeated, glError: viewer.getRenderer().getContext().getError() });
                    }
                    viewer.destroy();
                }
            }

            // A geometry shader can fail after clearing a premultiplied scene. The
            // fallback must retain its encoding, and warn once rather than per draw.
            const viewer = $3Dmol.createViewer('viewer', { transparencyMode: 'weighted',
                backgroundColor: 'blue', antialias: false, disableFog: true });
            viewer.setProjection('orthographic'); reset(viewer, 0.4);
            geometry(viewer); label(viewer, false);
            const renderer = viewer.getRenderer(), original = renderer.buildProgram;
            let fail = true;
            renderer.buildProgram = function (fragment, vertex, uniforms, parameters) {
                if (fail && parameters.weighted) { fail = false; return null; }
                return original.call(this, fragment, vertex, uniforms, parameters);
            };
            const warnings = [], warn = console.warn;
            console.warn = (...args) => { warnings.push(args.join(' ')); warn(...args); };
            viewer.render(); const first = capture(viewer);
            viewer.render(); const repeated = capture(viewer);
            viewer.render();
            results.fallback = { first, repeated, effective: viewer.getEffectiveTransparencyMode(),
                requested: viewer.getTransparencyMode(), warnings: warnings.length, warningText: warnings.join('\n'),
                glError: renderer.getContext().getError() };
            viewer.setTransparencyMode('weighted'); viewer.render();
            results.fallback.recovered = capture(viewer);
            results.fallback.recoveredMode = viewer.getEffectiveTransparencyMode();
            console.warn = warn; viewer.destroy();
            return results;
        });
        const near = (actual, expected, tolerance, description) => assert.ok(Math.abs(actual - expected) <= tolerance,
            `${description}: expected ${expected}, received ${actual}`);
        const vectorNear = (actual, expected, tolerance, description) => actual.forEach((value, c) =>
            near(value, expected[c], tolerance, `${description}, channel ${c}`));
        function over(foreground, alpha, background) {
            const backgroundAlpha = background[3] / 255;
            const outputAlpha = alpha + backgroundAlpha * (1 - alpha);
            return [0, 1, 2].map(c => outputAlpha ?
                (foreground[c] * alpha + background[c] * backgroundAlpha * (1 - alpha)) / outputAlpha : 0)
                .concat(outputAlpha * 255);
        }
        function mean(colors) {
            return [0, 1, 2, 3].map(c => colors.reduce((sum, color) => sum + color[c], 0) / colors.length);
        }
        for (const result of results.labels) {
            const description = `label ${JSON.stringify({ ...result, base: undefined, basePixels: undefined, first: undefined, exported: undefined, repeated: undefined })}`;
            assert.equal(result.glError, 0, description);
            assert.equal(result.effective, result.mode, description);
            vectorNear(result.exported, result.first, 1, `${description}: PNG matches canvas`);
            if (result.mode !== 'single') {
                const expected = result.inFront ? mean(result.basePixels.map(pixel => over([255, 0, 0], results.labelAlpha, pixel))) :
                    over([255, 0, 0], results.labelAlpha, [0, 0, 255, result.backgroundAlpha * 255]);
                vectorNear(result.first, expected, 3, description);
                vectorNear(result.repeated, result.first, 0, `${description}: redraw stability`);
            }
        }
        // Orthographic rays sample the front face and four unit-spaced interior/end
        // positions through this four-voxel box. Transfer alpha is exactly 51/255.
        const volumeAlpha = 1 - Math.pow(1 - 0.2, 5);
        for (const result of results.volumes) {
            const description = `volume ${JSON.stringify({ ...result, base: undefined, basePixels: undefined, first: undefined, exported: undefined, repeated: undefined })}`;
            assert.equal(result.glError, 0, description);
            assert.equal(result.effective, result.mode, description);
            vectorNear(result.exported, result.first, 1, `${description}: PNG matches canvas`);
            if (result.mode !== 'single') {
                const expected = mean(result.basePixels.map(pixel => over([255, 0, 0], volumeAlpha, pixel)));
                vectorNear(result.first, expected, 4, description);
                vectorNear(result.repeated, result.first, 0, `${description}: redraw stability`);
            }
        }
        const fallbackExpected = over([255, 0, 0], results.labelAlpha, [0, 0, 255, 102]);
        assert.equal(results.fallback.requested, 'weighted');
        assert.equal(results.fallback.effective, 'single');
        assert.equal(results.fallback.warnings, 1);
        assert.match(results.fallback.warningText, /falling back to single-layer transparency/i);
        assert.equal(results.fallback.glError, 0);
        vectorNear(results.fallback.first, fallbackExpected, 3, 'Mid-frame fallback preserves label alpha');
        vectorNear(results.fallback.repeated, results.fallback.first, 0, 'Cached fallback preserves label alpha across frames');
        assert.equal(results.fallback.recoveredMode, 'weighted');
        vectorNear(results.fallback.recovered, fallbackExpected, 3, 'Explicit weighted retry preserves label alpha');
        assert.deepEqual(errors, []);
        console.log(`Transparent-background PNG checks passed: ${results.labels.length} label cases, ${results.volumes.length} volume cases, antialiasing, redraws, and shader fallback.`);
    } finally { await browser.close(); }
})().catch(error => { console.error(error); process.exitCode = 1; });
