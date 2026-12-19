// Run after generate:tests and a core build. Exercises the real sequential
// comparison harness with local examples, without downloading reference images.
'use strict';

const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const puppeteer = require('puppeteer');
const root = path.resolve(__dirname, '../..');
const bundle = path.resolve(process.argv[2] || path.join(root, 'build/3Dmol.js'));
const intentionalError = 'Intentional render-harness grid failure';

(async () => {
    const browser = await puppeteer.launch({ headless: true, args: ['--no-sandbox', '--enable-unsafe-swiftshader'] });
    try {
        const page = await browser.newPage(), errors = [], unexpectedRequests = [];
        page.on('pageerror', error => { if (!error.message.includes(intentionalError)) errors.push(error.message); });
        page.on('console', message => {
            if (message.type() === 'error' && !message.text().includes(intentionalError)) errors.push(message.text());
        });
        await page.setViewport({ width: 1400, height: 1000, deviceScaleFactor: 1 });
        await page.setRequestInterception(true);
        page.on('request', async request => {
            if (request.url().startsWith('data:')) { await request.continue(); return; }
            if (request.url() === 'https://render-harness.test/tests/auto/data/pr866-overlap.sdf') {
                await request.respond({ status: 200, contentType: 'text/plain', headers: { 'Access-Control-Allow-Origin': '*' },
                    body: fs.readFileSync(path.join(root, 'tests/auto/data/pr866-overlap.sdf')) });
            } else if (request.url().startsWith('https://render-harness.test/tests/glcheck/reference-images/')) {
                // The comparison itself is stubbed; these satisfy the table's <img> tags.
                await request.respond({ status: 200, contentType: 'image/png', body: Buffer.from(
                    'iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAYAAAAfFcSJAAAADUlEQVQIHWP4z8DwHwAFgAI/ScLbtAAAAABJRU5ErkJggg==', 'base64') });
            } else { unexpectedRequests.push(request.url()); await request.abort(); }
        });
        await page.setContent('<base href="https://render-harness.test/tests/auto/tests.html">'
            + '<div id="summary"><button id="sorttable"></button><button id="download" disabled></button><ul id="summary_list"></ul></div>'
            + '<table id="tests"><tbody id="tests_table"></tbody></table>'
            + '<div id="gldiv" style="width:400px;height:400px;position:relative;visibility:hidden;background-color:white"></div>');
        await page.addStyleTag({ path: path.join(root, 'tests/auto/style.css') });
        await page.addScriptTag({ path: path.join(root, 'node_modules/jquery/dist/jquery.min.js') });
        await page.addScriptTag({ path: bundle });
        await page.addScriptTag({ path: path.join(root, 'tests/auto/build.js') });
        await page.evaluate(intentionalError => {
            const originals = system;
            const probe = window.harnessProbe = {
                entries: [], viewers: new Set(), contexts: new Set(), captures: [], glErrors: [], lateCallbacks: 0,
                baselineSync: $3Dmol.syncSurface, complete: false
            };
            function remember(viewer) {
                if (!viewer || probe.viewers.has(viewer)) return;
                probe.viewers.add(viewer);
                if (!viewer.isDestroyed()) {
                    probe.contexts.add(viewer.getRenderer().getContext());
                    const grid = viewer.getConfig().viewers;
                    if (grid) grid.forEach(row => row.forEach(remember));
                }
            }
            function rememberCanvases() {
                document.querySelectorAll('canvas').forEach(canvas => remember(canvas._3dmol_viewer));
            }
            function checkGL(stage) {
                probe.contexts.forEach(gl => {
                    for (let code = gl.getError(); code !== gl.NO_ERROR; code = gl.getError()) probe.glErrors.push({ stage, code });
                });
            }
            function entry(name, viewer) {
                rememberCanvases(); remember(viewer);
                const container = document.getElementById('gldiv'), style = getComputedStyle(container);
                probe.entries.push({ name, width: parseFloat(style.width), height: parseFloat(style.height),
                    background: style.backgroundColor, backgroundImage: style.backgroundImage,
                    syncSurface: $3Dmol.syncSurface,
                    failureGlobalPresent: Object.prototype.hasOwnProperty.call(window, 'leakedByFailure'),
                    priorViewersDestroyed: Array.from(probe.viewers).filter(old => old !== viewer).every(old => old.isDestroyed()) });
            }
            function gallery(name, scenario, duplicate) {
                return (viewer, callback) => {
                    entry(name, viewer);
                    scenario(viewer, result => {
                        rememberCanvases(); remember(result); checkGL(name);
                        callback(result);
                        if (duplicate) {
                            callback(result);
                            setTimeout(() => { probe.lateCallbacks++; callback(result); }, 40);
                        }
                    });
                };
            }
            function control(name) {
                return (viewer, callback) => {
                    entry(name, viewer);
                    viewer.setBackgroundColor('white'); viewer.setProjection('orthographic');
                    viewer.addModel('1\nround sphere\nC 0 0 0\n', 'xyz');
                    viewer.setStyle({}, { sphere: { radius: 2, color: 'red' } });
                    viewer.zoomTo(); viewer.zoom(0.8); viewer.render(); checkGL(name);
                    callback(viewer);
                };
            }
            window.system = {
                a_individual: gallery('individual', originals.testindividualopacity, true),
                b_control: control('after individual'),
                c_background: gallery('background', originals.testtransparentbackground, false),
                d_control: control('after background'),
                e_peels: gallery('peel layers', originals.testdepthpeellayers, false),
                f_control: control('after peel layers'),
                g_exact: gallery('exact', originals.testexacttransparency, false),
                h_control: control('after exact'),
                i_failure(viewer) {
                    entry('failure', viewer);
                    const container = document.getElementById('gldiv');
                    container.style.cssText = 'width:720px;height:240px;position:relative;background:magenta';
                    $3Dmol.setSyncSurface(true);
                    window.leakedByFailure = true;
                    const grid = $3Dmol.createViewerGrid(container, { rows: 1, cols: 2, control_all: true });
                    grid[0].forEach(panel => {
                        remember(panel);
                        panel.addSphere({ center: { x: 0, y: 0, z: 0 }, radius: 2, color: 'blue' });
                        panel.zoomTo(); panel.render();
                    });
                    // Dispatch through the real installed handler; DevTools can mask
                    // errors thrown from evaluated scripts as cross-origin failures.
                    checkGL('failure');
                    window.dispatchEvent(new ErrorEvent('error', { message: intentionalError,
                        error: new Error(intentionalError), cancelable: true }));
                },
                j_control: control('after failure')
            };
            window.JSZip = class {
                file(name, data) { probe.captures.push({ name, data }); }
                async generateAsync() { checkGL('finished'); probe.complete = true; return new Blob(); }
            };
            window.resemble = source => {
                const comparison = {
                    compareTo() { return comparison; }, set3DmolTolerances() { return comparison; },
                    scaleToSameSize() { return comparison; },
                    onComplete(callback) {
                        setTimeout(() => callback({ rawMisMatchPercentage: 0, getImageDataUrl: () => source }), 0);
                        return comparison;
                    }
                };
                return comparison;
            };
            resemble.outputSettings = () => {};
        }, intentionalError);
        await page.addScriptTag({ path: path.join(root, 'tests/auto/test.js') });
        // waitForFunction lazily adds enumerable Puppeteer globals, which would
        // interfere with the actual harness's deliberate global-leak detection.
        const deadline = Date.now() + 60000;
        while (!await page.evaluate(() => harnessProbe.complete && harnessProbe.lateCallbacks === 1)) {
            assert.ok(Date.now() < deadline, 'Sequential render harness did not finish within 60 seconds');
            await new Promise(resolve => setTimeout(resolve, 100));
        }
        const result = await page.evaluate(async () => {
            const probe = harnessProbe;
            const images = await Promise.all(probe.captures.map(async capture => {
                const image = new Image(); image.src = 'data:image/png;base64,' + capture.data; await image.decode();
                const canvas = document.createElement('canvas'); canvas.width = image.width; canvas.height = image.height;
                const context = canvas.getContext('2d', { willReadFrequently: true }); context.drawImage(image, 0, 0);
                const data = context.getImageData(0, 0, canvas.width, canvas.height).data;
                let minX = canvas.width, maxX = -1, minY = canvas.height, maxY = -1, count = 0;
                for (let y = 0; y < canvas.height; y++) for (let x = 0; x < canvas.width; x++) {
                    const i = 4 * (y * canvas.width + x);
                    if (data[i + 3] > 240 && data[i] > data[i + 1] + 60 && data[i] > data[i + 2] + 60) {
                        minX = Math.min(minX, x); maxX = Math.max(maxX, x);
                        minY = Math.min(minY, y); maxY = Math.max(maxY, y); count++;
                    }
                }
                const displayed = document.querySelector('img[name="' + capture.name.replace('.png', '') + '"]');
                await displayed.decode();
                const rect = displayed.getBoundingClientRect();
                return { name: capture.name, width: image.width, height: image.height,
                    sphereWidth: maxX - minX + 1, sphereHeight: maxY - minY + 1, count,
                    displayedRatio: rect.width / rect.height };
            }));
            return { entries: probe.entries, images, allDestroyed: Array.from(probe.viewers).every(viewer => viewer.isDestroyed()),
                glErrors: probe.glErrors, rows: document.querySelectorAll('tr.examplerow').length,
                failures: Array.from(document.querySelectorAll('#summary_list .erroritem')).map(item => item.textContent),
                syncSurface: $3Dmol.syncSurface, baselineSync: probe.baselineSync,
                remainingCanvases: document.querySelectorAll('#gldiv canvas').length };
        });
        assert.deepEqual(result.entries.map(entry => entry.name), ['individual', 'after individual', 'background', 'after background',
            'peel layers', 'after peel layers', 'exact', 'after exact', 'failure', 'after failure'],
            'Duplicate/late completion must not restart later scenarios');
        for (const entry of result.entries) {
            assert.deepEqual([entry.width, entry.height], [400, 400], `${entry.name}: restore the container dimensions`);
            assert.equal(entry.background, 'rgb(255, 255, 255)', `${entry.name}: restore the container background`);
            assert.equal(entry.backgroundImage, 'none', `${entry.name}: remove the checkerboard background`);
            assert.equal(entry.syncSurface, result.baselineSync, `${entry.name}: restore synchronous-surface configuration`);
            assert.equal(entry.failureGlobalPresent, false, `${entry.name}: remove globals created by a failed example`);
            assert.equal(entry.priorViewersDestroyed, true, `${entry.name}: destroy preceding viewers, including every grid cell`);
        }
        assert.deepEqual(result.images.map(image => image.name), ['a_individual.png', 'b_control.png', 'c_background.png', 'd_control.png',
            'e_peels.png', 'f_control.png', 'g_exact.png', 'h_control.png', 'j_control.png']);
        for (const image of result.images) {
            assert.ok(Math.abs(image.displayedRatio - image.width / image.height) < 0.01,
                `${image.name}: the comparison table must preserve the PNG aspect ratio`);
            if (!image.name.includes('control')) continue;
            assert.deepEqual([image.width, image.height], [800, 800], `${image.name}: DPR 2.001 produces a square 800-pixel raster`);
            assert.ok(image.count > 1000, `${image.name}: visibly render the control sphere`);
            assert.ok(Math.abs(image.sphereWidth / image.sphereHeight - 1) < 0.02,
                `${image.name}: the control sphere must remain round (${image.sphereWidth} by ${image.sphereHeight})`);
        }
        assert.equal(result.rows, 10); assert.equal(result.failures.length, 1, JSON.stringify(result.failures));
        assert.ok(result.failures[0].includes(intentionalError));
        assert.equal(result.allDestroyed, true); assert.equal(result.remainingCanvases, 0);
        assert.equal(result.syncSurface, result.baselineSync); assert.deepEqual(result.glErrors, []);
        assert.deepEqual(errors, []); assert.deepEqual(unexpectedRequests, []);
        console.log(`Sequential render harness passed (${path.basename(bundle)}): opacity/background/peel-count/exact/failing grids, restored layout and globals, viewer cleanup, round spheres, and duplicate/late callbacks.`);
    } finally { await browser.close(); }
})().catch(error => { console.error(error); process.exitCode = 1; });
