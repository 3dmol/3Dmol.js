// Run after building: node tests/webgl/individual-opacity-browser.cjs [bundle]
// Real pixels exercise independent atom alpha, animated updates, and GPU group splits.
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
        await page.setViewport({ width: 640, height: 320, deviceScaleFactor: 1 });
        await page.setContent('<style>body{margin:0}#viewer{position:relative;width:640px;height:320px}</style><div id="viewer"></div>');
        await page.addScriptTag({ path: bundle });
        const results = await page.evaluate(async () => {
            const viewer = $3Dmol.createViewer('viewer', { backgroundColor: 'black', backgroundAlpha: 0,
                antialias: false, disableFog: true });
            viewer.setProjection('orthographic');
            const renderer = viewer.getRenderer(), gl = renderer.getContext();
            const values = [0, 0.25, 0.5, 0.75, 1], xs = [-10, -5, 0, 5, 10];
            let savedView;
            function capture() {
                const canvas = document.createElement('canvas'); canvas.width = 640; canvas.height = 320;
                const context = canvas.getContext('2d', { willReadFrequently: true });
                context.drawImage(viewer.getCanvas(), 0, 0, 640, 320);
                return new Uint8ClampedArray(context.getImageData(0, 0, 640, 320).data);
            }
            function sample(image, point, radius = 8) {
                const screen = viewer.modelToScreen(point), cx = Math.round(screen.x), cy = Math.round(screen.y);
                let count = 0, nonzero = 0, sumAlpha = 0, maxAlpha = 0, minNonzero = 255;
                const color = [0, 0, 0];
                for (let y = cy - radius; y < cy + radius; y++) for (let x = cx - radius; x < cx + radius; x++) {
                    if (x < 0 || x >= 640 || y < 0 || y >= 320) continue;
                    const offset = 4 * (y * 640 + x), alpha = image[offset + 3];
                    sumAlpha += alpha; maxAlpha = Math.max(maxAlpha, alpha); count++;
                    if (alpha > 0) { nonzero++; minNonzero = Math.min(minNonzero, alpha); }
                    for (let c = 0; c < 3; c++) color[c] += image[offset + c];
                }
                return { alpha: sumAlpha / count / 255, maxAlpha: maxAlpha / 255,
                    minNonzero: nonzero ? minNonzero / 255 : 0, covered: nonzero / count,
                    color: color.map(value => value / count), count };
            }
            function points(image, radius = 8) { return xs.map(x => sample(image, { x, y: 0, z: 0 }, radius)); }
            function totalAlpha(image) { let sum = 0; for (let i = 3; i < image.length; i += 4) sum += image[i]; return sum; }
            function reset() { viewer.removeAllModels(); viewer.removeAllShapes(); viewer.removeAllSurfaces(); }
            function model(atoms, style, opacity = 0.99) {
                const m = viewer.addModel(); m.addAtoms(atoms); m.setOpacityAnimated(true);
                m.setStyle({}, { [style]: { color: 'red', radius: style === 'sphere' ? 1.8 : 0.8, opacity } });
                return m;
            }
            function sphereAtoms() { return xs.map(x => ({ elem: 'C', x, y: 0, z: 0, bonds: [], bondOrder: [] })); }
            function fit() { viewer.zoomTo(); viewer.zoom(1.5); viewer.setSlab(-20, 20); }
            const results = [];
            const modes = ['single', 'weighted', 'hybrid', 'exact'];
            for (const mode of modes) {
                viewer.setTransparencyMode(mode); reset();
                const spheres = model(sphereAtoms(), 'sphere'); fit(); viewer.render(); savedView = viewer.getView();
                const originalObject = spheres.renderedMolObj;
                const initialBuffers = viewer.scene.__webglObjects.map(record => record.buffer.__webglAlphaBuffer);
                const updated = spheres.syncAtomOpacities(atom => values[atom.index]); viewer.render();
                const sweep = points(capture());
                spheres.syncAtomOpacities(atom => 1 - values[atom.index]); viewer.render();
                const reversedSweep = points(capture());
                const unchangedGeometry = originalObject === spheres.renderedMolObj && initialBuffers.every((buffer, i) =>
                    buffer === viewer.scene.__webglObjects[i].buffer.__webglAlphaBuffer);

                // Opacity 1 reached in place must cover a translucent object behind it.
                reset();
                const near = model([{ elem: 'C', x: 0, y: 0, z: 2, bonds: [], bondOrder: [] }], 'sphere');
                const far = model([{ elem: 'C', x: 0, y: 0, z: -2, bonds: [], bondOrder: [] }], 'sphere', 0.5);
                far.setStyle({}, { sphere: { color: 'blue', radius: 1.8, opacity: 0.5 } });
                fit(); viewer.render(); near.syncAtomOpacities(() => 1); viewer.render();
                const opaqueAnimated = sample(capture(), { x: 0, y: 0, z: 2 });
                near.syncAtomOpacities(() => 0); viewer.render();
                const invisibleAnimated = sample(capture(), { x: 0, y: 0, z: 2 });

                // Double bonds force separate half-stick and sphere-joint-cap meshes.
                reset();
                const bondAtoms = xs.flatMap((x, i) => [
                    { elem: 'C', x: x - 1.1, y: 0, z: 0, bonds: [2 * i + 1], bondOrder: [2] },
                    { elem: 'O', x: x + 1.1, y: 0, z: 0, bonds: [2 * i], bondOrder: [2] }
                ]);
                const sticks = model(bondAtoms, 'stick'); viewer.setView(savedView); viewer.render();
                const stickObject = sticks.renderedMolObj;
                const meshes = [...new Set(viewer.scene.__webglObjects.map(record => record.object))];
                const shaders = meshes.map(object => object.material.shaderID);
                const stickMeshes = meshes.filter(object => object.material.shaderID === 'stickimposter');
                const caps = meshes.filter(object => object.material.shaderID === 'sphereimposter');
                sticks.syncAtomOpacities(atom => atom.index % 2 ? 1 - values[Math.floor(atom.index / 2)] : values[Math.floor(atom.index / 2)]);
                stickMeshes.forEach(object => { object.visible = false; });
                renderer.render(viewer.scene, viewer.camera);
                const capImage = capture();
                const capSweep = xs.map(x => sample(capImage, { x: x - 1.1, y: 0, z: 0 }, 4));
                const otherCapSweep = xs.map(x => sample(capImage, { x: x + 1.1, y: 0, z: 0 }, 4));
                stickMeshes.forEach(object => { object.visible = true; }); caps.forEach(object => { object.visible = false; });
                renderer.render(viewer.scene, viewer.camera);
                const halfImage = capture();
                const halfSweep = xs.map(x => sample(halfImage, { x: x - 0.55, y: 0, z: 0 }, 7));
                const otherHalfSweep = xs.map(x => sample(halfImage, { x: x + 0.55, y: 0, z: 0 }, 7));
                const sticksUnchanged = sticks.renderedMolObj === stickObject;

                // Individual custom shapes have independent material opacity. One triangle
                // per shape avoids closed-surface back faces changing the number of layers.
                reset();
                xs.forEach((x, i) => viewer.addCustom({
                    vertexArr: [{ x: x - 2, y: -2, z: 0 }, { x: x + 2, y: -2, z: 0 }, { x, y: 3, z: 0 }],
                    normalArr: Array.from({ length: 3 }, () => ({ x: 0, y: 0, z: 1 })),
                    faceArr: [0, 1, 2], color: 'red', opacity: values[i]
                }));
                viewer.setView(savedView); viewer.render(); const shapes = points(capture());

                // Cartoon opacity is supported by chain. Do not imply that arbitrary
                // within-chain atom opacity has the sphere/stick alpha-buffer contract.
                reset();
                const peptide = viewer.addModel(), peptideAtoms = [];
                xs.forEach((x, index) => {
                    for (let residue = 0; residue < 3; residue++) {
                        const px = x - 1.2 + residue * 1.2, chain = String.fromCharCode(65 + index);
                        peptideAtoms.push({ elem: 'C', atom: 'CA', resn: 'ALA', resi: residue + 1, chain,
                            ss: 'h', x: px, y: 0, z: 0, bonds: [], bondOrder: [] });
                        peptideAtoms.push({ elem: 'O', atom: 'O', resn: 'ALA', resi: residue + 1, chain,
                            ss: 'h', x: px, y: 1, z: 0.2, bonds: [], bondOrder: [] });
                    }
                });
                peptide.addAtoms(peptideAtoms);
                values.forEach((opacity, index) => peptide.setStyle({ chain: String.fromCharCode(65 + index) },
                    { cartoon: { color: 'red', opacity, thickness: 0.6, width: 1.5 } }));
                viewer.setView(savedView); viewer.render();
                const cartoons = points(capture(), 4);
                const cartoonMaterials = [...new Set(viewer.scene.__webglObjects.map(record => record.object.material.opacity))].sort();

                // Each VDW surface owns its material opacity; all input data is inline.
                reset(); $3Dmol.setSyncSurface(true);
                const surfaceJobs = xs.map((x, i) => {
                    const m = viewer.addModel('1\nopacity surface\nC ' + x + ' 0 0\n', 'xyz'); m.setStyle({}, {});
                    return viewer.addSurface('VDW', { color: 'red', opacity: values[i] }, { model: m.getID() });
                });
                await Promise.all(surfaceJobs); viewer.setView(savedView); viewer.render();
                const surfaces = points(capture());

                // Line and cross alpha is supported per model/material, not per atom.
                const wires = {};
                for (const style of ['line', 'cross']) {
                    reset();
                    xs.forEach((x, i) => {
                        const m = viewer.addModel(); m.addAtoms([
                            { elem: 'C', x: x - 1.5, y: 0, z: 0, bonds: [1], bondOrder: [1] },
                            { elem: 'O', x: x + 1.5, y: 0, z: 0, bonds: [0], bondOrder: [1] }
                        ]);
                        m.setStyle({}, { [style]: { color: 'red', linewidth: 1, radius: 1, opacity: values[i] } });
                    });
                    viewer.setView(savedView); viewer.render();
                    const pixels = capture();
                    wires[style] = xs.map(x => sample(pixels, { x: style === 'cross' ? x - 1.5 : x, y: 0, z: 0 }, 12));
                }
                const zeroStyles = {};
                for (const style of ['sphere', 'stick', 'line', 'cross']) {
                    reset();
                    const m = viewer.addModel(); m.addAtoms([
                        { elem: 'C', x: -1, y: 0, z: 0, bonds: [1], bondOrder: [1] },
                        { elem: 'O', x: 1, y: 0, z: 0, bonds: [0], bondOrder: [1] }
                    ]);
                    m.setStyle({}, { [style]: { color: 'red', radius: 1, opacity: 0 } });
                    viewer.setView(savedView); viewer.render(); zeroStyles[style] = totalAlpha(capture());
                }
                const zeroOverlays = {};
                for (const style of ['sphere', 'line', 'shape']) {
                    reset();
                    const triangle = (z, color, opacity) => viewer.addCustom({
                        vertexArr: [{ x: -20, y: -20, z }, { x: 20, y: -20, z }, { x: 0, y: 30, z }],
                        normalArr: Array.from({ length: 3 }, () => ({ x: 0, y: 0, z: 1 })),
                        faceArr: [0, 1, 2], color, opacity
                    });
                    triangle(-2, 'blue', 0.5);
                    if (style === 'shape') triangle(2, 'red', 0);
                    else {
                        const m = viewer.addModel(); m.addAtoms([
                            { elem: 'C', x: -1, y: 0, z: 2, bonds: [1], bondOrder: [1] },
                            { elem: 'O', x: 1, y: 0, z: 2, bonds: [0], bondOrder: [1] }
                        ]);
                        m.setStyle({}, { [style]: { color: 'red', radius: 2, opacity: 0 } });
                    }
                    viewer.setView(savedView); viewer.render();
                    zeroOverlays[style] = sample(capture(), { x: 0, y: 0, z: 0 });
                }
                results.push({ mode, effective: viewer.getEffectiveTransparencyMode(), sweep, reversedSweep, updated, unchangedGeometry, opaqueAnimated, invisibleAnimated,
                    shaders, capSweep, otherCapSweep, halfSweep, otherHalfSweep, sticksUnchanged, shapes,
                    cartoons, cartoonMaterials, surfaces, wires, zeroStyles, zeroOverlays });
            }

            // Force the real 16-bit-index limit: visible probes span both geometry groups;
            // filler atoms stay far outside the camera and are faded to zero in place.
            reset();
            const probeIndices = [0, 1, 2, 16384, 16385];
            const atoms = Array.from({ length: 16386 }, (_, index) => ({ elem: 'C',
                x: probeIndices.includes(index) ? xs[probeIndices.indexOf(index)] : 10000,
                y: 0, z: 0, bonds: [], bondOrder: [] }));
            const grouped = model(atoms, 'sphere'); viewer.setView(savedView); viewer.render();
            const groups = viewer.scene.__webglObjects.filter(record => record.object.geometry.alpha);
            const groupCount = groups.length, originalGroups = groups.map(record => record.buffer);
            const groupedResults = [];
            for (const mode of modes) {
                viewer.setTransparencyMode(mode);
                grouped.syncAtomOpacities(atom => {
                    const index = probeIndices.indexOf(atom.index); return index < 0 ? 0 : values[index];
                });
                viewer.render(); groupedResults.push({ mode, sweep: points(capture()) });
            }
            const groupsUnchanged = originalGroups.every((buffer, i) => buffer === viewer.scene.__webglObjects[i].buffer);
            const glError = gl.getError(); viewer.destroy();
            return { results, groupedResults, groupCount, groupsUnchanged, glError };
        });
        const values = [0, 0.25, 0.5, 0.75, 1];
        function checkSweep(sweep, expected, mode, name) {
            sweep.forEach((sample, i) => {
                const epsilon = 0.015;
                assert.ok(Math.abs(sample.alpha - expected[i]) <= epsilon,
                    `${mode} ${name} alpha[${i}]: expected ${expected[i]}, received ${JSON.stringify(sample)}`);
                if (expected[i] === 0) assert.equal(sample.maxAlpha, 0, `${mode} ${name} zero alpha must leave the canvas empty`);
                if (expected[i] === 1) assert.equal(sample.alpha, 1, `${mode} ${name} opacity 1 must be fully opaque`);
            });
        }
        for (const result of results.results) {
            const mode = result.mode;
            assert.equal(result.effective, mode);
            checkSweep(result.sweep, values, mode, 'per-sphere');
            checkSweep(result.reversedSweep, values.map(value => 1 - value), mode, 'updated per-sphere');
            checkSweep(result.capSweep, values, mode, 'left joint-cap');
            checkSweep(result.otherCapSweep, values.map(value => 1 - value), mode, 'right joint-cap');
            assert.equal(result.updated, true); assert.equal(result.unchangedGeometry, true); assert.equal(result.sticksUnchanged, true);
            assert.ok(result.shaders.includes('sphereimposter') && result.shaders.includes('stickimposter'));
            for (const [name, sweep, expected] of [['left half', result.halfSweep, values], ['right half', result.otherHalfSweep, values.map(value => 1 - value)]]) {
                sweep.forEach((sample, i) => {
                    if (expected[i] === 0) assert.equal(sample.maxAlpha, 0, `${mode} ${name} zero opacity must disappear`);
                    else {
                        assert.ok(sample.covered > 0, `${mode} ${name} must draw its nonzero opacity`);
                        // The two parallel double-bond cylinders overlap in this view.
                        // Each carries its owning atom's alpha, so transmission multiplies.
                        assert.ok(Math.abs(sample.maxAlpha - (1 - (1 - expected[i]) ** 2)) < 0.02,
                            `${mode} ${name} cylinders must each use their own atom's opacity: ${JSON.stringify(sample)}`);
                    }
                });
            }
            checkSweep(result.shapes, values.map(value => mode === 'single' ? value * value : value), mode, 'independent shapes');
            assert.deepEqual(result.cartoonMaterials, values, `${mode} chains must retain distinct cartoon materials`);
            for (const [style, sweep] of [['cartoon chain', result.cartoons], ['surface', result.surfaces]]) {
                assert.equal(sweep[0].maxAlpha, 0, `${mode} zero-opacity ${style} must be invisible`);
                assert.equal(sweep[4].alpha, 1, `${mode} opaque ${style} must fill the probe region`);
                for (let i = 1; i < 4; i++) {
                    assert.ok(sweep[i].alpha > 0.02 && sweep[i].alpha < 0.99,
                        `${mode} ${style} ${values[i]} must remain partially transparent: ${JSON.stringify(sweep[i])}`);
                    assert.ok(sweep[i].alpha > sweep[i - 1].alpha - 0.05,
                        `${mode} ${style} alpha must increase with the selected opacity`);
                }
            }
            for (const [style, samples] of Object.entries(result.wires)) {
                samples.forEach((sample, i) => {
                    if (values[i] === 0) assert.equal(sample.maxAlpha, 0, `${mode} ${style} explicit opacity 0 must be invisible`);
                    // Cross axes overlap at their center; use a singly covered pixel.
                    else assert.ok(Math.abs(sample.minNonzero - values[i]) < 0.02,
                        `${mode} ${style} must preserve its independent model opacity: ${JSON.stringify(sample)}`);
                });
            }
            for (const [style, alpha] of Object.entries(result.zeroStyles)) assert.equal(alpha, 0, `${mode} uniform ${style} opacity 0 must be invisible`);
            for (const [style, sample] of Object.entries(result.zeroOverlays)) assert.ok(sample.alpha > 0.15 && sample.color[2] > 5 && sample.color[0] < 2,
                `${mode} zero-opacity ${style} must not depth-prime and hide the transparent rear shape: ${JSON.stringify(sample)}`);
            assert.equal(result.opaqueAnimated.alpha, 1, `${mode} animated alpha 1 must produce opaque coverage`);
            if (mode === 'single') {
                // Preserve the documented PR #866 legacy limitation: the later model
                // still blends over earlier per-atom geometry without cross-mesh ordering.
                assert.ok(result.opaqueAnimated.color[0] > 40 && result.opaqueAnimated.color[2] > 40,
                    'Single mode must retain its existing cross-model blending behavior');
            } else assert.ok(result.opaqueAnimated.color[2] < 2,
                `${mode} animated alpha 1 must occlude the blue model behind: ${JSON.stringify(result.opaqueAnimated)}`);
            assert.ok(result.invisibleAnimated.color[0] < 2 && result.invisibleAnimated.color[2] > 20,
                `${mode} animated alpha 0 must expose the blue model behind`);
        }
        assert.ok(results.groupCount >= 2, 'Fixture must cross the real 16-bit geometry-group boundary');
        assert.equal(results.groupsUnchanged, true, 'Opacity updates must preserve both geometry groups');
        for (const result of results.groupedResults) checkSweep(result.sweep, values, result.mode, 'cross-group per-sphere');
        assert.equal(results.glError, 0); assert.deepEqual(errors, []);
        console.log('Individual opacity: single, weighted, hybrid, and exact modes passed per-sphere sweeps, in-place updates, half-sticks/joint caps, independent shapes/surfaces/line/cross models/cartoon chains, zero endpoints, opaque animated foreground, and real geometry-group splits on transparent canvases.');
    } finally { await browser.close(); }
})().catch(error => { console.error(error); process.exitCode = 1; });
