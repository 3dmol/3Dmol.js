// Run after building: node tests/webgl/attribute-cleanup-browser.cjs [bundle]
// Issue #885: disposing geometry or labels must leave subsequent draws valid.
const assert = require('node:assert/strict');
const path = require('node:path');
const puppeteer = require('puppeteer');
const bundle = path.resolve(process.argv[2] || path.join(__dirname, '../../build/3Dmol.js'));
const scenarios = [
    'mesh-clear-peer-line', 'mesh-destroy-peer-cross', 'mesh-destroy-new-line',
    'mesh-clear-same-cross', 'mesh-remove-label', 'label-destroy-new-label',
    'label-destroy-peer-line', 'label-clear-empty'
];

(async () => {
    const browser = await puppeteer.launch({ headless: true, args: ['--no-sandbox', '--enable-unsafe-swiftshader'] });
    const failures = [];
    try {
        for (const backend of ['shared-webgl2', 'grid-webgl2', 'grid-webgl1']) {
            for (const scenario of scenarios) {
                const page = await browser.newPage(), errors = [];
                page.on('pageerror', error => errors.push(error.message));
                page.on('console', message => {
                    if (message.type() === 'error' || /WebGL: INVALID_/.test(message.text())) errors.push(message.text());
                });
                await page.setViewport({ width: 600, height: 220, deviceScaleFactor: 1 });
                await page.setContent('<style>body{margin:0;display:flex}.viewer{position:relative;width:300px;height:220px}</style>');
                if (backend === 'grid-webgl1') await page.evaluate(() => {
                    window.OffscreenCanvas = undefined;
                    const getContext = HTMLCanvasElement.prototype.getContext;
                    HTMLCanvasElement.prototype.getContext = function (type, options) {
                        return type === 'webgl2' ? null : getContext.call(this, type, options);
                    };
                });
                await page.addScriptTag({ path: bundle });
                const result = await page.evaluate(({ backend, scenario }) => {
                    const failures = [];
                    const grid = backend !== 'shared-webgl2';
                    const config = { backgroundColor: 'white', antialias: false, disableFog: true };
                    const host = () => {
                        const div = document.createElement('div'); div.className = 'viewer';
                        document.body.append(div); return div;
                    };
                    const firstHost = host(), secondHost = grid ? firstHost : host();
                    if (grid) firstHost.style.width = '600px';
                    const viewers = grid
                        ? $3Dmol.createViewerGrid(firstHost, { rows: 1, cols: 2 }, config)[0]
                        : [$3Dmol.createViewer(firstHost, config), $3Dmol.createViewer(secondHost, config)];
                    const gl = viewers[0].getRenderer().getContext();
                    const shared = gl === viewers[1].getRenderer().getContext();
                    const version = gl.getParameter(gl.VERSION);
                    const replacementConfig = { ...viewers[0].config };
                    const methane = '5\n\nC 0 0 0\nH .63 .63 .63\nH -.63 -.63 .63\nH -.63 .63 -.63\nH .63 -.63 -.63\n';
                    function check(stage) {
                        const error = gl.getError();
                        if (error) failures.push(`${stage}: WebGL error ${error}`);
                        // A later draw can rebind a deleted buffer and hide the bug.
                        // Inspect the state immediately, including after final teardown.
                        for (let i = 0; i < gl.getParameter(gl.MAX_VERTEX_ATTRIBS); i++) {
                            if (gl.getVertexAttrib(i, gl.VERTEX_ATTRIB_ARRAY_ENABLED)
                                && !gl.getVertexAttrib(i, gl.VERTEX_ATTRIB_ARRAY_BUFFER_BINDING)) {
                                failures.push(`${stage}: enabled attribute ${i} has no buffer`);
                            }
                        }
                    }
                    function step(stage, action) { action(); check(stage); }
                    function pixels(viewer, cell, stage, empty = false) {
                        const source = viewer.getCanvas(), canvas = document.createElement('canvas');
                        canvas.width = source.width; canvas.height = source.height;
                        const context = canvas.getContext('2d'); context.drawImage(source, 0, 0);
                        const width = grid ? canvas.width / 2 : canvas.width;
                        const data = context.getImageData(grid ? cell * width : 0, 0, width, canvas.height).data;
                        let dark = 0, opaque = 0;
                        for (let i = 0; i < data.length; i += 4) {
                            if (data[i + 3] > 240) opaque++;
                            if (data[i + 3] > 240 && Math.max(data[i], data[i + 1], data[i + 2]) < 128) dark++;
                        }
                        if (opaque < width * canvas.height * 0.95) failures.push(`${stage}: background was not presented`);
                        if (empty ? dark !== 0 : dark < 20) failures.push(`${stage}: unexpected visible pixel count ${dark}`);
                    }
                    function molecule(viewer, style) {
                        viewer.addModel(methane, 'xyz');
                        viewer.setStyle({}, style === 'mesh' ? { stick: {}, sphere: { scale: 0.3 } }
                            : { [style]: { color: 'black' } });
                        viewer.zoomTo(); viewer.render();
                    }
                    function label(viewer) {
                        viewer.addLabel('attribute cleanup', { fontColor: 'black', showBackground: false,
                            useScreen: true, position: { x: 150, y: 110, z: 0 }, alignment: 'center' });
                        viewer.render();
                    }
                    function replaceFirst() {
                        viewers[0] = $3Dmol.createViewer(firstHost, replacementConfig);
                        check('create replacement');
                        return viewers[0];
                    }
                    check('create viewers');
                    const first = viewers[0];
                    let target = first, cell = 0;
                    const peer = scenario.includes('-peer-');
                    const style = scenario.endsWith('cross') ? 'cross' : 'line';
                    if (peer) {
                        step('initial peer', () => molecule(viewers[1], style));
                        pixels(viewers[1], 1, 'initial peer');
                    }
                    if (scenario.startsWith('mesh')) step('initial mesh', () => molecule(first, 'mesh'));
                    else step('initial label', () => label(first));
                    pixels(first, 0, 'initial content');

                    if (scenario === 'mesh-remove-label') {
                        // addLabel draws immediately, before an explicit empty render can repair GL state.
                        step('remove models and add label', () => { first.removeAllModels(); label(first); });
                    } else if (scenario.includes('-destroy-')) {
                        step('destroy first', () => first.destroy());
                        if (peer) { target = viewers[1]; cell = 1; }
                        else {
                            target = replaceFirst();
                            step('replacement content', () => scenario.endsWith('label') ? label(target) : molecule(target, style));
                        }
                    } else {
                        step('clear first', () => first.clear());
                        if (peer) { target = viewers[1]; cell = 1; }
                        else if (scenario !== 'label-clear-empty') step('reuse first', () => molecule(first, style));
                    }
                    for (let i = 0; i < 2; i++) {
                        step(`render ${i}`, () => target.render());
                        pixels(target, cell, `render ${i}`, scenario === 'label-clear-empty');
                    }
                    step('clear target', () => target.clear());
                    step('render empty', () => target.render());
                    pixels(target, cell, 'empty', true);
                    for (const viewer of viewers.filter(Boolean)) step('destroy viewer', () => viewer.destroy());
                    return { failures, shared, version };
                }, { backend, scenario });
                if (!result.shared) failures.push(`${backend}/${scenario}: viewers did not share a context`);
                if (!result.version.startsWith(backend === 'grid-webgl1' ? 'WebGL 1' : 'WebGL 2')) {
                    failures.push(`${backend}/${scenario}: unexpected ${result.version}`);
                }
                failures.push(...result.failures.map(failure => `${backend}/${scenario}: ${failure}`));
                failures.push(...errors.map(error => `${backend}/${scenario}: ${error}`));
                await page.close();
            }
        }
        assert.deepEqual(failures, [], 'Attribute cleanup must preserve every frame without WebGL errors');
        console.log(`Attribute cleanup browser regression passed (${path.basename(bundle)}): ${scenarios.length * 3} shared-context lifecycle cases, WebGL1/WebGL2, labels, empty frames, lines and crosses.`);
    } finally { await browser.close(); }
})().catch(error => { console.error(error); process.exitCode = 1; });
