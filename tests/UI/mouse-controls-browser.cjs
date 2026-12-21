// Run after building: BUNDLE=build/3Dmol-min.js node tests/UI/mouse-controls-browser.cjs
// Native browser events exercise the real renderer and surrounding page scrolling.
const assert = require('node:assert/strict');
const path = require('node:path');
const puppeteer = require('puppeteer');
const bundle = path.resolve(process.env.BUNDLE || path.join(__dirname, '../../build/3Dmol.js'));

(async () => {
    const browser = await puppeteer.launch({ headless: true, args: ['--no-sandbox', '--enable-unsafe-swiftshader'] });
    try {
        const page = await browser.newPage(), errors = [];
        page.on('pageerror', error => errors.push(error.message));
        await page.setViewport({ width: 640, height: 600, deviceScaleFactor: 1 });
        await page.setContent('<style>body{margin:20px;min-height:1800px}#viewer{position:relative;width:400px;height:400px}</style><div id="viewer"></div>');
        await page.addScriptTag({ path: bundle });
        const settle = () => page.evaluate(() => new Promise(resolve => requestAnimationFrame(() => requestAnimationFrame(resolve))));
        const state = () => page.evaluate(() => ({ view: viewer.getView(), slab: viewer.getSlab() }));
        async function mount(mouseControls) {
            const colored = await page.evaluate(mouseControls => {
                window.viewer?.destroy?.(); window.scrollTo(0, 0);
                window.viewer = $3Dmol.createViewer('viewer', { mouseControls, backgroundColor: 'white', antialias: false, autoDestroy: false });
                viewer.addModel('3\nmouse controls\nC -2 0 0\nO 2 0 0\nN 0 2 1\n', 'xyz');
                viewer.setStyle({}, { sphere: { radius: 0.8 } }); viewer.zoomTo(); viewer.setSlab(-50, 50); viewer.render();
                const canvas = document.createElement('canvas'); canvas.width = canvas.height = 400;
                const context = canvas.getContext('2d'); context.drawImage(viewer.getCanvas(), 0, 0);
                const pixels = context.getImageData(0, 0, 400, 400).data;
                let colored = 0;
                for (let i = 0; i < pixels.length; i += 4) if (pixels[i + 3] && Math.min(...pixels.slice(i, i + 3)) < 200) colored++;
                return colored;
            }, mouseControls);
            assert.ok(colored > 100, 'The real WebGL renderer should draw the molecule');
            await settle(); return state();
        }
        async function drag(button = 'left', modifiers = []) {
            await page.mouse.move(220, 220);
            for (const modifier of modifiers) await page.keyboard.down(modifier);
            try {
                await page.mouse.down({ button });
                await page.mouse.move(260, 245, { steps: 4 });
                await page.mouse.up({ button });
            } finally { for (const modifier of modifiers.slice().reverse()) await page.keyboard.up(modifier); }
            await settle(); return state();
        }
        async function wheel() {
            await page.mouse.move(220, 220); await page.mouse.wheel({ deltaY: 120 }); await settle();
            return state();
        }

        const original = await mount();
        const rotated = await drag();
        assert.notDeepEqual(rotated.view.slice(4), original.view.slice(4), 'Default left drag should rotate');
        assert.deepEqual(rotated.view.slice(0, 4), original.view.slice(0, 4));
        const zoomed = await wheel();
        assert.notEqual(zoomed.view[3], rotated.view[3], 'Default native wheel should zoom');
        assert.equal(await page.evaluate(() => window.scrollY), 0, 'Bound wheel should not scroll the page');

        const chimera = await mount('chimerax'), panned = await drag('right');
        assert.notDeepEqual(panned.view.slice(0, 3), chimera.view.slice(0, 3), 'ChimeraX right drag should pan');
        assert.deepEqual(panned.view.slice(3), chimera.view.slice(3));
        const pymol = await mount('pymol'), clipped = await wheel();
        assert.deepEqual(clipped.view, pymol.view, 'PyMOL unmodified wheel should leave the camera fixed');
        assert.notEqual(clipped.slab.far - clipped.slab.near, pymol.slab.far - pymol.slab.near, 'PyMOL wheel should change slab width');
        assert.ok(Math.abs(clipped.slab.near + clipped.slab.far) < 1e-8, 'Width adjustment should preserve the slab center');

        const custom = await mount({ preset: 'none', drag: [{ button: 'primary', modifiers: ['shift'], action: 'translate', sensitivity: 0.25 }] });
        assert.deepEqual(await drag(), custom, 'An unspecified drag should remain unbound');
        const translated = await drag('left', ['Shift']);
        assert.notDeepEqual(translated.view.slice(0, 3), custom.view.slice(0, 3), 'The exact custom Shift gesture should pan');
        assert.deepEqual(translated.view.slice(3), custom.view.slice(3));
        assert.deepEqual(await drag('left', ['Shift', 'Alt']), translated, 'Extra modifiers should not match the custom gesture');

        const disabled = await mount('none');
        assert.deepEqual(await drag(), disabled, 'The none preset should leave the camera unchanged');
        await wheel(); await page.waitForFunction(() => window.scrollY > 0);
        assert.deepEqual(await state(), disabled, 'Unbound native wheel should scroll the page without moving the camera');
        assert.deepEqual(errors, []);
        await page.evaluate(() => viewer.destroy());
        console.log(`Mouse controls browser checks passed (${path.basename(bundle)}): defaults, presets, custom modifiers, and unbound page scrolling.`);
    } finally { await browser.close(); }
})().catch(error => { console.error(error); process.exitCode = 1; });
