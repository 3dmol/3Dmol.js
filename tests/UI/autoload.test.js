/** @jest-environment node */
jest.mock('canvas', () => ({}));
const fs = require('fs');
const path = require('path');
const ts = require('typescript');
const { JSDOM } = require('jsdom');

function compile(file) {
    const source = fs.readFileSync(path.join(__dirname, '../../src', file), 'utf8');
    return ts.transpileModule(source, {
        compilerOptions: { module: ts.ModuleKind.CommonJS, target: ts.ScriptTarget.ES2019 }
    }).outputText;
}
const compiled = compile('autoload.ts');
const formats = {};
new Function('exports', compile('parsers/formats.ts'))(formats);

describe('embedded control availability', () => {
    let dom, host, viewer, createViewer, StateManager, autoload, get, getbin;

    beforeEach(() => {
        dom = new JSDOM('<!doctype html><div id="viewer" class="viewer_3Dmoljs"></div>');
        host = dom.window.document.getElementById('viewer');
        viewer = {
            setBackgroundColor: jest.fn(), setConfig: jest.fn(), setStyle: jest.fn(),
            addStyle: jest.fn(), render: jest.fn(), zoomTo: jest.fn(), addModel: jest.fn()
        };
        StateManager = jest.fn(function (attachedViewer, config) {
            this.config = config;
            this.setControls = jest.fn();
            this.enableLearning = jest.fn();
            this.createSelectionAndStyle = jest.fn();
            attachedViewer.ui = this;
        });
        dom.window.$3Dmol = { StateManager };
        createViewer = jest.fn(() => viewer);
        get = jest.fn();
        getbin = jest.fn();
        const modules = {
            './GLViewer': { createViewer },
            './ProteinSurface4': { SurfaceType: { VDW: 1 } },
            './colors': { CC: { color: value => value === undefined ? 'black' : value } },
            './parsers/formats': formats,
            './utilities': {
                get, getbin,
                specStringToObject: value => value?.startsWith('{') ? JSON.parse(value)
                    : value === 'multimodel:true;frames:true' ? { multimodel: true, frames: true } : {}
            }
        };
        const exports = {};
        new Function('exports', 'require', 'window', 'document', compiled)(
            exports, name => modules[name], dom.window, dom.window.document
        );
        // Exercise explicit initialization, independent of JSDOM's ready-state events.
        dom.window.document.onreadystatechange = null;
        autoload = exports.autoload;
    });

    afterEach(() => dom.window.close());

    test.each([
        ['config overrides both attributes',
            { backgroundcolor: 'black', backgroundalpha: '0.9', config: '{"backgroundColor":"white","backgroundAlpha":0.25}' },
            { backgroundColor: 'white', backgroundAlpha: 0.25 }],
        ['config preserves a fully transparent background',
            { backgroundcolor: 'black', backgroundalpha: '0.9', config: '{"backgroundColor":"white","backgroundAlpha":0}' },
            { backgroundColor: 'white', backgroundAlpha: 0 }],
        ['config overrides color while alpha falls back to its attribute',
            { backgroundcolor: 'black', backgroundalpha: '0.4', config: '{"backgroundColor":"white"}' },
            { backgroundColor: 'white', backgroundAlpha: 0.4 }],
        ['config overrides alpha while color falls back to its attribute',
            { backgroundcolor: 'red', backgroundalpha: '0.9', config: '{"backgroundAlpha":0.5}' },
            { backgroundColor: 'red', backgroundAlpha: 0.5 }],
        ['attributes supply the background without config',
            { backgroundcolor: 'royalblue', backgroundalpha: '0.6' },
            { backgroundColor: 'royalblue', backgroundAlpha: 0.6 }],
        ['missing attributes default to opaque black', {},
            { backgroundColor: 'black', backgroundAlpha: 1 }]
    ])('%s for both new and reused viewers', (_description, attributes, expected) => {
        Object.assign(host.dataset, attributes);
        autoload();
        expect(createViewer).toHaveBeenCalledWith(host, expected);

        autoload(viewer);
        // Stored config alone can be correct while the renderer still uses the
        // attribute color. Reused viewers must apply the effective background.
        expect(viewer.setConfig).toHaveBeenCalledWith(expected);
        expect(viewer.setBackgroundColor).toHaveBeenCalledWith(expected.backgroundColor, expected.backgroundAlpha);
    });

    test.each([
        [{ ui: 'true' }, { edit: true, trajectory: true }],
        [{ ui: 'true', uiEdit: 'false' }, { edit: false, trajectory: true }],
        [{ ui: 'true', uiTrajectory: 'false' }, { edit: true, trajectory: false }],
        [{ uiTrajectory: 'true' }, { edit: false, trajectory: true }],
        [{ uiEdit: 'true' }, { edit: true, trajectory: false }],
        [{ ui: 'false', uiTrajectory: 'true' }, { edit: false, trajectory: true }],
        [{ ui: 'false', uiEdit: 'true' }, { edit: true, trajectory: false }],
        [{ uiEdit: 'true', uiTrajectory: 'true' }, { edit: true, trajectory: true }]
    ])('initializes requested controls for %j', (attributes, expected) => {
        Object.assign(host.dataset, attributes);
        autoload();
        expect(StateManager).toHaveBeenCalledTimes(1);
        expect(StateManager).toHaveBeenCalledWith(viewer, expected);
    });

    test.each([
        {}, { ui: 'false' }, { ui: '' },
        { ui: 'true', uiEdit: 'false', uiTrajectory: 'false' },
        { uiEdit: 'false', uiTrajectory: 'false' }
    ])('does not create controls when all are disabled: %j', attributes => {
        Object.assign(host.dataset, attributes);
        autoload();
        expect(StateManager).not.toHaveBeenCalled();
    });

    test('updates an existing UI and can disable both components', () => {
        host.dataset.ui = 'true';
        autoload(viewer);
        const controls = viewer.ui;
        host.dataset.uiEdit = 'false';
        autoload(viewer);
        expect(controls.setControls).toHaveBeenLastCalledWith({ edit: false, trajectory: true });
        host.dataset.uiTrajectory = 'false';
        autoload(viewer);
        expect(controls.setControls).toHaveBeenLastCalledWith({ edit: false, trajectory: false });
        expect(StateManager).toHaveBeenCalledTimes(1);
        expect(viewer.ui).toBe(controls);
    });

    test('classroom attributes enable the optional UI independently of the edit controls', () => {
        Object.assign(host.dataset, { learning: 'hidden', learningSession: 'biochem-2026-protein-a',
            learningServer: 'https://classroom.example', learningHotkey: 'Ctrl+Alt+I' });
        autoload();
        expect(StateManager).toHaveBeenCalledWith(viewer, { edit: false, trajectory: false,
            learning: { mode: 'hidden', session: 'biochem-2026-protein-a', server: 'https://classroom.example', hotkey: 'Ctrl+Alt+I' } });
        host.dataset.learning = 'false';
        autoload(viewer);
        expect(viewer.ui.enableLearning).toHaveBeenCalledWith(false);
    });

    test('leaves a programmatically installed UI alone without data-ui options', () => {
        const controls = viewer.ui = { setControls: jest.fn() };
        autoload(viewer);
        expect(controls.setControls).not.toHaveBeenCalled();
        expect(StateManager).not.toHaveBeenCalled();
    });

    test('trajectory-only embeds still pass frame parser options when loading inline data', () => {
        const data = dom.window.document.createElement('script');
        data.id = 'frames';
        data.type = 'chemical/x-xyz';
        data.textContent = '1\nFirst\nC 0 0 0\n1\nSecond\nC 1 0 0\n';
        dom.window.document.body.append(data);
        Object.assign(host.dataset, {
            uiTrajectory: 'true', element: 'frames', type: 'xyz', options: 'multimodel:true;frames:true'
        });
        autoload();
        expect(viewer.addModel).toHaveBeenCalledWith(data.textContent, 'xyz', { multimodel: true, frames: true });
        expect(StateManager).toHaveBeenCalledWith(viewer, { edit: false, trajectory: true });
    });

    test('embeds work without the optional UI bundle', () => {
        delete dom.window.$3Dmol.StateManager;
        host.dataset.uiTrajectory = 'true';
        autoload();
        expect(StateManager).not.toHaveBeenCalled();
        expect(viewer.render).toHaveBeenCalled();
        expect(host.textContent).toBe('');
    });

    test('loads a second URL as binary and preserves its session representations', async () => {
        const coordinates = '1\nAtom\nC 0 0 0\n';
        const session = new Uint8Array([0x7d, 0x71, 0x01, 0x28]).buffer;
        get.mockResolvedValue(coordinates);
        getbin.mockResolvedValue(session);
        host.dataset.href = 'ligand.xyz';
        host.dataset.href2 = 'complex.PSE?download=1';
        await new Promise(resolve => autoload(undefined, resolve));
        expect(get.mock.calls).toEqual([['ligand.xyz']]);
        expect(getbin.mock.calls).toEqual([['complex.PSE?download=1']]);
        expect(viewer.addModel.mock.calls).toEqual([[coordinates, 'xyz', {}], [session, 'pse', {}]]);
        expect(viewer.addStyle).not.toHaveBeenCalled();
        expect(viewer.setStyle).not.toHaveBeenCalled();
        expect(viewer.render).toHaveBeenCalled();
    });

    test('an explicit PSE type and style work with an extensionless URL', async () => {
        Object.assign(host.dataset, { href: 'download?id=42', type: 'pse', style: '{"sphere":{}}' });
        const session = new ArrayBuffer(16);
        getbin.mockResolvedValue(session);
        await new Promise(resolve => autoload(undefined, resolve));
        expect(getbin).toHaveBeenCalledWith('download?id=42');
        expect(viewer.addModel).toHaveBeenCalledWith(session, 'pse', {});
        expect(viewer.setStyle).toHaveBeenCalledWith({}, { sphere: {} });
    });
});
