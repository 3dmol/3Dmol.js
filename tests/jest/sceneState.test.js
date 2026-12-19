global.URL.createObjectURL = function () {};
const $3Dmol = require('../../build/3Dmol.js');

const roundtrip = state => JSON.parse(JSON.stringify(state));
const xyz = '2\nfirst\nC -1 0 0\nO 1 0 0\n2\nsecond\nC -1 1 0\nO 1 1 0\n';
const dx = 'object 1 class gridpositions counts 2 2 2\norigin 0 0 0\ndelta 1 0 0\ndelta 0 1 0\ndelta 0 0 1\nobject 2 class gridconnections counts 2 2 2\nobject 3 class array type double rank 0 items 8 data follows\n0 1 1 2 1 2 2 3\n';
let viewers;

beforeEach(() => {
    viewers = [];
    jest.spyOn($3Dmol.GLViewer.prototype, 'setupRenderer').mockImplementation(function () {
        const canvas = document.createElement('canvas');
        this.renderer = {
            domElement: canvas, getCanvas: () => canvas, getAspect: () => 1,
            setSize() {}, setClearColorHex: jest.fn(), setViewport() {}, supportsVolumetric: () => true,
            supportedExtensions: () => ({}), render: jest.fn(), dispose: jest.fn()
        };
        let transparencyMode = this.config.transparencyMode || 'single';
        this.renderer.setTransparencyMode = mode => { transparencyMode = mode; };
        this.renderer.getTransparencyMode = () => transparencyMode;
        let depthPeelLayers = this.config.depthPeelLayers ?? 2;
        this.renderer.setDepthPeelLayers = layers => { depthPeelLayers = layers; };
        this.renderer.getDepthPeelLayers = () => depthPeelLayers;
    });
    $3Dmol.setSyncSurface(true);
});
afterEach(() => {
    viewers.forEach(viewer => { viewer.destroy(); viewer.container?.remove(); });
    document.body.replaceChildren();
    jest.restoreAllMocks();
});
function viewer() {
    const element = document.createElement('div'); document.body.append(element);
    const result = new $3Dmol.GLViewer(element, { nomouse: true }); viewers.push(result); return result;
}

function parts(state) { return roundtrip({ shapes: state.shapes, labels: state.labels, surfaces: state.surfaces, view: state.view }); }

test.each(['weighted', 'hybrid', 'exact'])('legacy view snapshots restore single-layer transparency while partial model updates retain %s', mode => {
    const target = viewer();
    const legacy = roundtrip(target.getInternalState());
    delete legacy.view.transparencyMode;
    target.setTransparencyMode(mode);
    target.setInternalState({ models: [] }, { partial: true });
    expect(target.getTransparencyMode()).toBe(mode);
    target.setInternalState(legacy);
    expect(target.getTransparencyMode()).toBe('single');
});

test.each([
    ['weighted', 'single'], ['hybrid', 'weighted'], ['hybrid', 'single'], ['exact', 'weighted'], ['exact', 'single']
])('scene snapshots preserve requested %s blending when rendering falls back to %s', (requested, fallback) => {
    const source = viewer(), target = viewer();
    source.setTransparencyMode(requested);
    source.renderer.getEffectiveTransparencyMode = () => fallback;
    expect(source.getEffectiveTransparencyMode()).toBe(fallback);
    const snapshot = roundtrip(source.getInternalState());
    expect(snapshot.view.transparencyMode).toBe(requested);
    target.setInternalState(snapshot);
    expect(target.getTransparencyMode()).toBe(requested);
});

test.each([{ transparencyMode: 'invalid' }, { transparencyMode: null }, { depthPeelLayers: 0 }, { depthPeelLayers: 1.5 }, { depthPeelLayers: '8' }, { depthPeelLayers: null }])('invalid scene transparency settings reject before replacing models: %j', view => {
    const target = viewer();
    const model = target.addModel('1\natom\nC 0 0 0\n', 'xyz');
    target.setTransparencyMode('weighted');
    expect(() => target.setInternalState({ models: [], view })).toThrow();
    expect(target.getModel()).toBe(model);
    expect(target.getTransparencyMode()).toBe('weighted');
});

test('scene snapshots preserve peel counts, partial model updates retain them, and legacy views restore two', () => {
    const source = viewer(), target = viewer();
    source.setDepthPeelLayers(7);
    const snapshot = roundtrip(source.getInternalState());
    expect(snapshot.view.depthPeelLayers).toBe(7);
    target.setInternalState(snapshot);
    expect(target.getDepthPeelLayers()).toBe(7);
    target.setInternalState({ models: [] }, { partial: true });
    expect(target.getDepthPeelLayers()).toBe(7);
    delete snapshot.view.depthPeelLayers;
    target.setInternalState(snapshot);
    expect(target.getDepthPeelLayers()).toBe(2);
});

test('imports the saved PyMOL view, molecular surface, distance and labels alongside existing models', async () => {
    const target = viewer();
    const existing = target.addModel(xyz, 'xyz');
    const bytes = require('node:fs').readFileSync(require('node:path').join(__dirname, '../parsers_tests/fixtures/styled-session.pse'));
    const imported = await target.addPymolSession(bytes);
    expect(target.getModels()).toEqual([existing, ...imported.models]);
    expect(imported.models.map(model => model.getInternalState().modelData.name)).toEqual(['pair', 'marker']);
    expect(imported.labels.map(label => label.text)).toEqual(['zinc', '2.0']);
    expect(imported.shapes).toHaveLength(1);
    expect(imported.surfaces).toHaveLength(2);
    const scene = target.getInternalState();
    for (const surface of scene.surfaces) {
        expect(surface.allsel.model).toBe(imported.models[1].getID());
        expect(surface.parts[0].geometry.groups[0].vertices).toBeGreaterThan(0);
    }
    expect(scene.surfaces.map(surface => surface.style.wireframe)).toEqual([false, true]);
    expect(scene.surfaces[1].style.colorscheme.map[0xff00ff]).toBe(0xff00ff);
    expect(scene.view).toMatchObject({backgroundColor: 0xffffff, projection: 'perspective', slab: {near: -10, far: 50}});
    const view = target.getView();
    expect(view[3]).toBe(100);
    expect(view[5]).toBeCloseTo(Math.sin(Math.PI / 12));
    expect(view[7]).toBeCloseTo(Math.cos(Math.PI / 12));
});

// Encode only primitive pickle data to exercise the public session importer.
function distanceSession(settings = [], objectSettings = []) {
    function encode(value) {
        if (value === null) return Buffer.from('N');
        if (typeof value === 'boolean') return Buffer.from([value ? 0x88 : 0x89]);
        if (typeof value === 'number') {
            const bytes = Buffer.alloc(9); bytes[0] = 0x47; bytes.writeDoubleBE(value, 1); return bytes;
        }
        if (typeof value === 'string') {
            const text = Buffer.from(value), header = Buffer.alloc(5);
            header[0] = 0x58; header.writeUInt32LE(text.length, 1); return Buffer.concat([header, text]);
        }
        const array = Array.isArray(value);
        return Buffer.concat([Buffer.from(array ? '](' : '}('),
            ...(array ? value : Object.entries(value).flat()).map(encode), Buffer.from(array ? 'e' : 'u')]);
    }
    const header = [4, 'distance', 6, (1 << 10) | (1 << 3), [], [], 0, 0, objectSettings];
    return Buffer.concat([encode({settings, names: [['distance', 0, 1, null, 4,
        [header, 1, [[2, [0, 0, 0, 2, 0, 0]]]], '']],
        view: [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, -50, 0, 0, 0, 40, 100, -20]
    }), Buffer.from('.')]);
}

test.each([
    [0, 'single'], [1, 'exact'], [2, 'single'], [3, 'weighted']
])('PyMOL transparency_mode %i selects %s only on a full session import', async (mode, expected) => {
    const target = viewer().setTransparencyMode('hybrid').setDepthPeelLayers(7);
    const bytes = distanceSession([[213, 2, mode]]);
    const model = target.addModel(bytes, 'pse');
    expect(model.getInternalState().modelData.pymol.transparencyMode).toBe(expected);
    expect(target.getTransparencyMode()).toBe('hybrid');

    await target.addPymolSession(bytes);
    expect(target.getTransparencyMode()).toBe(expected);
    expect(target.getInternalState().view).toMatchObject({transparencyMode: expected, depthPeelLayers: 7});
});

test.each([
    ['missing', []], ['unknown', [[213, 2, 99]]]
])('a %s global PyMOL transparency mode preserves the viewer mode', async (_, settings) => {
    const target = viewer().setTransparencyMode('exact');
    await target.addPymolSession(distanceSession(settings, [[213, 2, 3]]));
    expect(target.getTransparencyMode()).toBe('exact');
});

test.each([
    ['default dynamic width', 400, [], [], 0.0975],
    ['minimum dynamic width', 40, [], [], 50 * Math.tan(Math.PI / 18) / 40 * 2.5 * 1.3 * 0.75],
    ['maximum dynamic width', 4000, [], [], 50 * Math.tan(Math.PI / 18) / 4000 * 2.5 * 1.3 * 2.5],
    ['global pixel width', 400, [[107, 3, 6], [610, 1, 0], [327, 3, 1]], [], 50 * Math.tan(Math.PI / 18) / 400 * 6],
    ['object pixel width', 400, [[107, 3, 6], [610, 1, 0], [327, 3, 1]], [[107, 3, 3]], 50 * Math.tan(Math.PI / 18) / 400 * 3],
    ['explicit object radius in Angstroms', 400, [[108, 3, 0.5], [107, 3, 99]], [[108, 3, 0.2]], 0.2]
])('imports distance cylinders using %s', async (_, height, globals, local, radius) => {
    const target = viewer();
    target.setHeight(height);
    const imported = await target.addPymolSession(distanceSession(globals, local));
    expect(imported.shapes).toHaveLength(1);
    expect(imported.labels.map(label => label.text)).toEqual(['2.0']);
    const shape = imported.shapes[0];
    expect(shape.wireframe).toBe(false);
    const cylinders = shape.intersectionShape.cylinder;
    expect(cylinders).toHaveLength(2);
    cylinders.forEach(cylinder => expect(cylinder.radius).toBeCloseTo(radius));
    // The two dashes surround a centered gap, leaving space at both endpoints.
    expect(cylinders.map(cylinder => [cylinder.c1.x, cylinder.c2.x])).toEqual([[1.225, 1.375], [0.775, 0.625]]);
    expect(shape.getInternalState().geometry.groups[0].vertices).toBeGreaterThan(0);
});

test.each([false, true])('imports a solid distance with round ends set to %s', async roundEnds => {
    const imported = await viewer().addPymolSession(distanceSession([], [[59, 3, 0], [108, 3, 0.12], [280, 1, roundEnds]]));
    const cylinders = imported.shapes[0].intersectionShape.cylinder;
    expect(cylinders).toHaveLength(1);
    expect(cylinders[0]).toMatchObject({c1: {x: 0}, c2: {x: 2}, radius: 0.12});
    const positions = imported.shapes[0].getInternalState().geometry.groups[0].vertexArray.filter((_, index) => index % 3 === 0);
    expect(Math.min(...positions)).toBeCloseTo(roundEnds ? -0.12 : 0);
    expect(Math.max(...positions)).toBeCloseTo(roundEnds ? 2.12 : 2);
});

test('JSON roundtrip preserves compound/custom shapes, labels, transformed masked volumes and surface geometry', async () => {
    const source = viewer(), target = viewer();
    source.addModel('2\natoms\nC -1 0 0\nO 1 0 0\n', 'xyz');
    source.setStyle({}, { sphere: { radius: 0.4 } });
    const compound = source.addShape({ color: 'red' });
    compound.addSphere({ center: { x: 0, y: 2, z: 0 }, radius: 0.5 });
    compound.addLine({ start: { x: -1, y: 2, z: 0 }, end: { x: 1, y: 2, z: 0 }, color: 'red' });
    compound.updateStyle({ color: 'blue', opacity: 0.4, frame: 1 });
    source.addCustom({ vertexArr: [{ x: 0, y: 0, z: 0 }, { x: 1, y: 0, z: 0 }, { x: 0, y: 1, z: 0 }],
        faceArr: [0, 1, 2], color: ['red', 'green', 'blue'] });
    const volume = new $3Dmol.VolumeData(dx, 'dx');
    volume.matrix = new $3Dmol.Matrix4(); volume.matrix.elements[12] = 2;
    source.addIsosurface(volume, { isoval: 1.5, color: 'purple' });
    const density = source.addVolumetricRender(volume, { coords: [], subsamples: 3,
        transferfn: [{ value: 0, color: 'red', opacity: 0 }, { value: 3, color: 'blue', opacity: 0.8 }] });
    const annotation = source.addLine({ start: { x: -1, y: -2, z: 0 }, end: { x: 1, y: -2, z: 0 }, opacity: 0.25 });
    const label = source.addLabel('Classroom', { position: { x: 3, y: 2, z: 0 }, fontColor: new $3Dmol.Color('red') });
    label.hide();
    const surfaceId = await source.addSurface($3Dmol.SurfaceType.VDW, { color: 'green', opacity: 0.4 }, { elem: 'C' }, {});
    source.setBackgroundColor('navy', 0.3); source.setProjection('orthographic'); source.setSlab(-5, 10);
    source.setTransparencyMode('weighted');
    source.render();
    const snapshot = roundtrip(source.getInternalState());
    expect(snapshot.shapes).toHaveLength(5);
    expect(snapshot.surfaces[0].parts[0].geometry.groups[0].vertices).toBeGreaterThan(0);
    target.setInternalState(snapshot);
    expect(target.getTransparencyMode()).toBe('weighted');
    expect(parts(target.getInternalState())).toEqual(parts(snapshot));
    const restoredVolume = target.getShape(density.shapePosition);
    expect(restoredVolume.data.data).toBeInstanceOf(Float32Array);
    expect(Array.from(restoredVolume.data.data).every(value => value === Infinity)).toBe(true);
    expect(restoredVolume.texmatrix).toBeInstanceOf($3Dmol.Matrix4);
    expect(target.getShape(compound.shapePosition).opacity).toBe(0.4);
    expect(target.selectedAtoms({})).toHaveLength(2);
    const line = target.getShape(annotation.shapePosition).renderedShapeObj.children[0];
    expect(line.material.opacity).toBe(0.25);
    expect(line.material.transparent).toBe(true);
    expect(line.material.wireframe).toBe(true);
    restoredVolume.hidden = true; target.render();
    expect(restoredVolume.renderedShapeObj).toBeNull();
    restoredVolume.hidden = false; target.render();
    expect(restoredVolume.renderedShapeObj).not.toBeNull();
    source.setSurfaceMaterialStyle(surfaceId, { color: 'yellow', opacity: 0.8, wireframe: true });
    target.setInternalState({ surfaces: roundtrip(source.getInternalState()).surfaces }, { partial: true });
    expect(target.getSurface(surfaceId)[0].mat.opacity).toBe(0.8);
    expect(target.getSurface(surfaceId)[0].mat.wireframe).toBe(true);
    expect(parts(target.getInternalState())).toEqual(parts(source.getInternalState()));
}, 20000);

test('residue labels from the shared 1YCR scene retain their individual positions after a JSON roundtrip', () => {
    const source = viewer(), target = viewer();
    const pdb = require('node:fs').readFileSync(require('node:path').join(__dirname, '../test_structs/1YCR.pdb'), 'utf8');
    source.addModel(pdb, 'pdb');
    const labels = source.addResLabels({ chain: 'B', resi: [19, 23, 26] }, { backgroundOpacity: 0.8, fontSize: 14 });
    const positions = labels.map(label => ({ x: label.sprite.position.x, y: label.sprite.position.y, z: label.sprite.position.z }));
    expect(labels.map(label => label.text)).toEqual(['PHE19', 'TRP23', 'LEU26']);
    expect(new Set(positions.map(position => JSON.stringify(position))).size).toBe(3);
    const snapshot = roundtrip(source.getInternalState({ compact: true }));
    expect(snapshot.labels.map(label => label.style.position)).toEqual(positions);
    target.setInternalState(snapshot);
    expect(target.labels.map(label => ({ x: label.sprite.position.x, y: label.sprite.position.y, z: label.sprite.position.z }))).toEqual(positions);
    expect(parts(target.getInternalState())).toEqual(parts(snapshot));
});

test('property labels retain each atom position when sharing a scene', () => {
    const source = viewer(), target = viewer();
    source.addModel('2\natoms\nC -1 0 0\nO 1 0 0\n', 'xyz');
    source.addPropertyLabels('elem', {}, { fontSize: 14 });
    const snapshot = roundtrip(source.getInternalState());
    expect(snapshot.labels.map(label => [label.text, label.style.position.x])).toEqual([['C', -1], ['O', 1]]);
    target.setInternalState(snapshot);
    expect(target.labels.map(label => [label.text, label.sprite.position.x])).toEqual([['C', -1], ['O', 1]]);
});

test('compact model styles restore gradient objects and materialize custom color functions', () => {
    const source = viewer(), target = viewer();
    source.addModel('2\natoms\nC -1 0 0\nO 1 0 0\n', 'xyz');
    source.setStyle({}, { sphere: { colorscheme: { prop: 'x', gradient: new $3Dmol.Gradient.CustomLinear(-1, 1, ['red', 'blue']) } },
        stick: { colorfunc: atom => atom.elem === 'C' ? 0x00ff00 : 0xffff00 } });
    target.setInternalState(roundtrip(source.getInternalState({ compact: true })));
    const atoms = target.selectedAtoms({});
    expect(atoms[0].style.sphere.colorscheme.gradient.valueToHex(-1)).toBe(0xff0000);
    expect(atoms[0].style.sphere.colorscheme.gradient.valueToHex(1)).toBe(0x0000ff);
    expect(atoms.map(atom => atom.style.stick.color)).toEqual([0x00ff00, 0xffff00]);
    expect(atoms[0].style.stick.colorfunc).toBeUndefined();
});

test('compact appearance updates leave coordinates, frames, model identity and unrelated geometry intact', async () => {
    const source = viewer(), target = viewer();
    source.addModelsAsFrames(xyz, 'xyz');
    source.setStyle({}, { stick: { color: 'red' } });
    source.addSphere({ center: { x: 4, y: 0, z: 0 }, radius: 1 });
    const first = roundtrip(source.getInternalState({ compact: true }));
    target.setInternalState(first);
    const model = target.getModel(), shape = target.getShape(0), frames = model.getInternalState().frames;
    source.setStyle({}, { sphere: { color: 'blue' } });
    source.getModel().hide();
    const next = roundtrip(source.getInternalState({ compact: true }));
    expect(next.models).toEqual(first.models);
    expect(next.modelStyles).not.toEqual(first.modelStyles);
    target.setInternalState({ modelStyles: next.modelStyles }, { partial: true });
    expect(target.getModel()).toBe(model);
    expect(model.getInternalState().frames).toBe(frames);
    expect(target.getShape(0)).toBe(shape);
    expect(model.isHidden()).toBe(true);
    expect(model.selectedAtoms({})[0].style).toEqual({ sphere: { color: 'blue' } });
    await source.setFrame(1);
    expect(roundtrip(source.getInternalState({ compact: true })).models).toEqual(next.models);
});

test('partial overlays remove replaced objects without clearing models or evaluating callback strings', () => {
    const source = viewer(), target = viewer();
    source.addSphere({ center: { x: 0, y: 0, z: 0 }, radius: 1 });
    target.addModel('1\natom\nC 0 0 0\n', 'xyz');
    const model = target.getModel();
    const snapshot = roundtrip(source.getInternalState());
    snapshot.shapes[0].style.callback = 'function () { throw new Error("must not execute"); }';
    target.setInternalState({ shapes: snapshot.shapes }, { partial: true });
    expect(target.getModel()).toBe(model);
    expect(target.getShape(0).callback).toBeUndefined();
    expect(target.getShape(0).clickable).toBe(false);
    target.setInternalState({ shapes: [], labels: [], surfaces: [] }, { partial: true });
    expect(target.getShape(0)).toBeUndefined();
    expect(target.getModel()).toBe(model);
    target.setInternalState({ models: [] });
    expect(target.selectedAtoms({})).toHaveLength(0);
});

test('remote snapshots retain the timeline without requesting frames or wrapping overlays early', async () => {
    const source = viewer(), target = viewer();
    source.addModel('1\natom\nC 3 0 0\n', 'xyz');
    const internal = source.getModel().getInternalState();
    internal.frames = [internal.atoms];
    Object.assign(internal.frames, { url: 'https://trajectory.example', path: 'classroom', numFrames: 20 });
    source.getModel().setInternalState(internal);
    source.addSphere({ center: { x: 0, y: 2, z: 0 }, radius: 0.3, frame: 5 });
    const snapshot = roundtrip(source.getInternalState({ compact: true }));
    const request = jest.spyOn(global, 'fetch');
    target.setInternalState(snapshot);
    await target.setFrame(11); target.render();
    expect(target.getNumFrames()).toBe(20);
    expect(target.getFrame()).toBe(11);
    expect(target.getShape(0).renderedShapeObj).toBeNull();
    expect(target.selectedAtoms({})[0].x).toBe(3);
    expect(request).not.toHaveBeenCalled();
    expect(roundtrip(target.getInternalState({ compact: true })).models[0].snapshotFrameCount).toBe(20);
});

test('lightweight render subscriptions defer snapshots and unsubscribe cleanly', () => {
    const source = viewer(), listener = jest.fn();
    const capture = jest.spyOn(source, 'getInternalState');
    const unsubscribe = source.subscribeStateChanges(listener);
    source.render();
    expect(listener).toHaveBeenCalledTimes(1);
    expect(capture).not.toHaveBeenCalled();
    unsubscribe(); source.render();
    expect(listener).toHaveBeenCalledTimes(1);
});
