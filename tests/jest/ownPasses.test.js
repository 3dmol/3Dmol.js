global.URL.createObjectURL = function () {};
const $3Dmol = require('../../build/3Dmol.js');
const realSetupRenderer = $3Dmol.GLViewer.prototype.setupRenderer;
const viewers = [];

function viewer() {
    const setup = jest.spyOn($3Dmol.GLViewer.prototype, 'setupRenderer').mockImplementation(function () {
        const canvas = document.createElement('canvas');
        this.renderer = {
            domElement: canvas, getCanvas: () => canvas, getAspect: () => 1,
            setSize() {}, setClearColorHex() {}, setViewport() {}, supportedExtensions: () => ({}),
            ownPasses: [], dispose: jest.fn()
        };
    });
    try {
        const v = new $3Dmol.GLViewer(document.createElement('div'), { nomouse: true, autoDestroy: false });
        viewers.push(v);
        return v;
    } finally { setup.mockRestore(); }
}

afterEach(() => {
    for (const v of viewers.splice(0)) v.destroy();
});

test('passes receive frame context and matrices, and can be removed between frames', () => {
    const v = viewer(), first = jest.fn(), second = jest.fn();
    const remove = v.addOwnPass(first);
    v.addOwnPass(second);
    const frame = { gl: {}, framebuffer: null, viewport: new Int32Array([0, 0, 300, 220]) };
    const draw = () => v.renderer.ownPasses.forEach(pass => pass(frame));
    draw();
    expect(first).toHaveBeenCalledTimes(1);
    expect(first.mock.calls[0][0]).toEqual({ ...frame,
        view: new $3Dmol.Matrix4().multiplyMatrices(v.camera.matrixWorldInverse, v.modelGroup.matrixWorld).elements,
        projection: v.camera.projectionMatrix.elements });
    remove(); remove();
    draw();
    expect(first).toHaveBeenCalledTimes(1);
    expect(second).toHaveBeenCalledTimes(2);
});

test('registrations and their removal functions survive renderer replacement', () => {
    const v = viewer(), callback = jest.fn(), oldRenderer = v.renderer;
    const remove = v.addOwnPass(callback);
    // Exercise actual setupRenderer without allocating a browser GL context.
    v.WIDTH = v.HEIGHT = 0;
    realSetupRenderer.call(v);
    expect(v.renderer).not.toBe(oldRenderer);
    expect(oldRenderer.dispose).toHaveBeenCalledTimes(1);
    expect(v.renderer.ownPasses).toHaveLength(1);
    v.renderer.ownPasses[0]({ gl: {}, framebuffer: null, viewport: new Int32Array(4) });
    expect(callback).toHaveBeenCalledTimes(1);
    remove();
    expect(v.renderer.ownPasses).toHaveLength(0);
});

test('destroy releases registrations and their removal functions remain safe', () => {
    const v = viewer(), renderer = v.renderer;
    const remove = v.addOwnPass(jest.fn());
    v.addOwnPass(jest.fn());
    v.destroy();
    expect(renderer.ownPasses).toHaveLength(0);
    expect(() => { remove(); remove(); }).not.toThrow();
});
