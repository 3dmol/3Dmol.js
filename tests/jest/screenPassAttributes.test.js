global.URL.createObjectURL = function () {};
const $3Dmol = require("../../build/3Dmol.js");

function fixture() {
    const calls = [];
    const gl = new Proxy({
        isContextLost: () => false,
        disableVertexAttribArray: jest.fn(loc => calls.push(["disable", Number(loc)])),
        drawArrays: jest.fn(() => calls.push(["draw"]))
    }, {
        get(target, key) {
            if (key in target) return target[key];
            if (/^[A-Z0-9_]+$/.test(key)) return target[key] = key;
            return target[key] = jest.fn();
        }
    });
    const viewer = Object.create($3Dmol.GLViewer.prototype);
    Object.assign(viewer, { config: { antialias: false, upscale: false }, WIDTH: 0, HEIGHT: 0 });
    viewer.setupRenderer();
    const renderer = viewer.renderer;
    renderer._gl = renderer.context = gl;
    renderer._webglversion = 2;
    return { renderer, calls };
}

describe("screen pass attributes", () => {
    test("mesh attributes are disabled before the screen quad is drawn", () => {
        const { renderer, calls } = fixture();
        renderer._fb = {};
        renderer._screenshader = {};
        renderer._vertexattribpos = 0;
        renderer._enabledAttributes = { 1: true, 2: true };
        renderer.renderFrameBuffertoScreen();
        const draw = calls.findIndex(([kind]) => kind === "draw");
        expect(draw).toBeGreaterThan(-1);
        expect(calls.slice(0, draw)).toEqual(expect.arrayContaining([["disable", 1], ["disable", 2]]));
        expect(renderer._enabledAttributes).toEqual({ 0: true, 1: false, 2: false });
    });
});
