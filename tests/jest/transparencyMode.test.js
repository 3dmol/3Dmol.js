global.URL.createObjectURL = function () {};
const $3Dmol = require("../../build/3Dmol.js");

const flush = async () => { await Promise.resolve(); await Promise.resolve(); };
const fog = { color: { r: 1, g: 1, b: 1 }, near: 1, far: 100 };

function camera() {
    const setup = jest.spyOn($3Dmol.GLViewer.prototype, "setupRenderer").mockImplementation(function () {
        this.renderer = {
            domElement: document.createElement("canvas"), getAspect: () => 1,
            setSize() {}, setClearColorHex() {}, setViewport() {}, supportedExtensions: () => ({})
        };
    });
    try {
        return new $3Dmol.GLViewer(document.createElement("div"), { nomouse: true, autoDestroy: false }).camera;
    } finally {
        setup.mockRestore();
    }
}

function mesh(properties = {}, alpha = false) {
    const shape = new $3Dmol.GLShape({});
    shape.addCustom({
        vertexArr: [{ x: 0, y: 0, z: 0 }, { x: 1, y: 0, z: 0 }, { x: 0, y: 1, z: 0 }],
        faceArr: [0, 1, 2]
    });
    let root;
    shape.globj({ add(value) { root = value; }, remove() {} });
    const object = root.children[0];
    Object.assign(object.material, properties);
    object.geometry.alpha = alpha;
    object._modelViewMatrix = new $3Dmol.Matrix4();
    object._normalMatrix = new $3Dmol.Matrix3();
    const buffer = object.geometry.geometryGroups[0];
    buffer.__webglFaceBuffer = {};
    return { shape, object, buffer, render: true, clone: jest.spyOn(object.material, "clone") };
}

// Keep material preparation, shader caching, and the actual draw pipeline. Only the
// GPU and postprocessing are replaced; browser tests verify compiled shader pixels.
function fixture(records = [], { version = 2, mode } = {}) {
    const viewer = Object.create($3Dmol.GLViewer.prototype);
    Object.assign(viewer, { config: mode ? { transparencyMode: mode } : {}, WIDTH: 0, HEIGHT: 0 });
    viewer.setupRenderer();
    const renderer = viewer.renderer, programs = new Set(), sources = [], draws = [];
    const state = { blend: false, depthWrite: true, current: null };
    let constant = 100;
    const gl = new Proxy({
        isContextLost: () => false,
        createProgram: jest.fn(() => {
            const program = { stages: [] };
            programs.add(program);
            return program;
        }),
        deleteProgram: jest.fn(program => expect(programs.delete(program)).toBe(true)),
        createShader: type => ({ type }),
        shaderSource: (shader, source) => { shader.source = source; sources.push(source); },
        getShaderParameter: () => true,
        attachShader: (program, shader) => {
            program.stages.push(shader);
            if (shader.type === gl.FRAGMENT_SHADER) program.fragment = shader.source;
        },
        getProgramParameter: () => true,
        getUniformLocation: () => null,
        getAttribLocation: () => -1,
        enable: capability => { if (capability === gl.BLEND) state.blend = true; },
        disable: capability => { if (capability === gl.BLEND) state.blend = false; },
        depthMask: value => { state.depthWrite = value; },
        drawElements: jest.fn(() => draws.push({ ...state, ...state.current })),
        createTexture: jest.fn(() => ({})), createFramebuffer: jest.fn(() => ({}))
    }, {
        get(target, key) {
            if (key in target) return target[key];
            if (/^[A-Z0-9_]+$/.test(key)) return target[key] = constant++;
            return target[key] = jest.fn();
        }
    });
    renderer._gl = renderer.context = gl;
    renderer._webglversion = version;
    renderer.autoUpdateScene = renderer.autoUpdateObjects = false;
    renderer.setViewport = jest.fn();
    renderer.setFrameBuffer = jest.fn();
    renderer.renderFrameBuffertoScreen = jest.fn();
    renderer.renderSprites = jest.fn();
    const renderBuffer = renderer.renderBuffer;
    jest.spyOn(renderer, "renderBuffer").mockImplementation(function (view, lights, fog, material, buffer, object) {
        state.current = { material, object };
        if (material.volumetric) draws.push({ ...state, ...state.current });
        else renderBuffer.call(this, view, lights, fog, material, buffer, object);
    });
    const scene = { __lights: [], __webglObjects: records, __webglSprites: [], fog };
    const view = camera();
    const env = {
        renderer, gl, programs, sources, draws, state, scene, camera: view,
        draw() { draws.length = 0; renderer.render(scene, view); }
    };
    environments.push(env);
    return env;
}

let environments;

describe("single-layer transparency invariants", () => {
    beforeEach(() => { environments = []; });
    afterEach(async () => {
        for (const { renderer } of environments) renderer.dispose();
        await flush();
        for (const { programs } of environments) expect(programs.size).toBe(0);
        jest.restoreAllMocks();
    });

    test("the default keeps its depth prime, blending, and shader allocation count", async () => {
        const opaque = mesh(), front = mesh({ transparent: true, opacity: 0.5 });
        const back = mesh({ transparent: true, opacity: 0.3 });
        const env = fixture([opaque, front, back]);
        expect(env.renderer.getTransparencyMode()).toBe("single");
        env.draw();
        expect(env.draws).toHaveLength(5);
        expect(env.draws.filter(draw => draw.material.opacity === 0)).toHaveLength(2);
        expect(env.draws.filter(draw => draw.material.transparent).every(draw => draw.blend)).toBe(true);
        expect(opaque.clone).not.toHaveBeenCalled();
        expect(front.clone).toHaveBeenCalledTimes(1);
        expect(back.clone).toHaveBeenCalledTimes(1);
        const programCount = env.gl.createProgram.mock.calls.length;
        env.draw();
        await flush();
        expect(env.draws).toHaveLength(5);
        expect(env.gl.createProgram).toHaveBeenCalledTimes(programCount);
        expect(env.gl.createTexture).not.toHaveBeenCalled();
        expect(env.gl.createFramebuffer).not.toHaveBeenCalled();
    });

    test("zero-opacity material does not prime depth or draw over visible geometry", () => {
        const hidden = mesh({ transparent: true, opacity: 0 });
        const visible = mesh({ transparent: true, opacity: 0.5 });
        const env = fixture([hidden, visible]);
        env.draw();
        expect(env.draws).toHaveLength(2);
        expect(env.draws.every(draw => draw.object === visible.object)).toBe(true);
        expect(hidden.clone).not.toHaveBeenCalled();
    });

    test("per-atom alpha retains sorting and its non-writing depth behavior", () => {
        const entry = mesh({ transparent: true, opacity: 1, depthWrite: false }, true);
        const env = fixture([entry]);
        const sort = jest.spyOn(env.renderer, "sortAlphaQuads").mockImplementation(() => {});
        env.draw(); env.draw();
        expect(sort).toHaveBeenCalledTimes(2);
        expect(env.draws[0].depthWrite).toBe(false);
    });

    test("volumes retain their separate blended pass and opaque AO preparation", () => {
        const opaque = mesh({ hasAO: true }), transparent = mesh({ transparent: true, opacity: 0.5 });
        const volume = mesh({ volumetric: true, transparent: true });
        const env = fixture([opaque, transparent, volume]);
        env.renderer._fb = {}; env.renderer._screenshader = {};
        env.draw();
        expect(opaque.hasAO).toBe(true); expect(opaque.opaqueShaded).toBeTruthy();
        const volumeDraws = env.draws.filter(draw => draw.object === volume.object);
        expect(volumeDraws).toHaveLength(1);
        expect(volumeDraws[0].material).toBe(volume.object.material);
        expect(volumeDraws[0].blend).toBe(true);
    });

    test("repeated single-layer frames share bounded programs and release them on disposal", async () => {
        const first = mesh({ transparent: true, opacity: 0.5 });
        const second = mesh({ transparent: true, opacity: 0.7 });
        const env = fixture([first, second]);
        for (let i = 0; i < 8; i++) {
            env.draw(); await flush();
            expect(env.programs.size).toBe(1);
            expect(first.object.material.program).toBe(second.object.material.program);
        }
        env.renderer.dispose();
        first.object.material.dispose(); second.object.material.dispose(); await flush();
        expect(env.programs.size).toBe(0);
    });

    test("invalid modes preserve the selected weighted mode", () => {
        const { renderer } = fixture([], { mode: "weighted" });
        expect(() => renderer.setTransparencyMode("unknown")).toThrow();
        expect(renderer.getTransparencyMode()).toBe("weighted");
    });
});
