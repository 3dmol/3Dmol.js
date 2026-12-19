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

function mesh(transparent = true) {
    const shape = new $3Dmol.GLShape({ opacity: transparent ? 0.5 : 1 });
    shape.addCustom({
        vertexArr: [{ x: 0, y: 0, z: 0 }, { x: 1, y: 0, z: 0 }, { x: 0, y: 1, z: 0 }],
        faceArr: [0, 1, 2]
    });
    let root;
    shape.globj({ add(value) { root = value; }, remove() {} });
    const object = root.children[0];
    object._modelViewMatrix = new $3Dmol.Matrix4();
    object._normalMatrix = new $3Dmol.Matrix3();
    const buffer = object.geometry.geometryGroups[0];
    buffer.__webglFaceBuffer = {};
    return { object, buffer, render: true };
}

// Record actual renderer allocation, attachment, shader, and blend operations.
// Browser tests cover numerical pixel results, including non-opaque backgrounds.
function fixture(records = [mesh()], { mode = "hybrid", version = 2, float = true } = {}) {
    const viewer = Object.create($3Dmol.GLViewer.prototype);
    Object.assign(viewer, { config: { transparencyMode: mode, antialias: false, upscale: false }, WIDTH: 0, HEIGHT: 0 });
    viewer.setupRenderer();
    const renderer = viewer.renderer;
    const live = { Texture: new Set(), Framebuffer: new Set(), Buffer: new Set(), Program: new Set(), Shader: new Set() };
    const storage = new Map(), samplers = new Map(), attachments = new Map(), events = [], draws = [];
    const boundTextures = new Map();
    const state = {
        framebuffer: null, texture: null, program: null, object: null,
        blend: false, depthWrite: true, depthTest: true, blendFunc: [],
        color: [0, 0, 0, 0], incomplete: false, failPrograms: 0,
        failWeightedPrograms: 0, failCompositePrograms: 0, failHybridPrograms: 0,
        failHybridComposite: 0, failHybridAccumulator: 0, failReduction: false,
        failAllocation: "", transparencyPass: null, textureUnit: 0
    };
    let constant = 100;
    const snapshot = () => ({
        framebuffer: state.framebuffer,
        color: attachments.get(state.framebuffer)?.get(gl.COLOR_ATTACHMENT0),
        depth: attachments.get(state.framebuffer)?.get(gl.DEPTH_ATTACHMENT),
        blend: state.blend, depthWrite: state.depthWrite, depthTest: state.depthTest,
        blendFunc: [...state.blendFunc], program: state.program, object: state.object,
        opacity: state.opacity,
        sampledTextures: new Map(Array.from(state.program?.textureUnits || [], ([name, unit]) => [name, boundTextures.get(unit)])),
        transparencyPass: state.program?.fragment?.includes("uniform float transparencyPass") ? state.transparencyPass : null
    });
    const methods = {
        COLOR_BUFFER_BIT: 0x4000, DEPTH_BUFFER_BIT: 0x0100, STENCIL_BUFFER_BIT: 0x0400,
        TEXTURE0: 0x84C0, TEXTURE1: 0x84C1,
        drawingBufferWidth: 100, drawingBufferHeight: 80,
        isContextLost: () => false,
        getExtension: jest.fn(name => name === "EXT_color_buffer_float" && float ? {} : null),
        activeTexture: unit => { state.textureUnit = unit - gl.TEXTURE0; },
        bindTexture: (target, texture) => { state.texture = texture; boundTextures.set(state.textureUnit, texture); },
        texImage2D: jest.fn((target, level, internalFormat, width, height, border, format, type) => {
            expect(live.Texture.has(state.texture)).toBe(true);
            storage.set(state.texture, { internalFormat, width, height, format, type });
        }),
        texParameteri: jest.fn((target, parameter, value) => {
            if (!samplers.has(state.texture)) samplers.set(state.texture, new Map());
            samplers.get(state.texture).set(parameter, value);
        }),
        bindFramebuffer: (target, framebuffer) => { state.framebuffer = framebuffer; },
        framebufferTexture2D: (target, attachment, textarget, texture) => {
            if (!attachments.has(state.framebuffer)) attachments.set(state.framebuffer, new Map());
            attachments.get(state.framebuffer).set(attachment, texture);
        },
        checkFramebufferStatus: jest.fn(() => state.incomplete ? gl.FRAMEBUFFER_UNSUPPORTED : gl.FRAMEBUFFER_COMPLETE),
        clearColor: (...values) => { state.color = values; },
        clear: jest.fn(bits => events.push({ kind: "clear", bits, value: [...state.color], ...snapshot() })),
        clearBufferfv: jest.fn((buffer, drawbuffer, value) => events.push({
            kind: "clearBuffer", buffer, value: Array.from(value), ...snapshot()
        })),
        shaderSource: (shader, source) => { shader.source = source; },
        getShaderParameter: () => true,
        attachShader: (program, shader) => {
            if (shader.type === gl.FRAGMENT_SHADER) {
                program.fragment = shader.source;
                if (state.failWeightedPrograms && shader.source.includes("uniform float transparencyPass")) {
                    program.fail = true;
                    state.failWeightedPrograms--;
                }
                if (state.failCompositePrograms && shader.source.includes("uniform sampler2D sceneColor")) {
                    program.fail = true;
                    state.failCompositePrograms--;
                }
                if (state.failHybridPrograms && /#define HYBRID/.test(shader.source) &&
                    shader.source.includes("uniform float transparencyPass")) {
                    program.fail = true; state.failHybridPrograms--;
                }
                if (state.failHybridComposite && /#define HYBRID/.test(shader.source) &&
                    shader.source.includes("uniform sampler2D sceneColor")) {
                    program.fail = true; state.failHybridComposite--;
                }
                if (state.failHybridAccumulator && shader.source.includes("hybridPeelColor")) {
                    program.fail = true; state.failHybridAccumulator--;
                }
                if (state.failReduction && shader.source.includes("fragmentCounts")) program.fail = true;
            }
        },
        getProgramParameter: program => !program.fail,
        getProgramInfoLog: () => "controlled OIT link failure",
        getUniformLocation: (program, name) => {
            const samplerNames = [...program.fragment.matchAll(/uniform\s+(?:(?:lowp|mediump|highp)\s+)?sampler2D\s+(\w+)/g)].map(match => match[1]);
            return (name === "transparencyPass" && program.fragment.includes(name)) || samplerNames.includes(name) ? { name, program } : null;
        },
        uniform1i: (location, unit) => {
            if (location) {
                location.program.textureUnits ||= new Map();
                location.program.textureUnits.set(location.name, unit);
            }
        },
        uniform1f: jest.fn((location, value) => {
            if (location?.name === "transparencyPass") state.transparencyPass = value;
        }),
        getAttribLocation: (program, name) => name === "vertexPosition" ? 0 : -1,
        useProgram: program => { state.program = program; },
        enable: capability => {
            if (capability === gl.BLEND) state.blend = true;
            if (capability === gl.DEPTH_TEST) state.depthTest = true;
        },
        disable: capability => {
            if (capability === gl.BLEND) state.blend = false;
            if (capability === gl.DEPTH_TEST) state.depthTest = false;
        },
        depthMask: value => { state.depthWrite = value; },
        blendFunc: (src, dst) => { state.blendFunc = [src, dst, src, dst]; },
        blendFuncSeparate: (...factors) => { state.blendFunc = factors; },
        drawElements: jest.fn(recordDraw),
        drawArrays: jest.fn(recordDraw)
    };
    function recordDraw() {
        const draw = snapshot();
        for (const [name, texture] of draw.sampledTextures) {
            if (texture && draw.framebuffer && (texture === draw.color || texture === draw.depth)) {
                throw new Error(`Framebuffer feedback through ${name} in transparency pass ${draw.transparencyPass}`);
            }
        }
        draws.push(draw); events.push({ kind: "draw", ...draw });
    }
    for (const kind of Object.keys(live)) {
        methods["create" + kind] = jest.fn(type => {
            if (state.failAllocation === kind) {
                state.failAllocation = "";
                return null;
            }
            const handle = { kind, type };
            if (kind === "Program") {
                handle.fail = state.failPrograms > 0;
                if (handle.fail) state.failPrograms--;
            }
            live[kind].add(handle);
            return handle;
        });
        methods["delete" + kind] = jest.fn(handle => {
            expect(live[kind].delete(handle)).toBe(true);
            if (kind === "Texture") storage.delete(handle);
        });
    }
    const gl = new Proxy(methods, { get(target, key) {
        if (key in target) return target[key];
        if (/^[A-Z0-9_]+$/.test(key)) return target[key] = constant++;
        return target[key] = jest.fn();
    } });
    renderer._gl = renderer.context = gl;
    renderer._webglversion = version;
    renderer._extColorBufferFloat = float ? {} : null;
    renderer.autoUpdateObjects = renderer.autoUpdateScene = false;
    renderer.renderSprites = jest.fn();
    const renderBuffer = renderer.renderBuffer;
    jest.spyOn(renderer, "renderBuffer").mockImplementation(function (view, lights, fog, material, buffer, object) {
        state.object = object; state.opacity = material.opacity;
        try { return renderBuffer.call(this, view, lights, fog, material, buffer, object); }
        finally { state.object = null; }
    });
    renderer.setSize(100, 80);
    const scene = { __lights: [], __webglObjects: records, __webglSprites: [], fog };
    const view = camera();
    const env = {
        renderer, gl, live, storage, samplers, attachments, state, events, draws, scene,
        draw() { draws.length = events.length = 0; renderer.render(scene, view); },
        geometryDraws() { return draws.filter(draw => draw.object); }
    };
    environments.push(env);
    return env;
}

let environments;

describe("hybrid transparency resource lifetime and fallback", () => {
    beforeEach(() => {
        environments = [];
        jest.spyOn(console, "error").mockImplementation(() => {});
        jest.spyOn(console, "warn").mockImplementation(() => {});
    });
    afterEach(async () => {
        for (const { renderer } of environments) renderer.dispose();
        await flush();
        for (const { live } of environments) {
            for (const handles of Object.values(live)) expect(handles.size).toBe(0);
        }
        jest.restoreAllMocks();
    });

    test("opaque-only hybrid scenes allocate no extra transparency resources", () => {
        const opaque = mesh(false), hidden = mesh(); hidden.object.visible = false;
        const env = fixture([opaque, hidden]);
        const textures = env.gl.createTexture.mock.calls.length;
        const framebuffers = env.gl.createFramebuffer.mock.calls.length;
        env.draw();
        expect(env.renderer.getTransparencyMode()).toBe("hybrid");
        expect(env.renderer.getEffectiveTransparencyMode()).toBe("hybrid");
        expect(env.gl.createTexture).toHaveBeenCalledTimes(textures);
        expect(env.gl.createFramebuffer).toHaveBeenCalledTimes(framebuffers);
        expect(env.geometryDraws()).toHaveLength(1);
    });

    test("repeated hybrid frames reuse programs and texture storage and dispose exactly once", async () => {
        const env = fixture([mesh(false), mesh(), mesh()]);
        env.draw(); await flush();
        expect(env.renderer.getEffectiveTransparencyMode()).toBe("hybrid");
        const textures = env.gl.createTexture.mock.calls.length;
        const programs = env.gl.createProgram.mock.calls.length;
        const stores = env.gl.texImage2D.mock.calls.length;
        const handles = new Set(env.live.Texture);
        for (let frame = 0; frame < 5; frame++) { env.draw(); await flush(); }
        expect(env.gl.createTexture).toHaveBeenCalledTimes(textures);
        expect(env.gl.createProgram).toHaveBeenCalledTimes(programs);
        expect(env.gl.texImage2D).toHaveBeenCalledTimes(stores);
        expect(env.live.Texture).toEqual(handles);
        expect(env.live.Shader.size).toBe(0);
        env.renderer.dispose(); await flush();
        for (const resources of Object.values(env.live)) expect(resources.size).toBe(0);
        expect(() => env.renderer.dispose()).not.toThrow();
    });

    test("resize updates all hybrid targets once without abandoning their handles", () => {
        const env = fixture(); env.draw();
        const handles = new Set(env.live.Texture);
        env.renderer.setSize(160, 90); env.draw();
        for (const texture of env.live.Texture) expect(env.storage.get(texture)).toMatchObject({ width: 160, height: 90 });
        const allocations = env.gl.texImage2D.mock.calls.length;
        env.draw();
        expect(env.gl.texImage2D).toHaveBeenCalledTimes(allocations);
        expect(env.live.Texture).toEqual(handles);
    });

    test("opaque depth survives peeling and hybrid restores shared-context state", () => {
        const opaque = mesh(false), transparent = mesh();
        const env = fixture([opaque, transparent]); env.draw();
        env.gl.disable(env.gl.DEPTH_TEST); env.gl.depthMask(false); env.draw();
        const opaqueDraw = env.geometryDraws().find(draw => draw.object === opaque.object);
        expect(opaqueDraw.depthTest).toBe(true); expect(opaqueDraw.depthWrite).toBe(true);
        const afterOpaque = env.events.slice(env.events.findIndex(event => event.kind === "draw" && event.object === opaque.object) + 1);
        expect(afterOpaque.filter(event => event.kind === "clear" && (event.bits & env.gl.DEPTH_BUFFER_BIT) &&
            event.depth === env.renderer._depthTexture)).toHaveLength(0);
        expect(env.geometryDraws().filter(draw => draw.object === opaque.object)).toHaveLength(1);
        expect(env.draws[env.draws.length - 1].framebuffer).toBeNull();
    });

    test("front layers use independent depth targets while the weighted tail preserves opaque depth", () => {
        const opaque = mesh(false), transparent = mesh();
        const env = fixture([opaque, transparent]); env.draw();
        const r = env.renderer, passes = env.geometryDraws().filter(draw => draw.object === transparent.object);
        expect(passes.map(draw => draw.transparencyPass)).toEqual([3, 4, 0, 1]);
        for (let i = 0; i < 2; i++) {
            const draw = passes[i];
            expect(draw.color).toBe(r._hybridColorTextures[0]);
            expect(draw.depth).toBe(r._hybridDepthTextures[i]);
            expect(draw.depth).not.toBe(r._depthTexture);
            expect(draw.depthWrite).toBe(true); expect(draw.depthTest).toBe(true); expect(draw.blend).toBe(false);
        }
        for (const draw of passes.slice(2)) {
            expect(draw.depth).toBe(r._depthTexture);
            expect(draw.depthWrite).toBe(false); expect(draw.depthTest).toBe(true); expect(draw.blend).toBe(true);
        }
        expect(passes.slice(2).map(draw => draw.color)).toEqual([r._oitAccumTexture, r._oitRevealTexture]);
    });


    test("changing peel counts reuses fixed targets and preserves each layer before the next draw", async () => {
        const env = fixture(), r = env.renderer;
        expect(r.getDepthPeelLayers()).toBe(2);
        env.draw(); await flush();
        const textures = new Set(env.live.Texture), programs = env.gl.createProgram.mock.calls.length;
        const allocations = env.gl.texImage2D.mock.calls.length;
        expect(r._hybridColorTextures).toHaveLength(2);
        expect(r._hybridDepthTextures).toHaveLength(2);
        for (const count of [1, 3, 2, 8, 16, 1]) {
            r.setDepthPeelLayers(count); env.draw(); await flush();
            expect(r.getDepthPeelLayers()).toBe(count);
            expect(r.getEffectiveTransparencyMode()).toBe("hybrid");
            const geometry = env.geometryDraws(), peels = geometry.filter(draw => draw.transparencyPass >= 3);
            const tail = geometry.filter(draw => draw.transparencyPass < 2);
            expect(peels).toHaveLength(count);
            expect(tail.map(draw => draw.transparencyPass)).toEqual([0, 1]);
            const accumulated = env.draws.filter(draw => draw.color === r._hybridColorTextures[1]);
            expect(accumulated).toHaveLength(count);
            for (let i = 0; i < count; i++) {
                expect(peels[i].color).toBe(r._hybridColorTextures[0]);
                expect(peels[i].depth).toBe(r._hybridDepthTextures[i % 2]);
                expect(peels[i].sampledTextures.get("hybridPreviousDepth")).toBe(i ? r._hybridDepthTextures[(i - 1) % 2] : r._depthTexture);
                expect(peels[i]).toMatchObject({ depthWrite: true, depthTest: true, blend: false });
                expect(accumulated[i]).toMatchObject({ depthWrite: false, depthTest: false, blend: true });
                expect(accumulated[i].sampledTextures.get("hybridPeelColor")).toBe(r._hybridColorTextures[0]);
                expect(accumulated[i].blendFunc).toEqual([env.gl.ONE_MINUS_DST_ALPHA, env.gl.ONE, env.gl.ONE_MINUS_DST_ALPHA, env.gl.ONE]);
                expect(env.draws.indexOf(accumulated[i])).toBeGreaterThan(env.draws.indexOf(peels[i]));
                if (i + 1 < count) expect(env.draws.indexOf(accumulated[i])).toBeLessThan(env.draws.indexOf(peels[i + 1]));
            }
            for (const draw of tail) expect(draw.sampledTextures.get("hybridPreviousDepth")).toBe(r._hybridDepthTextures[(count - 1) % 2]);
            const accumulatorClears = env.events.filter(event => event.kind === "clear" &&
                (event.bits & env.gl.COLOR_BUFFER_BIT) && event.color === r._hybridColorTextures[1]);
            expect(accumulatorClears).toHaveLength(1);
            expect(accumulatorClears[0].value).toEqual([0, 0, 0, 0]);
            expect(env.live.Texture).toEqual(textures);
            expect(env.gl.texImage2D).toHaveBeenCalledTimes(allocations);
            expect(env.gl.createProgram).toHaveBeenCalledTimes(programs);
        }
    });

    test.each(["single", "weighted"])("peel settings do not change %s passes or allocate hybrid resources", mode => {
        const env = fixture([mesh(false), mesh()], { mode }), r = env.renderer;
        env.draw();
        const geometryCount = env.geometryDraws().length, drawCount = env.draws.length;
        const textures = new Set(env.live.Texture), programs = env.gl.createProgram.mock.calls.length;
        for (const count of [1, 3, 16]) {
            r.setDepthPeelLayers(count); env.draw();
            expect(r.getEffectiveTransparencyMode()).toBe(mode);
            expect(r._hybridFramebuffer).toBeNull();
            expect(r._hybridColorTextures).toHaveLength(0);
            expect(r._hybridDepthTextures).toHaveLength(0);
            expect(env.live.Texture).toEqual(textures);
            expect(env.gl.createProgram).toHaveBeenCalledTimes(programs);
            expect(env.geometryDraws()).toHaveLength(geometryCount);
            expect(env.draws).toHaveLength(drawCount);
        }
    });

    test("invalid renderer peel counts reject without changing the previous setting", () => {
        const { renderer } = fixture();
        renderer.setDepthPeelLayers(3);
        for (const value of [0, -1, 1.5, NaN, Infinity, "4", null, undefined, Number.MAX_SAFE_INTEGER + 1]) {
            expect(() => renderer.setDepthPeelLayers(value)).toThrow();
            expect(renderer.getDepthPeelLayers()).toBe(3);
        }
        // Validation is not a small device-dependent texture/sampler cap.
        renderer.setDepthPeelLayers(513);
        expect(renderer.getDepthPeelLayers()).toBe(513);
    });

    test("mode switching restores weighted and legacy rendering without leaking resources", async () => {
        const env = fixture();
        for (const mode of ["hybrid", "weighted", "single", "hybrid", "weighted", "hybrid"]) {
            env.renderer.setTransparencyMode(mode); env.draw(); await flush();
            expect(env.renderer.getTransparencyMode()).toBe(mode);
            expect(env.renderer.getEffectiveTransparencyMode()).toBe(mode);
            expect(env.live.Shader.size).toBe(0);
            if (mode === "single") expect(env.geometryDraws().every(draw => draw.blend)).toBe(true);
        }
    });

    test("exact counts once per frame and composites only the measured layers without weighted targets", () => {
        const env = fixture([mesh()], { mode: "exact" });
        const { renderer: r, gl } = env;
        r.setDepthPeelLayers(23);
        env.scene.__webglObjects[0].object.material.depthTest = false;
        let handles;
        for (const count of [3, 0, 1, 6]) {
            gl.readPixels.mockClear().mockImplementationOnce((x, y, w, h, format, type, dst) => { dst[0] = count; });
            env.draw();
            expect(r.getEffectiveTransparencyMode()).toBe("exact");
            expect(gl.readPixels).toHaveBeenCalledTimes(1);
            expect(gl.readPixels).toHaveBeenCalledWith(0, 0, 1, 1, gl.RGBA, gl.FLOAT, expect.any(Float32Array));
            expect(r._oitFramebuffer).toBeNull();
            expect(r._hybridCompositeProgram).toBeNull();
            expect(r.getDepthPeelLayers()).toBe(23);
            const [countPass, ...peels] = env.geometryDraws();
            expect(countPass).toMatchObject({ transparencyPass: 5, depthWrite: false, depth: null,
                blend: true, blendFunc: [gl.ONE, gl.ONE, gl.ONE, gl.ONE] });
            expect(countPass.sampledTextures.get("hybridOpaqueDepth")).toBe(r._depthTexture);
            expect(peels.map(p => p.transparencyPass)).toEqual(Array.from({ length: count }, (_, i) => i ? 4 : 3));
            expect(peels.every(p => p.depthTest && p.depthWrite)).toBe(true);
            const resolved = env.draws.filter(d => d.framebuffer === r._fb);
            expect(resolved).toHaveLength(count ? 1 : 0);
            if (count) {
                expect(resolved[0].sampledTextures.get("hybridPeelColor")).toBe(r._hybridColorTextures[1]);
                expect(resolved[0]).toMatchObject({ blend: true, depthTest: false, depthWrite: false,
                    blendFunc: [gl.ONE, gl.ONE_MINUS_SRC_ALPHA, gl.ONE, gl.ONE_MINUS_SRC_ALPHA] });
            }
            handles ||= new Set(env.live.Texture);
            expect(env.live.Texture).toEqual(handles);
        }
    });

    test("exact reduces odd viewports down to one texel and resizes scratch storage across mode switches", () => {
        const env = fixture([mesh()], { mode: "exact" });
        const { renderer: r, gl } = env;
        gl.readPixels.mockImplementation((x, y, w, h, format, type, dst) => { dst[0] = 2; });
        r.setSize(129, 33);
        gl.viewport.mockClear();
        env.draw();
        const scratch = r._exactReductionTexture;
        expect(env.storage.get(scratch)).toMatchObject({ width: 33, height: 9, internalFormat: gl.R16F });
        expect(gl.viewport.mock.calls.slice(1, 6).map(args => args.slice(2))).toEqual([
            [33, 9], [9, 3], [3, 1], [1, 1], [129, 33]
        ]);
        const color = r._hybridColorTextures[0];
        expect(env.draws.filter(d => d.program === r._exactReductionProgram).map(d => d.color))
            .toEqual([scratch, color, scratch, color]);
        for (const mode of ["hybrid", "weighted", "single", "exact"]) {
            r.setTransparencyMode(mode);
            if (mode === "hybrid") r.setSize(23, 67);
            env.draw();
            expect(r.getEffectiveTransparencyMode()).toBe(mode);
            expect(gl.readPixels).toHaveBeenCalledTimes(mode === "exact" ? 2 : 1);
        }
        expect(r._exactReductionTexture).toBe(scratch);
        expect(env.storage.get(scratch)).toMatchObject({ width: 6, height: 17 });
        r.setSize(1, 1);
        env.draw();
        expect(env.draws.filter(d => d.program === r._exactReductionProgram)).toHaveLength(0);
        expect(gl.readPixels).toHaveBeenCalledTimes(3);
    });

    test.each([0, 3])("exact recounts behind a saturated batch, preserving all peels with %i remaining", remaining => {
        const env = fixture([mesh()], { mode: "exact" });
        const { renderer: r, gl } = env;
        for (const count of [2048, remaining]) {
            gl.readPixels.mockImplementationOnce((x, y, w, h, format, type, dst) => { dst[0] = count; });
        }
        env.draw();
        expect(gl.readPixels).toHaveBeenCalledTimes(2);
        const passes = env.geometryDraws();
        expect(passes).toHaveLength(2048 + 2 + remaining);
        expect(passes[2049].transparencyPass).toBe(6);
        expect(passes[2049].sampledTextures.get("hybridPreviousDepth")).toBe(r._hybridDepthTextures[1]);
        if (remaining) {
            expect(passes[2050].transparencyPass).toBe(4);
            expect(passes[2050].sampledTextures.get("hybridPreviousDepth")).toBe(r._hybridDepthTextures[1]);
        }
        const front = r._hybridColorTextures[1];
        expect(env.draws.filter(d => d.color === front)).toHaveLength(2048 + remaining);
        expect(env.events.filter(e => e.kind === "clear" && e.color === front)).toHaveLength(1);
        const resolved = env.draws.find(d => d.framebuffer === r._fb);
        expect(resolved.blend).toBe(true);
        expect(resolved.sampledTextures.get("hybridPeelColor")).toBe(front);
    });

    test.each(["shader", "readback", "geometry"])("exact %s failure releases peels and retries on request", failure => {
        const env = fixture([mesh()], { mode: "exact" });
        const { renderer: r, gl } = env;
        if (failure === "shader") env.state.failReduction = true;
        if (failure === "geometry") env.state.failHybridPrograms = 1;
        if (failure === "readback") gl.readPixels.mockImplementationOnce(() => { throw new Error("read failed"); });
        for (let i = 0; i < 2; i++) {
            env.draw();
            expect(r.getEffectiveTransparencyMode()).toBe("weighted");
            expect(r._exactReductionTexture).toBeNull();
            expect(r._hybridFramebuffer).toBeNull();
            expect(env.geometryDraws().slice(-2).map(d => d.transparencyPass)).toEqual([0, 1]);
        }
        expect(console.warn).toHaveBeenCalledTimes(1);
        expect(String(console.warn.mock.calls[0][0])).toMatch(/exact.*weighted/i);
        env.state.failReduction = false;
        gl.readPixels.mockImplementationOnce((x, y, w, h, format, type, dst) => { dst[0] = 1; });
        r.setTransparencyMode("exact");
        env.draw();
        expect(r.getEffectiveTransparencyMode()).toBe("exact");
        expect(env.geometryDraws().map(d => d.transparencyPass)).toEqual([5, 3]);
    });

    test.each([{ version: 1, float: true }, { version: 2, float: false }])(
        "unsupported hybrid capabilities fall back to nearest-layer blending (%o)", options => {
            const env = fixture([mesh()], options);
            const textures = env.gl.createTexture.mock.calls.length;
            env.draw();
            expect(env.renderer.getTransparencyMode()).toBe("hybrid");
            expect(env.renderer.getEffectiveTransparencyMode()).toBe("single");
            expect(env.gl.createTexture).toHaveBeenCalledTimes(textures);
            const draws = env.geometryDraws();
            expect(draws).toHaveLength(2);
            expect(draws.filter(draw => draw.opacity === 0 && draw.depthWrite)).toHaveLength(1);
            expect(draws.every(draw => draw.blend)).toBe(true);
            expect(console.warn).toHaveBeenCalledTimes(1);
            expect(String(console.warn.mock.calls[0][0])).toMatch(/hybrid.*single-layer/i);
            env.draw(); env.draw(); expect(console.warn).toHaveBeenCalledTimes(1);
            env.renderer.setTransparencyMode("hybrid"); env.draw(); expect(console.warn).toHaveBeenCalledTimes(2);
        }
    );

    test.each(["Texture", "Framebuffer", "incomplete target", "composite shader", "accumulator shader"])(
        "hybrid %s failure falls back to weighted once, frees partial peels, and permits retry", failure => {
            const env = fixture(), r = env.renderer;
            const original = r.prepareHybridTransparency;
            r.prepareHybridTransparency = function (...args) {
                r.prepareHybridTransparency = original;
                if (failure === "incomplete target") env.state.incomplete = true;
                else if (failure === "composite shader") env.state.failHybridComposite = 1;
                else if (failure === "accumulator shader") env.state.failHybridAccumulator = 1;
                else env.state.failAllocation = failure;
                try { return original.apply(this, args); }
                finally { env.state.incomplete = false; }
            };
            env.draw();
            expect(r.getTransparencyMode()).toBe("hybrid");
            expect(r.getEffectiveTransparencyMode()).toBe("weighted");
            expect(r._hybridFramebuffer).toBeNull();
            expect(r._hybridColorTextures.every(texture => !texture)).toBe(true);
            expect(r._hybridDepthTextures.every(texture => !texture)).toBe(true);
            expect(r._oitFramebuffer).toBeTruthy();
            expect(env.geometryDraws().map(draw => draw.transparencyPass)).toEqual([0, 1]);
            expect(console.warn).toHaveBeenCalledTimes(1);
            expect(String(console.warn.mock.calls[0][0])).toMatch(/hybrid.*weighted/i);
            const allocations = env.gl.createTexture.mock.calls.length;
            env.draw(); env.draw();
            expect(env.gl.createTexture).toHaveBeenCalledTimes(allocations);
            expect(console.warn).toHaveBeenCalledTimes(1);
            r.setTransparencyMode("hybrid"); env.draw();
            expect(r.getEffectiveTransparencyMode()).toBe("hybrid");
            expect(r._hybridFramebuffer).toBeTruthy();
        }
    );

    test("hybrid geometry link failure replays weighted geometry without losing the opaque scene", () => {
        const opaque = mesh(false), first = mesh(), second = mesh();
        const env = fixture([opaque, first, second]); env.state.failHybridPrograms = 1;
        env.draw();
        expect(env.renderer.getTransparencyMode()).toBe("hybrid");
        expect(env.renderer.getEffectiveTransparencyMode()).toBe("weighted");
        expect(env.renderer._hybridFramebuffer).toBeNull();
        expect(env.geometryDraws().filter(draw => draw.object === opaque.object)).toHaveLength(1);
        for (const entry of [first, second]) {
            const tail = env.geometryDraws().filter(draw => draw.object === entry.object && [0, 1].includes(draw.transparencyPass));
            expect(tail.map(draw => draw.transparencyPass)).toEqual([0, 1]);
            expect(tail.every(draw => !/#define HYBRID/.test(draw.program.fragment))).toBe(true);
        }
        const afterOpaque = env.events.slice(env.events.findIndex(event => event.kind === "draw" && event.object === opaque.object) + 1);
        expect(afterOpaque.filter(event => event.kind === "clear" && (event.bits & env.gl.DEPTH_BUFFER_BIT) &&
            event.depth === env.renderer._depthTexture)).toHaveLength(0);
        env.renderer.setTransparencyMode("hybrid"); env.draw();
        expect(env.renderer.getEffectiveTransparencyMode()).toBe("hybrid");
    });
});
