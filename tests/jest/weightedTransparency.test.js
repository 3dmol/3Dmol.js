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
function fixture(records = [mesh()], { mode = "weighted", version = 2, float = true } = {}) {
    const viewer = Object.create($3Dmol.GLViewer.prototype);
    Object.assign(viewer, { config: { transparencyMode: mode, antialias: false, upscale: false }, WIDTH: 0, HEIGHT: 0 });
    viewer.setupRenderer();
    const renderer = viewer.renderer;
    const live = { Texture: new Set(), Framebuffer: new Set(), Buffer: new Set(), Program: new Set(), Shader: new Set() };
    const storage = new Map(), samplers = new Map(), attachments = new Map(), events = [], draws = [];
    const state = {
        framebuffer: null, texture: null, program: null, object: null,
        blend: false, depthWrite: true, depthTest: true, blendFunc: [],
        color: [0, 0, 0, 0], incomplete: false, failPrograms: 0,
        failWeightedPrograms: 0, failCompositePrograms: 0, failAllocation: "", transparencyPass: null
    };
    let constant = 100;
    const snapshot = () => ({
        framebuffer: state.framebuffer,
        color: attachments.get(state.framebuffer)?.get(gl.COLOR_ATTACHMENT0),
        depth: attachments.get(state.framebuffer)?.get(gl.DEPTH_ATTACHMENT),
        blend: state.blend, depthWrite: state.depthWrite, depthTest: state.depthTest,
        blendFunc: [...state.blendFunc], program: state.program, object: state.object,
        opacity: state.opacity,
        transparencyPass: state.program?.fragment?.includes("uniform float transparencyPass") ? state.transparencyPass : null
    });
    const methods = {
        COLOR_BUFFER_BIT: 0x4000, DEPTH_BUFFER_BIT: 0x0100, STENCIL_BUFFER_BIT: 0x0400,
        drawingBufferWidth: 100, drawingBufferHeight: 80,
        isContextLost: () => false,
        getExtension: jest.fn(name => name === "EXT_color_buffer_float" && float ? {} : null),
        bindTexture: (target, texture) => { state.texture = texture; },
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
            }
        },
        getProgramParameter: program => !program.fail,
        getProgramInfoLog: () => "controlled OIT link failure",
        getUniformLocation: (program, name) => name === "transparencyPass" &&
            program.fragment.includes("transparencyPass") ? { name } : null,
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
        drawElements: jest.fn(() => { const draw = snapshot(); draws.push(draw); events.push({ kind: "draw", ...draw }); }),
        drawArrays: jest.fn(() => { const draw = snapshot(); draws.push(draw); events.push({ kind: "draw", ...draw }); })
    };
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

function expectSingleLayerFallback(draws, objectCount = 1) {
    expect(draws).toHaveLength(objectCount * 2);
    const primes = draws.filter(draw => draw.opacity === 0);
    expect(primes).toHaveLength(objectCount);
    expect(primes.every(draw => draw.depthWrite)).toBe(true);
    expect(draws.filter(draw => draw.opacity > 0)).toHaveLength(objectCount);
    expect(draws.every(draw => draw.blend && draw.transparencyPass === null)).toBe(true);
}

let environments;

describe("weighted blended transparency resources and rendering", () => {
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

    test.each(["single", "weighted"])("%s allocates no OIT targets without visible transparent objects", mode => {
        const opaque = mesh(false), hidden = mesh();
        hidden.object.visible = false;
        const env = fixture([opaque, hidden], { mode });
        const count = env.gl.createTexture.mock.calls.length;
        env.draw();
        expect(env.renderer.getEffectiveTransparencyMode()).toBe(mode);
        expect(env.gl.createTexture).toHaveBeenCalledTimes(count);
        expect(env.renderer._oitFramebuffer).toBeNull();
        expect(env.renderer._oitCompositeProgram).toBeNull();
        expect(env.geometryDraws()).toHaveLength(1);
    });

    test.each(["weighted"])("%s restores depth state after another shared-context viewer draws floating labels", mode => {
        const opaque = mesh(false);
        const env = fixture([opaque, mesh()], { mode });
        env.draw();
        // A viewer grid shares GL state but each renderer owns its state cache.
        // The legacy viewer's final floating-label pass can disable both states.
        env.gl.disable(env.gl.DEPTH_TEST);
        env.gl.depthMask(false);
        env.draw();
        const opaqueDraw = env.geometryDraws().find(draw => draw.object === opaque.object);
        expect(opaqueDraw.depthTest).toBe(true);
        expect(opaqueDraw.depthWrite).toBe(true);
        const sceneClears = env.events.filter(event => event.kind === "clear" &&
            (event.bits & env.gl.DEPTH_BUFFER_BIT) && event.depth === env.renderer._depthTexture);
        expect(sceneClears.length).toBeGreaterThan(0);
        for (const clear of sceneClears) expect(clear.depthWrite).toBe(true);
    });

    test.each(["single"])("%s transparent scenes do not allocate weighted targets or programs", mode => {
        const env = fixture([mesh()], { mode });
        env.draw();
        expect(env.live.Texture.size).toBe(4);
        expect(env.renderer._oitFramebuffer).toBeNull();
        expect(env.renderer._oitCompositeProgram).toBeNull();
        expect(env.gl.checkFramebufferStatus).not.toHaveBeenCalled();
    });

    test("accumulation and revealage share opaque depth without clearing or writing it", () => {
        const opaque = mesh(false), transparent = mesh();
        const env = fixture([opaque, transparent]);
        env.draw();
        const { renderer: r, gl } = env;
        expect(r.getTransparencyMode()).toBe("weighted");
        expect(env.storage.get(r._oitAccumTexture)).toMatchObject({ internalFormat: gl.RGBA16F, type: gl.HALF_FLOAT });
        expect(env.storage.get(r._oitRevealTexture).type).toBe(gl.UNSIGNED_BYTE);
        const geometry = env.geometryDraws();
        expect(geometry.filter(draw => draw.object === opaque.object)).toHaveLength(1);
        const passes = geometry.filter(draw => draw.object === transparent.object);
        expect(passes).toHaveLength(2);
        expect(passes[0].color).toBe(r._oitAccumTexture);
        expect(passes[1].color).toBe(r._oitRevealTexture);
        for (const pass of passes) {
            expect(pass.depth).toBe(r._depthTexture);
            expect(pass.depthWrite).toBe(false);
            expect(pass.depthTest).toBe(true);
            expect(pass.blend).toBe(true);
        }
        expect(passes[0].blendFunc).toEqual([gl.ONE, gl.ONE, gl.ONE, gl.ONE]);
        expect(passes[1].blendFunc).toEqual([gl.ZERO, gl.ONE_MINUS_SRC_ALPHA, gl.ZERO, gl.ONE_MINUS_SRC_ALPHA]);
        const start = env.events.findIndex(event => event.kind === "draw" && event.object === opaque.object);
        const end = env.events.findIndex(event => event.kind === "draw" && event.color === r._oitRevealTexture);
        const work = env.events.slice(start + 1, end + 1);
        expect(work.filter(event => event.kind === "clear" && (event.bits & gl.DEPTH_BUFFER_BIT))).toHaveLength(0);
        const clearFor = texture => env.events.find(event => event.kind.startsWith("clear") && event.color === texture);
        expect(clearFor(r._oitAccumTexture).value).toEqual([0, 0, 0, 0]);
        expect(clearFor(r._oitRevealTexture).value).toEqual([1, 1, 1, 1]);
        const composite = env.draws.find(draw => draw.program === r._oitCompositeProgram);
        expect(composite).toBeTruthy();
        expect(composite.blend).toBe(false);
        expect(composite.depthWrite).toBe(false);
        expect(composite.depthTest).toBe(false);
        expect(env.draws[env.draws.length - 1].framebuffer).toBeNull();
        expect(env.draws[env.draws.length - 1].blend).toBe(false);
    });

    test("weighted redraws reuse textures, storage, and shared shader programs", async () => {
        const env = fixture([mesh(), mesh()]);
        env.draw();
        const allocations = env.gl.createTexture.mock.calls.length;
        const programs = env.gl.createProgram.mock.calls.length;
        const storage = env.gl.texImage2D.mock.calls.length;
        const handles = new Set(env.live.Texture);
        for (let i = 0; i < 6; i++) {
            env.draw();
            await flush();
            expect(env.geometryDraws()).toHaveLength(4);
        }
        expect(env.gl.createTexture).toHaveBeenCalledTimes(allocations);
        expect(env.gl.createProgram).toHaveBeenCalledTimes(programs);
        expect(env.gl.texImage2D).toHaveBeenCalledTimes(storage);
        expect(env.live.Texture).toEqual(handles);
        expect(env.live.Shader.size).toBe(0);
    });

    test("shared weighted shaders receive the correct pass selector for every draw", () => {
        const first = mesh(), second = mesh();
        second.object.material = first.object.material;
        const env = fixture([first, second]);
        env.draw();
        expect(env.gl.uniform1f.mock.calls.filter(([location]) => location.name === "transparencyPass")
            .map(([, value]) => value)).toEqual([0, 0, 1, 1]);
        const programs = env.geometryDraws().map(draw => draw.program);
        expect(new Set(programs).size).toBe(1);
    });

    test("per-atom alpha gets an opaque-sample pass before labels without adding draws for uniform surfaces", () => {
        const opaque = mesh(false), animated = mesh(), surface = mesh();
        animated.object.geometry.alpha = true;
        animated.object.material.opacity = 1;
        animated.object.material.depthWrite = false;
        animated.buffer.alphaArray = new Float32Array([1, 0.5, 0]);
        const env = fixture([opaque, animated, surface]);
        env.renderer.renderSprites.mockImplementation((scene, camera, inFront) =>
            env.events.push({ kind: "sprites", inFront }));
        env.draw();
        const draws = env.geometryDraws();
        expect(draws.filter(draw => draw.object === opaque.object)).toHaveLength(1);
        const alphaDraws = draws.filter(draw => draw.object === animated.object);
        expect(alphaDraws.map(draw => draw.transparencyPass)).toEqual([2, 0, 1]);
        expect(alphaDraws[0].framebuffer).toBe(env.renderer._fb);
        expect(alphaDraws[0].depth).toBe(env.renderer._depthTexture);
        expect(alphaDraws[0].depthWrite).toBe(true);
        expect(alphaDraws[0].blend).toBe(false);
        expect(alphaDraws.slice(1).every(draw => draw.depthWrite === false)).toBe(true);
        expect(draws.filter(draw => draw.object === surface.object).map(draw => draw.transparencyPass)).toEqual([0, 1]);
        const solid = env.events.findIndex(event => event.kind === "draw" && event.transparencyPass === 2);
        const labels = env.events.findIndex(event => event.kind === "sprites" && !event.inFront);
        expect(solid).toBeGreaterThan(-1);
        expect(solid).toBeLessThan(labels);
        expect(animated.object.material.depthWrite).toBe(false);
    });

    test("opaque-sample detection is cached until alpha uploads change its result", () => {
        const entry = mesh();
        entry.object.geometry.alpha = true;
        entry.object.material.opacity = 1;
        entry.buffer.__webglAlphaBuffer = {};
        const values = new Float32Array([0.3, 0.5, 0.9]);
        let reads = 0;
        entry.buffer.alphaArray = new Proxy(values, { get(target, key) {
            if (/^\d+$/.test(String(key))) reads++;
            return Reflect.get(target, key, target);
        } });
        const env = fixture([entry]);
        const passes = () => env.geometryDraws().map(draw => draw.transparencyPass);
        env.draw();
        expect(passes()).toEqual([0, 1]);
        const scanned = reads;
        expect(scanned).toBeGreaterThan(0);
        env.draw();
        expect(passes()).toEqual([0, 1]);
        expect(reads).toBe(scanned);

        values[0] = 1;
        expect(env.renderer.setAlphaBufferOnly(entry.buffer)).toBe(true);
        env.draw();
        expect(passes()).toEqual([2, 0, 1]);
        expect(reads).toBeGreaterThan(scanned);
        const rescanned = reads;
        env.draw();
        expect(reads).toBe(rescanned);

        values.fill(0);
        env.renderer.setBuffers(entry.buffer, env.gl.STATIC_DRAW);
        env.draw();
        expect(passes()).toEqual([0, 1]);
        expect(reads).toBeGreaterThan(rescanned);
        env.renderer.setTransparencyMode("single");
        const beforeSingle = reads;
        env.draw();
        expect(reads).toBe(beforeSingle);
        expect(env.renderer._weightedAlphaMax).toBeUndefined();
    });

    test("weighted scenes keep floating labels before presentation and reset sprite blend factors", () => {
        const env = fixture();
        // Exercise renderSprites' real state setup, substituting only the plugin draw.
        env.renderer.renderSprites = Object.getPrototypeOf(env.renderer).renderSprites;
        env.renderer.sprites.render = jest.fn((scene, camera, width, height, inFront) => {
            env.events.push({ kind: "sprites", inFront, blendFunc: [...env.state.blendFunc], framebuffer: env.state.framebuffer });
        });
        env.draw();
        const sprites = env.events.filter(event => event.kind === "sprites");
        expect(sprites.map(event => event.inFront)).toEqual([false, true]);
        for (const pass of sprites) {
            expect(pass.blendFunc).toEqual([env.gl.SRC_ALPHA, env.gl.ONE_MINUS_SRC_ALPHA, env.gl.ONE, env.gl.ONE_MINUS_SRC_ALPHA]);
            expect(pass.framebuffer).toBe(env.renderer._fb);
        }
        const floating = env.events.findIndex(event => event.kind === "sprites" && event.inFront);
        const presentation = env.events.findIndex(event => event.kind === "draw" && event.framebuffer === null);
        expect(floating).toBeLessThan(presentation);
        expect(env.draws[env.draws.length - 1].program).toBe(env.renderer._oitScreenProgram);
        expect(env.draws[env.draws.length - 1].blend).toBe(false);
    });

    test("transparent backgrounds are premultiplied in every mode's offscreen scene clear", () => {
        const env = fixture();
        env.renderer.setClearColorHex(0x804020, 0.5);
        env.draw();
        expect(env.renderer._premultipliedScene).toBe(true);
        const sceneClear = env.events.find(event => event.kind === "clear" &&
            (event.bits & env.gl.COLOR_BUFFER_BIT) && event.framebuffer === env.renderer._fb);
        expect(sceneClear.value).toEqual([128 / 255 * 0.5, 64 / 255 * 0.5, 32 / 255 * 0.5, 0.5]);
        expect(env.draws[env.draws.length - 1].program).toBe(env.renderer._oitScreenProgram);
        env.renderer.setTransparencyMode("single");
        env.draw();
        const singleClear = env.events.find(event => event.kind === "clear" &&
            (event.bits & env.gl.COLOR_BUFFER_BIT) && event.framebuffer === env.renderer._fb);
        expect(singleClear.value).toEqual([128 / 255 * 0.5, 64 / 255 * 0.5, 32 / 255 * 0.5, 0.5]);
        expect(env.draws[env.draws.length - 1].program).toBe(env.renderer._screenshader);
    });

    test("both scene targets preserve linear filtering across swaps for stable antialiasing", () => {
        const env = fixture();
        for (let i = 0; i < 4; i++) {
            env.draw();
            for (const texture of [env.renderer._targetTexture, env.renderer._oitCompositeTexture]) {
                expect(env.samplers.get(texture).get(env.gl.TEXTURE_MIN_FILTER)).toBe(env.gl.LINEAR);
                expect(env.samplers.get(texture).get(env.gl.TEXTURE_MAG_FILTER)).toBe(env.gl.LINEAR);
            }
            expect(env.samplers.get(env.renderer._oitAccumTexture).get(env.gl.TEXTURE_MIN_FILTER)).toBe(env.gl.NEAREST);
        }
    });

    test("resizing reallocates weighted storage once and retains resource handles", () => {
        const env = fixture();
        env.draw();
        const handles = new Set(env.live.Texture);
        env.renderer.setSize(160, 90);
        env.draw();
        const storageCount = env.gl.texImage2D.mock.calls.length;
        for (const texture of env.live.Texture) expect(env.storage.get(texture)).toMatchObject({ width: 160, height: 90 });
        env.draw();
        expect(env.gl.texImage2D).toHaveBeenCalledTimes(storageCount);
        expect(env.live.Texture).toEqual(handles);
    });

    test.each([{ version: 1, float: true }, { version: 2, float: false }])(
        "unsupported capabilities fall back to single-layer transparency (%o)", options => {
            const env = fixture([mesh()], options);
            const allocations = env.gl.createTexture.mock.calls.length;
            env.draw();
            expect(env.renderer.getTransparencyMode()).toBe("weighted");
            expect(env.renderer._effectiveTransparencyMode).toBe("single");
            expect(env.gl.createTexture).toHaveBeenCalledTimes(allocations);
            const draws = env.geometryDraws();
            expectSingleLayerFallback(draws);
        }
    );

    test.each(["incomplete framebuffer", "composite link failure"])("%s cleans up, caches fallback, and allows explicit retry", failure => {
        const env = fixture();
        if (failure === "incomplete framebuffer") env.state.incomplete = true;
        else env.state.failCompositePrograms = 1;
        env.draw();
        expect(env.renderer._effectiveTransparencyMode).toBe("single");
        expect(env.renderer._oitUnavailable).toBe(true);
        expect(env.renderer._oitFramebuffer).toBeNull();
        expect(env.renderer._oitCompositeProgram).toBeNull();
        expect(env.live.Texture.size).toBe(4);
        expectSingleLayerFallback(env.geometryDraws());
        const allocations = env.gl.createTexture.mock.calls.length;
        env.draw();
        expect(env.gl.createTexture).toHaveBeenCalledTimes(allocations);
        env.state.incomplete = false;
        env.state.failPrograms = 0;
        env.renderer.setTransparencyMode("weighted");
        env.draw();
        expect(env.renderer._effectiveTransparencyMode).toBe("weighted");
        expect(env.renderer._oitFramebuffer).toBeTruthy();
        expect(env.renderer._oitCompositeProgram).toBeTruthy();
        expect(env.geometryDraws()).toHaveLength(2);
    });

    test("capability fallback sorts per-atom alpha without adding a depth prime", () => {
        const entry = mesh();
        entry.object.geometry.alpha = true;
        entry.object.material.opacity = 1;
        entry.object.material.depthWrite = false;
        const env = fixture([entry], { float: false });
        const sort = jest.spyOn(env.renderer, "sortAlphaQuads").mockImplementation(() => {});
        env.draw();
        expect(env.renderer.getTransparencyMode()).toBe("weighted");
        expect(env.renderer.getEffectiveTransparencyMode()).toBe("single");
        expect(sort).toHaveBeenCalledTimes(1);
        expect(env.geometryDraws()).toHaveLength(1);
        expect(env.geometryDraws()[0]).toMatchObject({ blend: true, depthWrite: false, transparencyPass: null });
        expect(entry.transparentDepth).toBeNull();
    });

    test.each(["Texture", "Framebuffer"])("failed %s allocation cleans up partial resources and falls back", kind => {
        const env = fixture();
        env.state.failAllocation = kind;
        env.draw();
        expect(env.renderer.getEffectiveTransparencyMode()).toBe("single");
        expect(env.renderer._oitFramebuffer).toBeNull();
        expect(env.renderer._oitCompositeProgram).toBeNull();
        expect(env.live.Texture.size).toBe(4);
        expect(env.live.Framebuffer.size).toBe(1);
        expectSingleLayerFallback(env.geometryDraws());
    });

    test("failed weighted presentation is cached until an explicit retry without leaking resources", () => {
        const env = fixture();
        env.state.failPrograms = 1;
        env.draw();
        expect(env.renderer.getEffectiveTransparencyMode()).toBe("single");
        expect(env.renderer._oitPresentationUnavailable).toBe(true);
        expect(env.renderer._oitScreenProgram).toBeNull();
        expect(env.live.Texture.size).toBe(4);
        const attempts = env.gl.createProgram.mock.calls.length;
        env.draw();
        expect(env.gl.createProgram).toHaveBeenCalledTimes(attempts);
        expect(console.warn).toHaveBeenCalledTimes(1);
        env.renderer.setTransparencyMode("weighted");
        env.draw();
        expect(env.renderer.getEffectiveTransparencyMode()).toBe("weighted");
        expect(env.renderer._oitScreenProgram).toBeTruthy();
        expect(env.geometryDraws()).toHaveLength(2);
    });

    test("weighted geometry link failure replays all transparent objects over intact opaque depth", () => {
        const opaque = mesh(false), first = mesh(), second = mesh();
        const env = fixture([opaque, first, second]);
        env.state.failWeightedPrograms = 1;
        env.draw();
        const { renderer: r, gl } = env;
        expect(r.getTransparencyMode()).toBe("weighted");
        expect(r.getEffectiveTransparencyMode()).toBe("single");
        expect(r._oitUnavailable).toBe(true);
        expect(r._oitFramebuffer).toBeNull();
        expect(r._oitCompositeProgram).toBeNull();
        expect(r._premultipliedScene).toBe(true);
        expect(env.live.Texture.size).toBe(4);
        expect(env.live.Framebuffer.size).toBe(1);
        const geometry = env.geometryDraws();
        expect(geometry.filter(draw => draw.object === opaque.object)).toHaveLength(1);
        const replay = geometry.filter(draw => draw.object !== opaque.object && draw.transparencyPass === null);
        expectSingleLayerFallback(replay, 2);
        for (const entry of [first, second]) expect(replay.filter(draw => draw.object === entry.object)).toHaveLength(2);
        for (const draw of replay) {
            expect(draw.framebuffer).toBe(r._fb);
            expect(draw.depth).toBe(r._depthTexture);
            expect(draw.depthWrite).toBe(true);
            expect(draw.blend).toBe(true);
        }
        expect(env.draws.some(draw => draw.program.fragment.includes("uniform sampler2D sceneColor"))).toBe(false);
        const opaqueIndex = env.events.findIndex(event => event.kind === "draw" && event.object === opaque.object);
        const depthClears = env.events.slice(opaqueIndex + 1).filter(event =>
            event.kind === "clear" && (event.bits & gl.DEPTH_BUFFER_BIT) && event.depth === r._depthTexture);
        expect(depthClears).toHaveLength(0);
        expect(env.attachments.get(r._fb).get(gl.COLOR_ATTACHMENT0)).toBe(r._targetTexture);
        expect(env.draws[env.draws.length - 1].program).toBe(r._oitScreenProgram);
        r.setTransparencyMode("weighted");
        env.draw();
        expect(r.getEffectiveTransparencyMode()).toBe("weighted");
        expect(env.geometryDraws()).toHaveLength(5);
    });

    test("weighted fallback warns once per explicit request rather than every frame", () => {
        const env = fixture([mesh()], { float: false });
        expect(console.warn).not.toHaveBeenCalled();
        env.draw();
        expect(console.warn).toHaveBeenCalledTimes(1);
        expect(String(console.warn.mock.calls[0][0])).toMatch(/weighted.*single-layer/i);
        for (let i = 0; i < 5; i++) env.draw();
        expect(console.warn).toHaveBeenCalledTimes(1);
        env.renderer.setTransparencyMode("weighted");
        env.draw();
        expect(console.warn).toHaveBeenCalledTimes(2);
        env.renderer.setTransparencyMode("single");
        env.draw();
        expect(console.warn).toHaveBeenCalledTimes(2);
        env.renderer.setTransparencyMode("weighted");
        env.draw();
        expect(console.warn).toHaveBeenCalledTimes(3);
    });

    test("switching back from weighted restores legacy blending and disposes resources exactly once", async () => {
        const entry = mesh();
        const env = fixture([entry]);
        env.draw();
        env.renderer.setTransparencyMode("single");
        env.draw();
        await flush();
        expect(env.geometryDraws()).toHaveLength(2);
        expect(env.geometryDraws().every(draw => draw.blend)).toBe(true);
        expect(entry.object.material.program.fragment).not.toContain("transparencyPass");
        env.renderer.dispose();
        await flush();
        for (const handles of Object.values(env.live)) expect(handles.size).toBe(0);
        expect(() => env.renderer.dispose()).not.toThrow();
    });
});
