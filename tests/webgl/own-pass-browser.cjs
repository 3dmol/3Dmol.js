// Run after building: node tests/webgl/own-pass-browser.cjs [bundle]
// Own passes may change GL state without changing the following 3Dmol draws.
const assert = require('node:assert/strict');
const path = require('node:path');
const puppeteer = require('puppeteer');
const bundle = path.resolve(process.argv[2] || path.join(__dirname, '../../build/3Dmol.js'));
const cases = [
    ...['single', 'weighted', 'hybrid', 'exact'].map(mode => ['shared', mode]),
    ['grid', 'single'], ['grid', 'weighted'], ['webgl1', 'single']
];
const mutations = ['scissor', 'pipeline', 'attributes', 'vao', 'framebuffer', 'textures', 'throw'];

(async () => {
    const browser = await puppeteer.launch({ headless: true, args: ['--no-sandbox', '--enable-unsafe-swiftshader'] });
    const failures = [];
    try {
        for (const [backend, mode] of cases) for (const mutation of mutations) {
            const page = await browser.newPage(), errors = [];
            page.on('pageerror', error => errors.push(error.message));
            page.on('console', message => {
                if (message.text().includes('own-pass test failure')) return;
                if (message.type() === 'error' || /WebGL: INVALID_/.test(message.text())) errors.push(message.text());
            });
            await page.setViewport({ width: 480, height: 240, deviceScaleFactor: 1 });
            await page.setContent('<style>body{margin:0;display:flex}.viewer{width:240px;height:240px;position:relative}</style>');
            if (backend === 'webgl1') await page.evaluate(() => {
                window.OffscreenCanvas = undefined;
                const getContext = HTMLCanvasElement.prototype.getContext;
                HTMLCanvasElement.prototype.getContext = function (type, options) {
                    return type === 'webgl2' ? null : getContext.call(this, type, options);
                };
            });
            await page.addScriptTag({ path: bundle });
            const result = await page.evaluate(({ backend, mode, mutation }) => {
                const failures = [], resources = [], grid = backend !== 'shared';
                const host = () => {
                    const div = document.createElement('div'); div.className = 'viewer';
                    document.body.append(div); return div;
                };
                const config = { backgroundColor: 'white', antialias: false, disableFog: true, transparencyMode: mode };
                if (backend === 'shared' && mode !== 'single') {
                    config.backgroundColor = '#ddaa66'; config.backgroundAlpha = 0.35;
                }
                const firstHost = host();
                if (grid) firstHost.style.width = '480px';
                const viewers = grid ? $3Dmol.createViewerGrid(firstHost, { rows: 1, cols: 2 }, config)[0]
                    : [$3Dmol.createViewer(firstHost, config), $3Dmol.createViewer(host(), config)];
                const [viewer, peer] = viewers, gl = viewer.getRenderer().getContext();
                const shared = gl === peer.getRenderer().getContext();
                const gl2 = gl instanceof WebGL2RenderingContext;
                const vao = gl2 ? {
                    create: () => gl.createVertexArray(), bind: value => gl.bindVertexArray(value),
                    remove: value => gl.deleteVertexArray(value)
                } : (() => {
                    const extension = gl.getExtension('OES_vertex_array_object');
                    return extension && { create: () => extension.createVertexArrayOES(),
                        bind: value => extension.bindVertexArrayOES(value), remove: value => extension.deleteVertexArrayOES(value) };
                })();
                function check(stage) {
                    const error = gl.getError();
                    if (error) failures.push(`${stage}: WebGL error ${error}`);
                }
                function capture(v, cell) {
                    const source = v.getCanvas(), canvas = document.createElement('canvas');
                    canvas.width = source.width; canvas.height = source.height;
                    const context = canvas.getContext('2d'); context.drawImage(source, 0, 0);
                    const width = grid ? canvas.width / 2 : canvas.width;
                    return context.getImageData(grid ? cell * width : 0, 0, width, canvas.height).data;
                }
                function compare(expected, actual, stage) {
                    let changed = 0;
                    for (let i = 0; i < expected.length; i++) if (Math.abs(expected[i] - actual[i]) > 2) changed++;
                    if (changed > 8) failures.push(`${stage}: ${changed} channels changed`);
                }
                viewer.addSphere({ center: { x: -0.7, y: 0, z: 0 }, radius: 2, color: 'red' });
                viewer.addSphere({ center: { x: 1, y: 0, z: 1 }, radius: 1.5, color: 'blue', opacity: 0.5 });
                const label = viewer.addLabel('own pass', { useScreen: true, position: { x: 10, y: 10, z: 0 },
                    fontColor: 'black', showBackground: false });
                viewer.zoomTo();
                peer.addSphere({ center: { x: 0, y: 0, z: 0 }, radius: 2, color: 'green' });
                peer.zoomTo(); peer.render();
                const peerReference = capture(peer, 1);
                viewer.render(); check('reference');
                const reference = capture(viewer, 0);
                let visible = 0;
                for (let i = 0; i < reference.length; i += 4) {
                    if (reference[i + 3] > 240 && Math.min(reference[i], reference[i + 1], reference[i + 2]) < 128) visible++;
                }
                if (visible < 1000) failures.push('reference scene did not render');
                let callbackCount = 0, followingCount = 0, expectedPassState;
                const buffer = () => {
                    const value = gl.createBuffer(); resources.push(() => gl.deleteBuffer(value)); return value;
                };
                let customVAO, customFramebuffer, sampler, unpackBuffer, packBuffer;
                const remove = viewer.addOwnPass(info => {
                    callbackCount++;
                    expectedPassState = { framebuffer: info.framebuffer, viewport: Array.from(info.viewport),
                        scissor: Array.from(gl.getParameter(gl.SCISSOR_BOX)), scissorEnabled: gl.isEnabled(gl.SCISSOR_TEST) };
                    if (mutation === 'scissor' || mutation === 'throw') {
                        gl.enable(gl.SCISSOR_TEST); gl.scissor(0, 0, 0, 0); gl.viewport(0, 0, 1, 1);
                        info.viewport.fill(0);
                        if (mutation === 'throw') throw new Error('own-pass test failure');
                    } else if (mutation === 'pipeline') {
                        if (gl2) gl.enable(gl.RASTERIZER_DISCARD);
                        gl.enable(gl.STENCIL_TEST); gl.stencilFunc(gl.NEVER, 1, 0xff);
                        gl.depthRange(1, 1); gl.depthMask(false); gl.disable(gl.DEPTH_TEST);
                        gl.enable(gl.POLYGON_OFFSET_FILL); gl.polygonOffset(1000000, 1000000);
                        gl.colorMask(false, false, false, false);
                        gl.blendEquation(gl.FUNC_REVERSE_SUBTRACT); gl.blendFunc(gl.ZERO, gl.ZERO);
                    } else if (mutation === 'attributes') {
                        if (vao) vao.bind(null);
                        const value = gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER, value);
                        gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(24), gl.STATIC_DRAW);
                        gl.enableVertexAttribArray(7); gl.vertexAttribPointer(7, 3, gl.FLOAT, false, 0, 0);
                        if (gl2) gl.vertexAttribDivisor(7, 2);
                        else gl.getExtension('ANGLE_instanced_arrays')?.vertexAttribDivisorANGLE(7, 2);
                        gl.deleteBuffer(value);
                    } else if (mutation === 'vao' && vao) {
                        if (!customVAO) { customVAO = vao.create(); resources.push(() => vao.remove(customVAO)); }
                        vao.bind(customVAO);
                    } else if (mutation === 'framebuffer') {
                        const extension = !gl2 && gl.getExtension('WEBGL_draw_buffers');
                        const drawBuffers = gl2 ? values => gl.drawBuffers(values)
                            : extension ? values => extension.drawBuffersWEBGL(values) : undefined;
                        drawBuffers?.([gl.NONE]);
                        if (gl2) gl.readBuffer(gl.NONE);
                        gl.bindFramebuffer(gl.FRAMEBUFFER, null);
                        drawBuffers?.([gl.NONE]);
                        if (gl2) gl.readBuffer(gl.NONE);
                        if (!customFramebuffer) {
                            customFramebuffer = gl.createFramebuffer(); resources.push(() => gl.deleteFramebuffer(customFramebuffer));
                        }
                        gl.bindFramebuffer(gl.FRAMEBUFFER, customFramebuffer);
                    } else if (mutation === 'textures') {
                        gl.activeTexture(gl.TEXTURE3);
                        gl.pixelStorei(gl.UNPACK_ALIGNMENT, 8); gl.pixelStorei(gl.PACK_ALIGNMENT, 8);
                        gl.pixelStorei(gl.UNPACK_FLIP_Y_WEBGL, true);
                        gl.pixelStorei(gl.UNPACK_PREMULTIPLY_ALPHA_WEBGL, true);
                        if (gl2) {
                            if (!sampler) { sampler = gl.createSampler(); resources.push(() => gl.deleteSampler(sampler)); }
                            gl.samplerParameteri(sampler, gl.TEXTURE_MIN_FILTER, gl.NEAREST_MIPMAP_LINEAR);
                            gl.bindSampler(0, sampler);
                            if (!unpackBuffer) unpackBuffer = buffer();
                            gl.bindBuffer(gl.PIXEL_UNPACK_BUFFER, unpackBuffer);
                            gl.bufferData(gl.PIXEL_UNPACK_BUFFER, 256, gl.STATIC_DRAW);
                            gl.pixelStorei(gl.UNPACK_ROW_LENGTH, 1); gl.pixelStorei(gl.UNPACK_SKIP_PIXELS, 1);
                            gl.pixelStorei(gl.UNPACK_SKIP_ROWS, 1); gl.pixelStorei(gl.UNPACK_IMAGE_HEIGHT, 1);
                            gl.pixelStorei(gl.UNPACK_SKIP_IMAGES, 1);
                            if (!packBuffer) packBuffer = buffer();
                            gl.bindBuffer(gl.PIXEL_PACK_BUFFER, packBuffer);
                            gl.bufferData(gl.PIXEL_PACK_BUFFER, 256, gl.STATIC_DRAW);
                            gl.pixelStorei(gl.PACK_ROW_LENGTH, 1); gl.pixelStorei(gl.PACK_SKIP_PIXELS, 1);
                            gl.pixelStorei(gl.PACK_SKIP_ROWS, 1);
                        }
                    }
                });
                const removeFollowing = viewer.addOwnPass(info => {
                    followingCount++;
                    const same = (a, b) => Array.from(a).join(',') === b.join(',');
                    if (gl.getParameter(gl.FRAMEBUFFER_BINDING) !== expectedPassState.framebuffer
                        || info.framebuffer !== expectedPassState.framebuffer
                        || !same(gl.getParameter(gl.VIEWPORT), expectedPassState.viewport)
                        || !same(info.viewport, expectedPassState.viewport)
                        || !same(gl.getParameter(gl.SCISSOR_BOX), expectedPassState.scissor)
                        || gl.isEnabled(gl.SCISSOR_TEST) !== expectedPassState.scissorEnabled) {
                        failures.push('following pass did not receive the restored framebuffer/viewport/scissor');
                    }
                });
                for (let i = 0; i < 2; i++) {
                    // Re-upload a real label after the callback, exercising pixel-unpack state.
                    label.sprite.material.map.needsUpdate = true;
                    viewer.render(); check(`render ${i}`); compare(reference, capture(viewer, 0), `render ${i}`);
                    peer.render(); check(`peer ${i}`); compare(peerReference, capture(peer, 1), `peer ${i}`);
                }
                if (callbackCount !== 2 || followingCount !== 2) failures.push(`callback counts: ${callbackCount}, ${followingCount}`);
                remove(); removeFollowing();
                viewer.render(); check('after removal'); compare(reference, capture(viewer, 0), 'after removal');
                for (const dispose of resources) dispose();
                for (const v of [...viewers]) v.destroy();
                check('dispose');
                return { failures, shared, gl2 };
            }, { backend, mode, mutation });
            failures.push(...result.failures.map(failure => `${backend}/${mode}/${mutation}: ${failure}`));
            failures.push(...errors.map(error => `${backend}/${mode}/${mutation}: ${error}`));
            assert.equal(result.gl2, backend !== 'webgl1');
            assert.equal(result.shared, true, `${backend}: viewers must share a context`);
            await page.close();
        }
        // An opaque custom draw must meet existing depth and be covered by
        // translucent objects rendered later, in every transparency mode.
        for (const mode of ['single', 'weighted', 'hybrid', 'exact']) {
            const page = await browser.newPage();
            await page.setContent('<div id="viewer" style="width:300px;height:240px;position:relative"></div>');
            await page.addScriptTag({ path: bundle });
            const result = await page.evaluate(mode => {
                const viewer = $3Dmol.createViewer('viewer', { backgroundColor: 'white', antialias: false,
                    disableFog: true, transparencyMode: mode });
                viewer.setProjection('orthographic');
                const quad = (left, right, color, opacity) => viewer.addCustom({
                    vertexArr: [{ x: left, y: -3, z: 2 }, { x: right, y: -3, z: 2 },
                        { x: right, y: 3, z: 2 }, { x: left, y: 3, z: 2 }],
                    normalArr: Array.from({ length: 4 }, () => ({ x: 0, y: 0, z: 1 })),
                    faceArr: [0, 1, 2, 0, 2, 3], color, opacity
                });
                quad(-4, 0, 'green', 1); quad(0, 4, 'blue', 0.5); viewer.zoomTo();
                const gl = viewer.getRenderer().getContext(), program = gl.createProgram();
                const shaders = [
                    [gl.VERTEX_SHADER, '#version 300 es\nin vec3 position; uniform mat4 view, projection; void main(){gl_Position=projection*view*vec4(position,1.0);}'],
                    [gl.FRAGMENT_SHADER, '#version 300 es\nprecision highp float; out vec4 pixel; void main(){pixel=vec4(1.0,0.5,0.0,1.0);}']
                ].map(([type, source]) => {
                    const shader = gl.createShader(type); gl.shaderSource(shader, source); gl.compileShader(shader);
                    if (!gl.getShaderParameter(shader, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(shader));
                    gl.attachShader(program, shader); return shader;
                });
                gl.linkProgram(program);
                if (!gl.getProgramParameter(program, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(program));
                const vao = gl.createVertexArray(), buffer = gl.createBuffer();
                gl.bindVertexArray(vao); gl.bindBuffer(gl.ARRAY_BUFFER, buffer);
                gl.bufferData(gl.ARRAY_BUFFER, new Float32Array([-4,-3,0, 4,-3,0, 4,3,0, -4,-3,0, 4,3,0, -4,3,0]), gl.STATIC_DRAW);
                const position = gl.getAttribLocation(program, 'position');
                gl.enableVertexAttribArray(position); gl.vertexAttribPointer(position, 3, gl.FLOAT, false, 0, 0);
                gl.bindVertexArray(null);
                const view = gl.getUniformLocation(program, 'view'), projection = gl.getUniformLocation(program, 'projection');
                let calls = 0;
                const remove = viewer.addOwnPass(info => {
                    calls++; gl.useProgram(program); gl.bindVertexArray(vao);
                    gl.uniformMatrix4fv(view, false, info.view); gl.uniformMatrix4fv(projection, false, info.projection);
                    gl.enable(gl.DEPTH_TEST); gl.depthFunc(gl.LEQUAL); gl.depthMask(true);
                    gl.disable(gl.BLEND); gl.disable(gl.CULL_FACE); gl.drawArrays(gl.TRIANGLES, 0, 6);
                });
                viewer.render();
                const canvas = document.createElement('canvas'), source = viewer.getCanvas();
                canvas.width = source.width; canvas.height = source.height;
                const context = canvas.getContext('2d'); context.drawImage(source, 0, 0);
                const sample = x => {
                    const point = viewer.modelToScreen({ x, y: 0, z: 2 });
                    return Array.from(context.getImageData(Math.floor(point.x), Math.floor(point.y), 1, 1).data);
                };
                const result = { left: sample(-2), right: sample(2), calls, error: gl.getError() };
                remove(); gl.deleteVertexArray(vao); gl.deleteBuffer(buffer);
                gl.deleteProgram(program); shaders.forEach(shader => gl.deleteShader(shader)); viewer.destroy();
                return result;
            }, mode);
            assert.equal(result.calls, 1, `${mode}: call the drawing pass once per frame`);
            assert.equal(result.error, 0, `${mode}: custom draw WebGL error`);
            assert.ok(result.left[1] > result.left[0] + 50 && result.left[1] > result.left[2] + 50,
                `${mode}: opaque green geometry must occlude the custom draw: ${result.left}`);
            assert.ok(result.right[0] > 40 && result.right[2] > 40 && result.right[3] > 240,
                `${mode}: translucent blue geometry must blend over the orange custom draw: ${result.right}`);
            await page.close();
        }
        assert.deepEqual(failures, [], 'Own passes must preserve rendering state, pixels, and subsequent callbacks');
        console.log(`Own-pass browser regression passed (${path.basename(bundle)}): ${cases.length * mutations.length} state/lifecycle cases, four custom-depth cases, shared viewers, grids and WebGL1.`);
    } finally { await browser.close(); }
})().catch(error => { console.error(error); process.exitCode = 1; });
