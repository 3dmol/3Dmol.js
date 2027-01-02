/** @jest-environment node */
const path = require('path');
const ts = require('typescript');

test('custom passes require narrowing before using WebGL2-only methods', () => {
    const filename = path.join(__dirname, 'own-pass-types-consumer.ts');
    const source = `
        import type { GLViewer } from '../../build/types/GLViewer';
        declare const viewer: GLViewer;
        const remove: () => void = viewer.addOwnPass(({ gl, framebuffer, viewport, view, projection }) => {
            gl.bindFramebuffer(gl.FRAMEBUFFER, framebuffer);
            gl.viewport(viewport[0], viewport[1], viewport[2], viewport[3]);
            const matrices: Float32Array[] = [view, projection];
            // @ts-expect-error passes may receive a WebGL1 context
            gl.createVertexArray();
            if (gl instanceof WebGL2RenderingContext) gl.createVertexArray();
        });
        remove();
    `;
    const options = {
        noEmit: true, strict: true, skipLibCheck: true,
        target: ts.ScriptTarget.ES2015, module: ts.ModuleKind.ESNext,
        moduleResolution: ts.ModuleResolutionKind.Node10,
        baseUrl: path.resolve(__dirname, '../../build/types'), types: []
    };
    const host = ts.createCompilerHost(options), readFile = host.readFile;
    host.readFile = file => file === filename ? source : readFile(file);
    const program = ts.createProgram([filename], options, host);
    expect(ts.formatDiagnostics(ts.getPreEmitDiagnostics(program), host)).toBe('');
});
