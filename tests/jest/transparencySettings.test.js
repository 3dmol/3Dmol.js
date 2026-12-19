global.URL.createObjectURL = function () {};
const $3Dmol = require('../../build/3Dmol.js');

function viewer(config = {}) {
    const result = Object.assign(Object.create($3Dmol.GLViewer.prototype), {
        config, WIDTH: 0, HEIGHT: 0
    });
    // Exercise the actual renderer constructor and API without allocating a GL context.
    result.setupRenderer();
    return result;
}

describe('selectable transparency settings', () => {
    test('single-layer rendering remains the default', () => {
        const v = viewer();
        expect(v.getTransparencyMode()).toBe('single');
        expect(v.renderer.getTransparencyMode()).toBe('single');
        expect(v.getDepthPeelLayers()).toBe(2);
    });

    test.each(['single', 'weighted', 'hybrid', 'exact'])('constructor, setter, and setConfig select %s consistently', mode => {
        const v = viewer({ transparencyMode: mode });
        expect(v.getTransparencyMode()).toBe(mode);
        expect(v.setTransparencyMode(mode === 'single' ? 'weighted' : 'single')).toBe(v);
        v.setConfig({ transparencyMode: mode });
        expect(v.getConfig().transparencyMode).toBe(mode);
        expect(v.getTransparencyMode()).toBe(mode);
        expect(v.renderer.getTransparencyMode()).toBe(mode);
    });

    test.each(['weighted', 'hybrid', 'exact'])('%s selection survives renderer recreation and unrelated configuration replacement', mode => {
        const v = viewer();
        v.setTransparencyMode(mode);
        const first = v.renderer;
        v.setupRenderer();
        expect(v.renderer).not.toBe(first);
        expect(v.getTransparencyMode()).toBe(mode);
        v.setConfig({ backgroundColor: '#123456' });
        expect(v.getTransparencyMode()).toBe(mode);
        v.setupRenderer();
        expect(v.getTransparencyMode()).toBe(mode);
        v.setTransparencyMode('single');
        v.setupRenderer();
        expect(v.getTransparencyMode()).toBe('single');
    });

    test.each([
        ['weighted', 'single'], ['hybrid', 'weighted'], ['hybrid', 'single'], ['exact', 'weighted'], ['exact', 'single']
    ])('%s fallback to %s retains the requested mode', (requested, fallback) => {
        const v = viewer({ transparencyMode: requested });
        const effective = jest.spyOn(v.renderer, 'getEffectiveTransparencyMode').mockReturnValue(fallback);
        expect(v.getEffectiveTransparencyMode()).toBe(fallback);
        expect(effective).toHaveBeenCalled();
        expect(v.getTransparencyMode()).toBe(requested);
        expect(v.getConfig().transparencyMode).toBe(requested);
        effective.mockRestore();
    });

    test.each(['invalid', '', null, 1])('unknown mode %j rejects atomically', mode => {
        const v = viewer({ transparencyMode: 'weighted', backgroundColor: '#123456' });
        const previous = v.getConfig();
        expect(() => v.setTransparencyMode(mode)).toThrow();
        expect(v.getTransparencyMode()).toBe('weighted');
        expect(v.getConfig()).toBe(previous);
        expect(v.getConfig().transparencyMode).toBe('weighted');
        expect(() => v.setConfig({ transparencyMode: mode })).toThrow();
        expect(v.getConfig()).toBe(previous);
        expect(v.getTransparencyMode()).toBe('weighted');
    });

    test('invalid constructor mode is rejected before initializing WebGL', () => {
        expect(() => viewer({ transparencyMode: 'invalid' })).toThrow();
    });

});

describe('configurable hybrid depth layers', () => {
    test.each([1, 2, 3, 8, 17, 513])('constructor, setter, and recreation preserve %i layers', layers => {
        const v = viewer({ transparencyMode: 'hybrid', depthPeelLayers: layers });
        expect(v.getDepthPeelLayers()).toBe(layers);
        expect(v.setDepthPeelLayers(layers + 1)).toBe(v);
        expect(v.getConfig().depthPeelLayers).toBe(layers + 1);
        v.setupRenderer();
        expect(v.getDepthPeelLayers()).toBe(layers + 1);
        v.setConfig({ depthPeelLayers: layers });
        expect(v.renderer.getDepthPeelLayers()).toBe(layers);
        v.setConfig({ backgroundColor: 'white' });
        v.setupRenderer();
        expect(v.getDepthPeelLayers()).toBe(layers);
        for (const mode of ['exact', 'single', 'hybrid']) {
            v.setTransparencyMode(mode);
            expect(v.getDepthPeelLayers()).toBe(layers);
        }
    });

    test.each([0, -1, 1.5, NaN, Infinity, '8', null, true, Number.MAX_SAFE_INTEGER + 1])('invalid count %j rejects without changing configuration or mode', layers => {
        const v = viewer({ transparencyMode: 'hybrid', depthPeelLayers: 3 });
        const config = v.getConfig();
        expect(() => v.setDepthPeelLayers(layers)).toThrow();
        expect(() => v.setConfig({ transparencyMode: 'single', depthPeelLayers: layers })).toThrow();
        expect(v.getConfig()).toBe(config);
        expect(v.getDepthPeelLayers()).toBe(3);
        expect(v.getTransparencyMode()).toBe('hybrid');
        expect(() => viewer({ depthPeelLayers: layers })).toThrow();
    });
});
