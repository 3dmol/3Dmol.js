global.URL.createObjectURL = function () {};
const $3Dmol = require("../../build/3Dmol.js");
const imposters = { supportsImposters: true, supportsAIA: false };
const group = { add() {}, remove() {} };

function atoms(n) {
    return Array.from({ length: n }, (_, i) => ({ elem: "C", x: 3 * i, y: 0, z: 0, bonds: [], bondOrder: [] }));
}
function model(list, opacities) {
    const m = new $3Dmol.GLModel(0);
    m.addAtoms(list);
    m.addFrame(m.getInternalState().atoms);
    const atomsIn = m.getInternalState().atoms;
    atomsIn.forEach((a, i) => m.setStyle({ index: a.index }, { sphere: { radius: 1, opacity: opacities[i] } }));
    return m;
}
function draw(m) {
    m.globj(group, imposters);
    return m.renderedMolObj;
}
function geometries(object) {
    const result = [];
    (function visit(node) {
        if (node.geometry) result.push(node.geometry);
        node.children.forEach(visit);
    })(object);
    return result;
}
function alphaGeometry(object) {
    return geometries(object).find(g => g.alpha);
}
function alphas(geo) {
    return geo.geometryGroups.flatMap(g => Array.from(g.alphaArray.subarray(0, g.vertices)));
}
function others(object) {
    return geometries(object).map(geo => geo.geometryGroups.map(g => ({
        vertices: Array.from(g.vertexArray || []), normals: Array.from(g.normalArray || []),
        colors: Array.from(g.colorArray || []), faces: Array.from(g.faceArray || [])
    })));
}

describe("syncAtomOpacities", () => {
    test("rewrites only the per-vertex alpha of translucent spheres", () => {
        const m = model(atoms(3), [0.5, 1.0, 0.25]);
        const obj = draw(m);
        const geo = alphaGeometry(obj);
        expect(geo).toBeDefined();
        expect(alphas(geo)).toEqual([0.5, 0.5, 0.5, 0.5, 0.25, 0.25, 0.25, 0.25]);
        const before = others(obj);
        geometries(obj).forEach(g => { g.verticesNeedUpdate = g.normalsNeedUpdate = g.colorsNeedUpdate = g.elementsNeedUpdate = false; });

        const seen = [];
        expect(m.syncAtomOpacities(a => { seen.push(a.index); return 0.1 * (a.index + 1); })).toBe(true);
        // the opaque atom (index 1) lives in the opaque mesh and is never asked about
        expect(seen).toEqual([0, 2]);
        expect(alphas(geo).map(v => Math.round(v * 100) / 100)).toEqual([0.1, 0.1, 0.1, 0.1, 0.3, 0.3, 0.3, 0.3]);
        expect(others(obj)).toEqual(before);
        expect(geo.alphasNeedUpdate).toBe(true);
        expect(geometries(obj).every(g => !g.verticesNeedUpdate && !g.normalsNeedUpdate && !g.colorsNeedUpdate && !g.elementsNeedUpdate)).toBe(true);
        expect(m.renderedMolObj).toBe(obj);   // no rebuild
    });

    test("clamps to [0, 1] and sends NaN to 0", () => {
        const m = model(atoms(3), [0.5, 0.6, 0.7]);
        const geo = alphaGeometry(draw(m));
        const values = [1.7, -0.3, NaN];
        expect(m.syncAtomOpacities(a => values[a.index])).toBe(true);
        expect(alphas(geo)).toEqual([1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0]);
    });

    test("a uniform translucent model keeps the legacy material path unless opted in", () => {
        const plain = model(atoms(2), [0.99, 0.99]);
        expect(alphaGeometry(draw(plain))).toBeUndefined();
        expect(plain.syncAtomOpacities(() => 0.5)).toBe(false);

        const animated = model(atoms(2), [0.99, 0.99]);
        animated.setOpacityAnimated(true);
        const geo = alphaGeometry(draw(animated));
        expect(geo).toBeDefined();
        expect(alphas(geo)).toEqual(Array(8).fill(Math.fround(0.99)));   // float32 buffer
        expect(animated.syncAtomOpacities(a => (a.index === 0 ? 0.2 : 0.8))).toBe(true);
        expect(alphas(geo).map(v => Math.round(v * 100) / 100)).toEqual([0.2, 0.2, 0.2, 0.2, 0.8, 0.8, 0.8, 0.8]);
    });

    test("setOpacityAnimated forces a rebuild only when the setting changes", () => {
        const m = model(atoms(2), [0.99, 0.99]);
        draw(m);
        m.setOpacityAnimated(false);                 // unchanged: geometry kept
        expect(m.molObj).not.toBeNull();
        m.setOpacityAnimated(true);                  // changed: next render rebuilds
        expect(m.molObj).toBeNull();
    });

    test("refuses before the first render and after the atom list changes", () => {
        const m = model(atoms(2), [0.5, 0.6]);
        expect(m.syncAtomOpacities(() => 0.3)).toBe(false);
        draw(m);
        m.addAtoms(atoms(1));
        expect(m.syncAtomOpacities(() => 0.3)).toBe(false);
    });

    test("an all-opaque model has nothing to update", () => {
        const m = model(atoms(2), [1, 1]);
        draw(m);
        expect(m.syncAtomOpacities(() => 0.5)).toBe(false);
    });
});
