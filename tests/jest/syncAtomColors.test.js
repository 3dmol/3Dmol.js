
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
function colors(geo) {   // one [r, g, b] per vertex, rounded to 1/255
    const out = [];
    geo.geometryGroups.forEach(g => {
        for (let v = 0; v < g.vertices; v++)
            out.push([0, 1, 2].map(k => Math.round(g.colorArray[3 * v + k] * 255)));
    });
    return out;
}
function others(object) {
    return geometries(object).map(geo => geo.geometryGroups.map(g => ({
        vertices: Array.from(g.vertexArray || []), normals: Array.from(g.normalArray || []),
        alphas: Array.from(g.alphaArray || []), faces: Array.from(g.faceArray || [])
    })));
}
const corners = rgb => [rgb, rgb, rgb, rgb];

describe("syncAtomColors", () => {
    test("rewrites only the per-vertex color of translucent spheres", () => {
        const m = model(atoms(3), [0.5, 1.0, 0.25]);
        const obj = draw(m);
        const geo = alphaGeometry(obj);
        expect(geo).toBeDefined();
        const before = others(obj);
        geometries(obj).forEach(g => { g.verticesNeedUpdate = g.normalsNeedUpdate = g.colorsNeedUpdate = g.elementsNeedUpdate = g.alphasNeedUpdate = false; });

        const seen = [];
        expect(m.syncAtomColors(a => { seen.push(a.index); return a.index === 0 ? 0xff0000 : 0x00ff80; })).toBe(true);
        // the opaque atom (index 1) lives in the opaque mesh and is never asked about
        expect(seen).toEqual([0, 2]);
        expect(colors(geo)).toEqual([...corners([255, 0, 0]), ...corners([0, 255, 128])]);
        expect(others(obj)).toEqual(before);   // positions, normals, alphas and faces untouched
        expect(geo.colorsOnlyNeedUpdate).toBe(true);
        // the color-only flag, not colorsNeedUpdate: the renderer respecifies the color buffer alone
        expect(geometries(obj).every(g => !g.verticesNeedUpdate && !g.normalsNeedUpdate && !g.colorsNeedUpdate &&
            !g.elementsNeedUpdate && !g.alphasNeedUpdate)).toBe(true);
        expect(m.renderedMolObj).toBe(obj);   // no rebuild
    });

    test("null or undefined leaves an atom as it is", () => {
        const m = model(atoms(2), [0.5, 0.6]);
        const geo = alphaGeometry(draw(m));
        const start = colors(geo);
        expect(m.syncAtomColors(a => (a.index === 0 ? null : 0x0000ff))).toBe(true);
        expect(colors(geo)).toEqual([...start.slice(0, 4), ...corners([0, 0, 255])]);
        expect(m.syncAtomColors(() => undefined)).toBe(false);   // nothing written, nothing marked
    });

    test("works alongside syncAtomOpacities on the same mesh", () => {
        const m = model(atoms(2), [0.5, 0.6]);
        const geo = alphaGeometry(draw(m));
        expect(m.syncAtomOpacities(() => 0.2)).toBe(true);
        expect(m.syncAtomColors(() => 0x123456)).toBe(true);
        expect(geo.alphasNeedUpdate && geo.colorsOnlyNeedUpdate).toBe(true);
        expect(colors(geo)).toEqual([...corners([0x12, 0x34, 0x56]), ...corners([0x12, 0x34, 0x56])]);
    });

    test("refuses before the first render and after the atom list changes", () => {
        const m = model(atoms(2), [0.5, 0.6]);
        expect(m.syncAtomColors(() => 0xff0000)).toBe(false);
        draw(m);
        m.addAtoms(atoms(1));
        expect(m.syncAtomColors(() => 0xff0000)).toBe(false);
    });

    test("an all-opaque model has nothing to update", () => {
        const m = model(atoms(2), [1, 1]);
        draw(m);
        expect(m.syncAtomColors(() => 0xff0000)).toBe(false);
    });
});
