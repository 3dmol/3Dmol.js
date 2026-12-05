global.URL.createObjectURL = function () {};
const $3Dmol = require("../../build/3Dmol.js");
const imposters = { supportsImposters: true, supportsAIA: false };
const group = { add() {}, remove() {} };

// a chain of n single-bonded carbons, 1.5 A apart along x
function chain(n) {
    return Array.from({ length: n }, (_, i) => ({
        elem: "C", x: 1.5 * i, y: 0, z: 0,
        bonds: [i > 0 ? i - 1 : null, i < n - 1 ? i + 1 : null].filter(b => b !== null),
        bondOrder: [i > 0 ? 1 : null, i < n - 1 ? 1 : null].filter(b => b !== null),
    }));
}
function model(list, styles) {
    const m = new $3Dmol.GLModel(0);
    m.addAtoms(list);
    m.addFrame(m.getInternalState().atoms);
    m.getInternalState().atoms.forEach((a, i) => m.setStyle({ index: a.index },
        { stick: typeof styles[i] === "object" ? styles[i] : { radius: 0.2, opacity: styles[i] } }));
    return m;
}
function draw(m) {
    m.globj(group, imposters);
    return m.renderedMolObj;
}
function meshes(object) {
    const result = [];
    (function visit(node) {
        if (node.geometry) result.push(node);
        node.children.forEach(visit);
    })(object);
    return result;
}
const geometries = object => meshes(object).map(mesh => mesh.geometry);
const isStick = mesh => mesh.material.shaderID === "stickimposter";
const isSphere = mesh => mesh.material.shaderID === "sphereimposter";
// the stick twin carries per-vertex alpha; its caps are its sphereGeometry
const twinSticks = object => meshes(object).find(mesh => isStick(mesh) && mesh.geometry.alpha);
const opaqueSticks = object => meshes(object).find(mesh => isStick(mesh) && !mesh.geometry.alpha);
function alphas(geo) {
    return geo.geometryGroups.flatMap(g => Array.from(g.alphaArray.subarray(0, g.vertices)));
}
function ends(geo) {   // x of each stick quad's two ends: its vertices hold one, its normals the other
    const out = [];
    geo.geometryGroups.forEach(g => {
        for (let v = 0; v < g.vertices; v += 4) out.push([g.vertexArray[3 * v], g.normalArray[3 * v]].map(round));
    });
    return out;
}
function colors(geo) {   // one [r, g, |b|] per vertex, rounded to 1/255
    const out = [];
    geo.geometryGroups.forEach(g => {
        for (let v = 0; v < g.vertices; v++)
            out.push([0, 1, 2].map(k => Math.round(Math.abs(g.colorArray[3 * v + k]) * 255)));
    });
    return out;
}
function farEnds(geo) {   // the vertices whose blue is negative: a stick imposter's far end
    return geo.geometryGroups.flatMap(g => Array.from({ length: g.vertices }, (_, v) => g.colorArray[3 * v + 2] < 0));
}
function cutEnds(geo) {   // per stick quad, [from end cut, to end cut]: the signs of red and green
    const out = [];
    geo.geometryGroups.forEach(g => {
        for (let v = 0; v < g.vertices; v += 4) {
            const corner = k => [g.colorArray[3 * (v + k)] < 0, g.colorArray[3 * (v + k) + 1] < 0];
            const all = [0, 1, 2, 3].map(corner);
            out.push(all.every(c => c[0] === all[0][0] && c[1] === all[0][1]) ? all[0] : "corners disagree");
        }
    });
    return out;
}
function others(object) {
    return geometries(object).map(geo => geo.geometryGroups.map(g => ({
        vertices: Array.from(g.vertexArray || []), normals: Array.from(g.normalArray || []),
        colors: Array.from(g.colorArray || []), faces: Array.from(g.faceArray || [])
    })));
}
function renderer() {
    const viewer = Object.create($3Dmol.GLViewer.prototype);
    Object.assign(viewer, { config: {}, WIDTH: 0, HEIGHT: 0 });
    viewer.setupRenderer();
    return viewer.renderer;
}
const round = v => Math.round(v * 100) / 100;
const corners = rgb => [rgb, rgb, rgb, rgb];

describe("the stick twin (per-atom stick opacity)", () => {
    test("a bond between atoms of different stick opacity is split, each half going by its own atom", () => {
        const obj = draw(model(chain(2), [0.5, 1.0]));
        const twin = twinSticks(obj), opaque = opaqueSticks(obj);
        expect(alphas(twin.geometry)).toEqual([0.5, 0.5, 0.5, 0.5]);
        expect(ends(twin.geometry)).toEqual([[0, 0.75]]);      // atom 0 to the midpoint, translucent
        expect(ends(opaque.geometry)).toEqual([[0.75, 1.5]]);  // the midpoint to atom 1, still opaque
        expect(opaque.material.transparent).toBe(false);
        // the vertices carry the opacity, and back-to-front sorting replaces depth writes
        expect(twin.material.transparent).toBe(true);
        expect(twin.material.opacity).toBe(1);
        expect(twin.material.depthWrite).toBe(false);
    });

    test("a half-stick takes no cap at the bond's midpoint, and keeps it at its atom", () => {
        // [from end cut, to end cut] per quad; a cut end is open on a translucent piece, flat on an opaque one
        let obj = draw(model(chain(2), [0.5, 1.0]));
        expect(cutEnds(twinSticks(obj).geometry)).toEqual([[false, true]]);    // 0 -> midpoint: its free end keeps its cap
        expect(cutEnds(opaqueSticks(obj).geometry)).toEqual([[true, false]]);  // midpoint -> 1

        obj = draw(model(chain(2), [1.0, 0.5]));
        expect(cutEnds(opaqueSticks(obj).geometry)).toEqual([[false, true]]);
        expect(cutEnds(twinSticks(obj).geometry)).toEqual([[true, false]]);

        // a double bond's side cylinders are halves too
        const carbonyl = [
            { elem: "C", x: 0, y: 0, z: 0, bonds: [1], bondOrder: [2] },
            { elem: "O", x: 1.2, y: 0, z: 0, bonds: [0], bondOrder: [2] },
        ];
        obj = draw(model(carbonyl, [1.0, 0.5]));
        expect(cutEnds(opaqueSticks(obj).geometry)).toEqual([[false, true], [false, true]]);
        expect(cutEnds(twinSticks(obj).geometry)).toEqual([[true, false], [true, false]]);

        // at a joint every half keeps its rounded end at the atom, translucent or opaque
        obj = draw(model(chain(3), [0.5, 0.6, 0.7]));
        expect(cutEnds(twinSticks(obj).geometry)).toEqual([[false, true], [true, false], [false, true], [true, false]]);
        obj = draw(model(chain(3), [0.5, 1.0, 0.7]));
        expect(cutEnds(opaqueSticks(obj).geometry)).toEqual([[true, false], [false, true]]);

        // legacy sticks, opaque or evenly translucent, are never cut
        for (const value of [1, 0.5]) {
            obj = draw(model(chain(3), [value, value, value]));
            expect(meshes(obj).filter(isStick).flatMap(mesh => cutEnds(mesh.geometry)))
                .toEqual([[false, false], [false, false]]);
        }
    });

    test("syncAtomOpacities rewrites each half with its own atom, in place", () => {
        const m = model(chain(3), [0.5, 0.6, 0.7]);
        const obj = draw(m);
        const geo = twinSticks(obj).geometry;
        const before = others(obj);
        geometries(obj).forEach(g => { g.verticesNeedUpdate = g.normalsNeedUpdate = g.colorsNeedUpdate = g.elementsNeedUpdate = false; });

        expect(m.syncAtomOpacities(a => 0.1 * (a.index + 1))).toBe(true);
        // two bonds, two halves each: atom 0 | atom 1, atom 1 | atom 2
        expect(alphas(geo).map(round)).toEqual([0.1, 0.1, 0.1, 0.1, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.3, 0.3, 0.3, 0.3]);
        expect(others(obj)).toEqual(before);   // positions, normals, colors and faces untouched
        expect(geo.alphasNeedUpdate).toBe(true);
        expect(geometries(obj).every(g => !g.verticesNeedUpdate && !g.normalsNeedUpdate && !g.colorsNeedUpdate && !g.elementsNeedUpdate)).toBe(true);
        expect(m.renderedMolObj).toBe(obj);   // no rebuild
    });

    test("syncAtomColors recolors each half and keeps the far-end sign in blue", () => {
        const m = model(chain(2), [0.5, 0.6]);
        const obj = draw(m);
        const geo = twinSticks(obj).geometry;
        geometries(obj).forEach(g => { g.verticesNeedUpdate = g.normalsNeedUpdate = g.colorsNeedUpdate = g.elementsNeedUpdate = g.alphasNeedUpdate = false; });

        expect(m.syncAtomColors(a => (a.index === 0 ? 0xff0000 : 0x0000ff))).toBe(true);
        expect(colors(geo)).toEqual([...corners([255, 0, 0]), ...corners([0, 0, 255])]);
        // the cut ends keep their signs too, even where the new red or green is 0
        expect(cutEnds(geo)).toEqual([[false, true], [true, false]]);
        // vertices 2 and 3 of each half stay negative, even where blue is 0 (the red half)
        expect(farEnds(geo)).toEqual([false, false, true, true, false, false, true, true]);
        expect(geo.colorsOnlyNeedUpdate).toBe(true);
        expect(geometries(obj).every(g => !g.verticesNeedUpdate && !g.normalsNeedUpdate && !g.colorsNeedUpdate &&
            !g.elementsNeedUpdate && !g.alphasNeedUpdate)).toBe(true);
    });

    test.each([1, 0.5, 0.25])("uniform stick opacity (%p) keeps the legacy path: no alpha buffer, the material as before", value => {
        const m = model(chain(3), [value, value, value]);
        const obj = draw(m);
        expect(geometries(obj).some(geo => geo.alpha || geo.geometryGroups.some(g => g.alphaArray))).toBe(false);
        const sticks = meshes(obj).filter(isStick);
        expect(sticks).toHaveLength(1);
        expect(sticks[0].geometry.vertices).toBe(8);   // one quad per bond: same-colored bonds stay whole
        // the whole-model material opacity, depth writes on: the renderer's depth-prime path
        expect(sticks[0].material.transparent).toBe(value < 1);
        expect(sticks[0].material.opacity).toBe(value);
        expect(sticks[0].material.depthWrite).toBe(true);
        expect(m.syncAtomOpacities(() => 0.3)).toBe(false);
        expect(m.syncAtomColors(() => 0xff0000)).toBe(false);
    });

    test("a uniform translucent stick model builds the twin only when opted in", () => {
        const plain = model(chain(2), [0.99, 0.99]);
        expect(twinSticks(draw(plain))).toBeUndefined();
        expect(plain.syncAtomOpacities(() => 0.5)).toBe(false);

        const animated = model(chain(2), [0.99, 0.99]);
        animated.setOpacityAnimated(true);
        const geo = twinSticks(draw(animated)).geometry;
        expect(alphas(geo)).toEqual(Array(8).fill(Math.fround(0.99)));   // float32 buffer
        expect(animated.syncAtomOpacities(a => (a.index === 0 ? 0.2 : 0.8))).toBe(true);
        expect(alphas(geo).map(round)).toEqual([0.2, 0.2, 0.2, 0.2, 0.8, 0.8, 0.8, 0.8]);
    });

    test("a translucent atom's joint cap lives in the twin and fades with it", () => {
        // C=O: each atom has only the double bond, so an opaque one gets a joint cap
        const carbonyl = [
            { elem: "C", x: 0, y: 0, z: 0, bonds: [1], bondOrder: [2] },
            { elem: "O", x: 1.2, y: 0, z: 0, bonds: [0], bondOrder: [2] },
        ];
        let obj = draw(model(carbonyl, [1.0, 0.5]));
        let twin = twinSticks(obj).geometry;
        expect(alphas(twin)).toEqual(Array(8).fill(0.5));        // O's half of both side cylinders
        expect(alphas(twin.sphereGeometry)).toEqual(Array(4).fill(0.5));   // and O's cap
        const opaqueCaps = meshes(obj).filter(mesh => isSphere(mesh) && !mesh.geometry.alpha);
        expect(opaqueCaps.map(mesh => mesh.geometry.vertices)).toEqual([4]);   // C's cap

        // an unbonded translucent atom is only its cap
        const list = [...chain(2), { elem: "O", x: 10, y: 0, z: 0, bonds: [], bondOrder: [] }];
        const m = model(list, [0.5, 0.6, { showNonBonded: true, opacity: 0.5 }]);
        obj = draw(m);
        twin = twinSticks(obj).geometry;
        expect(alphas(twin.sphereGeometry)).toEqual(Array(4).fill(0.5));
        const twinCaps = meshes(obj).find(mesh => mesh.geometry === twin.sphereGeometry);
        expect(twinCaps.material.depthWrite).toBe(false);
        expect(m.syncAtomOpacities(() => 0.25)).toBe(true);
        expect(alphas(twin.sphereGeometry)).toEqual(Array(4).fill(0.25));
        expect(twin.sphereGeometry.alphasNeedUpdate).toBe(true);
    });

    test("an aromatic bond splits by atom too: each solid half and each dash goes with its own atom", () => {
        const pair = [
            { elem: "C", x: 0, y: 0, z: 0, bonds: [1], bondOrder: [4] },
            { elem: "C", x: 1.4, y: 0, z: 0, bonds: [0], bondOrder: [4] },
        ];
        // one solid color for both atoms, which on its own would leave the solid side whole
        const styles = [0.5, 1.0].map(opacity => ({ radius: 0.2, opacity, dashedBondConfig: { solidColor: "red" } }));
        const obj = draw(model(pair, styles));
        const twin = ends(twinSticks(obj).geometry), opaque = ends(opaqueSticks(obj).geometry);
        expect(twin).toContainEqual([0, 0.7]);       // the solid side, split at the midpoint
        expect(opaque).toContainEqual([0.7, 1.4]);
        // three dashes: the middle one goes with atom 0, the atom calculateDashes colors it by
        const middle = ([from, to]) => (from + to) / 2;
        expect(twin.map(middle).map(round)).toEqual([0.35, 0.34, 0.7]);
        expect(opaque.map(middle).map(round)).toEqual([1.05, 1.06]);
    });

    test("opaque joint caps still draw when every half-stick went to the twin", () => {
        const list = [...chain(2), { elem: "O", x: 10, y: 0, z: 0, bonds: [], bondOrder: [] }];
        const obj = draw(model(list, [0.5, 0.6, { showNonBonded: true }]));
        expect(meshes(obj).filter(isStick).every(mesh => mesh.geometry.alpha)).toBe(true);
        const opaqueCaps = meshes(obj).filter(mesh => isSphere(mesh) && !mesh.geometry.alpha);
        expect(opaqueCaps.map(mesh => mesh.geometry.vertices)).toEqual([4]);   // the unbonded O
    });

    test("syncAtomPositions moves the halves in both meshes", () => {
        const m = model(chain(2), [0.5, 1.0]);
        const obj = draw(m);
        m.getInternalState().atoms[1].x = 3;
        expect(m.syncAtomPositions()).toBe(true);
        expect(ends(twinSticks(obj).geometry)).toEqual([[0, 1.5]]);   // to the new midpoint
        expect(ends(opaqueSticks(obj).geometry)).toEqual([[1.5, 3]]);
    });

    test("the renderer sorts half-sticks back to front by their midpoints", () => {
        // two bonds along the view axis; with an identity view, depth is z and nearer is larger
        const list = [
            { elem: "C", x: 0, y: 0, z: -10, bonds: [1], bondOrder: [1] },
            { elem: "C", x: 0, y: 0, z: 10, bonds: [0], bondOrder: [1] },
            { elem: "C", x: 3, y: 0, z: -7, bonds: [3], bondOrder: [1] },
            { elem: "C", x: 3, y: 0, z: -1, bonds: [2], bondOrder: [1] },
        ];
        const twin = twinSticks(draw(model(list, [0.5, 0.6, 0.7, 0.8])));
        const g = twin.geometry.geometryGroups[0];
        renderer().sortAlphaQuads(g, { _modelViewMatrix: new $3Dmol.Matrix4(), material: twin.material });
        const order = Array.from({ length: g.vertices / 4 }, (_, p) => g.faceArray[6 * p] / 4);
        // The halves' midpoints sit at z -5, 5, -5.5 and -2.5. Keyed by the end each half was
        // written from (-10, 0, -7, -4), half 0 would be drawn before half 2.
        expect(order).toEqual([2, 0, 3, 1]);
    });
});
