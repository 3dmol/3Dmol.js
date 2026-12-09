global.URL.createObjectURL = function () {};
const $3Dmol = require("../../build/3Dmol.js");
const imposters = { supportsImposters: true, supportsAIA: false };
const group = { add() {}, remove() {} };

// the renderer's class is not exported: take it from a viewer's renderer
const Renderer = (() => {
    const viewer = Object.create($3Dmol.GLViewer.prototype);
    Object.assign(viewer, { config: {}, WIDTH: 0, HEIGHT: 0 });
    viewer.setupRenderer();
    return viewer.renderer.constructor;
})();
// C=O drawn in one style, each atom with its own opacity. As sticks, a translucent atom of a
// double bond has a joint cap as well as its half-sticks.
function carbonyl(style, opacities) {
    const m = new $3Dmol.GLModel(0);
    m.addAtoms([
        { elem: "C", x: 0, y: 0, z: 0, bonds: [1], bondOrder: [2] },
        { elem: "O", x: 1.2, y: 0, z: 0, bonds: [0], bondOrder: [2] },
    ]);
    m.addFrame(m.getInternalState().atoms);
    m.getInternalState().atoms.forEach((a, i) => m.setStyle({ index: a.index }, { [style]: { opacity: opacities[i] } }));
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
const translucent = object => meshes(object).filter(mesh => mesh.material.transparent);
// the materials the renderer draws a mesh with, by pass
function unroll(mesh) {
    const record = { object: mesh };
    Object.create(Renderer.prototype).unrollBufferMaterial(record);
    return record;
}
function expectNearSolidFirst(mesh) {
    const material = mesh.material, record = unroll(mesh), first = record.transparentDepth;
    expect(mesh.geometry.alpha).toBe(true);
    expect(record.transparent).toBe(material);
    // drawn before the translucent pass: the mesh's own shader, in colour, writing depth,
    // for the atoms at 0.9 opacity and up
    expect(first).toBeTruthy();
    expect(first).not.toBe(material);
    expect(first.shaderID).toBe(material.shaderID);
    expect(first.opacity).toBe(material.opacity);
    expect(first.depthWrite).toBe(true);
    expect(first.alphaCut).toBe(0.9);
    expect(first.alphaMax).toBe(2);
    // ... and the translucent pass draws the rest
    expect(material.alphaMax).toBe(0.9);
    expect(material.alphaCut).toBeFalsy();
}

describe("nearly solid atoms draw first", () => {
    test("per-atom-opacity spheres", () => {
        const found = translucent(carbonyl("sphere", [0.95, 0.3]));
        expect(found.map(mesh => mesh.material.shaderID)).toEqual(["sphereimposter"]);
        expectNearSolidFirst(found[0]);
    });

    test("half-sticks and their joint caps", () => {
        const found = translucent(carbonyl("stick", [0.95, 0.3]));
        expect(found.map(mesh => mesh.material.shaderID).sort()).toEqual(["sphereimposter", "stickimposter"]);
        found.forEach(expectNearSolidFirst);
    });

    test("unrolling a mesh again keeps the split", () => {
        const mesh = translucent(carbonyl("sphere", [0.95, 0.3]))[0];
        unroll(mesh);
        expectNearSolidFirst(mesh);
    });

    test("evenly translucent atoms keep the blank depth prime", () => {
        for (const style of ["sphere", "stick"]) {
            const found = translucent(carbonyl(style, [0.5, 0.5]));
            expect(found.length).toBeGreaterThan(0);
            for (const mesh of found) {
                const record = unroll(mesh);
                expect(mesh.geometry.alpha).toBeFalsy();
                expect(record.transparentDepth.opacity).toBe(0);
                expect(record.transparentDepth.alphaCut).toBeFalsy();
                expect(mesh.material.alphaMax).toBeUndefined();
            }
        }
    });

    test("opaque atoms are untouched", () => {
        for (const mesh of meshes(carbonyl("sphere", [1, 1]))) {
            const record = unroll(mesh);
            expect(record.opaque).toBe(mesh.material);
            expect(record.transparentDepth).toBeFalsy();
            expect(mesh.material.alphaMax).toBeUndefined();
        }
    });

    test("every mesh's nearly solid atoms are drawn before any mesh's translucent ones", () => {
        const records = [carbonyl("sphere", [0.95, 0.3]), carbonyl("stick", [0.95, 0.3])].flatMap(translucent).map(mesh => {
            mesh._modelViewMatrix = new $3Dmol.Matrix4();
            mesh._normalMatrix = new $3Dmol.Matrix3();
            return { object: mesh, buffer: {}, render: true };
        });
        expect(records).toHaveLength(3);   // the spheres, the half-sticks, their joint caps
        const renderer = Object.create(Renderer.prototype), draws = [];
        Object.assign(renderer, {
            setBlending() {}, setDepthTest() {}, setDepthWrite() {}, setPolygonOffset() {}, setMaterialFaces() {},
            renderBuffer(camera, lights, fog, material, buffer, object) { draws.push({ material, object }); },
        });
        records.forEach(record => renderer.unrollBufferMaterial(record));
        // the renderer's two passes over translucent meshes, in its order (see Renderer.render)
        renderer.renderObjects(records, true, "transparentDepth", null, null, null, true);
        renderer.renderObjects(records, false, "transparent", null, null, null, true);

        expect(draws).toHaveLength(6);
        draws.slice(0, 3).forEach(draw => expect(draw.material.alphaCut).toBe(0.9));
        draws.slice(3).forEach(draw => expect(draw.material).toBe(draw.object.material));
        expect(new Set(draws.slice(0, 3).map(draw => draw.object)).size).toBe(3);
    });
});
