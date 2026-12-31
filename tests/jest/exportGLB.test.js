global.URL.createObjectURL = function () {};
const $3Dmol = require("../../build/3Dmol.js");

function viewerFixture() {
    const setup = jest.spyOn($3Dmol.GLViewer.prototype, "setupRenderer").mockImplementation(function () {
        this.renderer = {
            domElement: document.createElement("canvas"),
            getAspect: () => 1, setSize() {}, setClearColorHex() {}, setViewport() {},
            supportedExtensions: () => ({ supportsImposters: true })
        };
    });
    try {
        const viewer = new $3Dmol.GLViewer(document.createElement("div"), { nomouse: true });
        viewer.show = () => {};
        return viewer;
    } finally {
        setup.mockRestore();
    }
}

// Read the GLB framing and tightly packed accessors independently of the writer.
function readGLB(buffer) {
    const header = new DataView(buffer);
    const word = offset => header.getUint32(offset, true);
    expect([word(0), word(4), word(8), word(16)]).toEqual([0x46546c67, 2, buffer.byteLength, 0x4e4f534a]);
    const json = JSON.parse(new TextDecoder().decode(new Uint8Array(buffer, 20, word(12))));
    expect(json.asset.version).toBe("2.0");
    const bin = 20 + word(12);
    if (!json.buffers) {
        expect(bin).toBe(buffer.byteLength);
        return { json };
    }
    expect(bin % 4).toBe(0);
    expect(word(bin + 4)).toBe(0x004e4942);
    expect(word(bin)).toBe(buffer.byteLength - bin - 8);
    expect(json.buffers[0].byteLength).toBe(word(bin));
    function read(index) {
        const a = json.accessors[index];
        const view = json.bufferViews[a.bufferView];
        expect(view.byteOffset % 4).toBe(0);
        const ArrayType = a.componentType === 5126 ? Float32Array : Uint16Array;
        const values = new ArrayType(buffer, bin + 8 + view.byteOffset, a.count * (a.type === "VEC3" ? 3 : 1));
        expect(values.byteLength).toBe(view.byteLength);
        return values;
    }
    return { json, read };
}

const water = "3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0";

test("visible spheres and sticks become indexed meshes without replacing live imposters", () => {
    const viewer = viewerFixture();
    const model = viewer.addModel(water, "xyz");
    model.setStyle({}, { sphere: { scale: 0.25 }, stick: { radius: 0.1 } });
    viewer.addModel(water, "xyz").hide();
    viewer.render();
    const rendered = model.renderedMolObj;
    const coords = model._coordMap;
    const { json, read } = readGLB(viewer.exportGLB());
    expect(json.meshes).toHaveLength(2);
    for (const mesh of json.meshes) {
        const p = mesh.primitives[0];
        expect(p.mode).toBe(4);
        const faces = read(p.indices);
        const positions = read(p.attributes.POSITION);
        const normals = read(p.attributes.NORMAL);
        expect(faces.length % 3).toBe(0);
        expect(faces.length).toBeGreaterThan(100);
        expect(Math.max(...faces)).toBeLessThan(positions.length / 3);
        expect(new Set(faces).size).toBe(positions.length / 3);
        expect(read(p.attributes.COLOR_0).length).toBe(positions.length);
        expect(normals.length).toBe(positions.length);
        expect(Math.hypot(...normals.slice(0, 3))).toBeCloseTo(1);
    }
    expect(model.renderedMolObj).toBe(rendered);
    expect(model._coordMap).toBe(coords);
    expect(viewer.modelGroup.children).toContain(rendered);
});

test("shape and surface meshes retain model coordinates, linear colors and opacity", () => {
    const viewer = viewerFixture();
    const shape = viewer.addCustom({
        vertexArr: [{ x: 4, y: -2, z: 1 }, { x: 5, y: -2, z: 1 }, { x: 4, y: 2, z: 1 }],
        faceArr: [0, 1, 2], color: 0xff8000, opacity: 0.5
    });
    viewer.addSphere({ center: { x: 0, y: 0, z: 0 }, radius: 1, hidden: true });
    viewer.render();
    viewer.addMesh(shape.getRenderedObject().children[0]);
    viewer.modelGroup.position.x = 100;
    viewer.render();
    const { json, read } = readGLB(viewer.exportGLB());
    expect(json.nodes).toHaveLength(2);
    for (const node of json.nodes) {
        const p = json.meshes[node.mesh].primitives[0];
        expect(Array.from(read(p.indices))).toEqual([0, 1, 2]);
        expect(json.accessors[p.attributes.POSITION]).toMatchObject({ min: [4, -2, 1], max: [5, 2, 1] });
        expect(read(p.attributes.COLOR_0)[1]).toBeCloseTo(0.21586, 4);
        expect(json.materials[p.material]).toMatchObject({
            alphaMode: "BLEND", pbrMetallicRoughness: { baseColorFactor: [1, 1, 1, 0.5] }
        });
    }
});

test("line pairs and symmetry copies use shared geometry and distinct transforms", () => {
    const viewer = viewerFixture();
    const model = viewer.addModel(water, "xyz");
    model.setStyle({}, { line: {} });
    const transform = new $3Dmol.Matrix4();
    transform.makeTranslation(10, 2, 3);
    model.setSymmetries([new $3Dmol.Matrix4(), transform]);
    viewer.render();
    const { json, read } = readGLB(viewer.exportGLB());
    expect(json.nodes.map(n => n.mesh)).toEqual([0, 0]);
    expect(json.nodes[1].matrix.slice(12)).toEqual([10, 2, 3, 1]);
    const p = json.meshes[0].primitives[0];
    expect(p.mode).toBe(1);
    expect(p.indices).toBeUndefined();
    expect(read(p.attributes.POSITION).length).toBe(24);
});

test("empty viewer exports a JSON-only scene", () => {
    expect(readGLB(viewerFixture().exportGLB()).json.scenes).toEqual([{}]);
});
