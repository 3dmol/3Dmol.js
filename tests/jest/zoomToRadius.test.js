global.URL.createObjectURL = function () {};
const $3Dmol = require("../../build/3Dmol.js");

let containers;

function makeViewer(config = {}) {
    const setup = jest.spyOn($3Dmol.GLViewer.prototype, "setupRenderer").mockImplementation(function () {
        this.renderer = {
            domElement: document.createElement("canvas"),
            getAspect: () => 1,
            setSize() {},
            setClearColorHex() {},
            setViewport() {},
            supportedExtensions: () => ({})
        };
    });
    const container = document.createElement("div");
    document.body.appendChild(container);
    containers.push(container);
    let viewer;
    try {
        viewer = new $3Dmol.GLViewer(container, { nomouse: true, ...config });
    } finally {
        setup.mockRestore();
    }
    viewer.WIDTH = viewer.HEIGHT = 400;
    viewer.camera.updateMatrixWorld(true);
    viewer.show = jest.fn();
    viewer.render = jest.fn();
    return viewer;
}

function addAtoms(viewer, atoms, style) {
    const model = viewer.addModel();
    model.addAtoms(atoms.map((atom, index) => ({ elem: "C", x: 0, y: 0, z: 0, bonds: [], ...atom, index })));
    if (style) model.setStyle({}, style);
    return model;
}

const halfFovTan = viewer => Math.tan(Math.PI / 180 * viewer.camera.fov / 2);

// zoomTo places the camera so the enclosing radius exactly fills half the vertical field of view.
function zoomedRadius(viewer, sel) {
    viewer.zoomTo(sel);
    return viewer.getPerceivedDistance() * halfFovTan(viewer);
}

beforeEach(() => {
    containers = [];
});

afterEach(() => {
    for (const container of containers) container.remove();
    jest.restoreAllMocks();
});

describe("GLModel.getAtomRadius", () => {
    test("reports the largest visible style radius and ignores hidden, click-only, cartoon, line, or unstyled atoms", () => {
        const model = new $3Dmol.GLModel(0);
        model.addAtoms([{ elem: "C", x: 0, y: 0, z: 0, bonds: [] }]);
        const atom = model.selectedAtoms({})[0];

        expect(model.getAtomRadius(atom)).toBeCloseTo(0);
        expect(model.getAtomRadius(null)).toBeCloseTo(0);

        model.setStyle({}, {});
        expect(model.getAtomRadius(atom)).toBeCloseTo(0);

        model.setStyle({}, { sphere: {} });
        expect(model.getAtomRadius(atom)).toBeCloseTo(1.7);

        model.setStyle({}, { sphere: { scale: 2 } });
        expect(model.getAtomRadius(atom)).toBeCloseTo(3.4);

        model.setStyle({}, { sphere: { radius: 0 } });
        expect(model.getAtomRadius(atom)).toBeCloseTo(0);

        model.setStyle({}, { stick: {} });
        expect(model.getAtomRadius(atom)).toBeCloseTo(0.25);

        model.setStyle({}, { stick: { radius: 0.6 } });
        expect(model.getAtomRadius(atom)).toBeCloseTo(0.6);

        model.setStyle({}, { stick: { radius: 0 } });
        expect(model.getAtomRadius(atom)).toBeCloseTo(0.25);

        model.setStyle({}, { cross: {} });
        expect(model.getAtomRadius(atom)).toBeCloseTo(1.7);

        model.setStyle({}, { cross: { radius: 1.2 } });
        expect(model.getAtomRadius(atom)).toBeCloseTo(1.2);

        model.setStyle({}, { cross: { scale: 2 } });
        expect(model.getAtomRadius(atom)).toBeCloseTo(3.4);

        model.setStyle({}, { sphere: { radius: 4 }, stick: { radius: 1 } });
        expect(model.getAtomRadius(atom)).toBeCloseTo(4);

        model.setStyle({}, { sphere: { radius: 4, hidden: true }, line: {} });
        expect(model.getAtomRadius(atom)).toBeCloseTo(0);

        model.setStyle({}, { cartoon: {}, clicksphere: { radius: 5 } });
        expect(model.getAtomRadius(atom)).toBeCloseTo(0);
    });

    test("ignores negative and non-finite radii", () => {
        const model = new $3Dmol.GLModel(0);
        model.addAtoms([{ elem: "C", x: 0, y: 0, z: 0, bonds: [] }]);
        const atom = model.selectedAtoms({})[0];

        model.setStyle({}, { sphere: { radius: -3 } });
        expect(model.getAtomRadius(atom)).toBe(0);

        model.setStyle({}, { sphere: { radius: NaN } });
        expect(model.getAtomRadius(atom)).toBe(0);

        model.setStyle({}, { sphere: { radius: Infinity } });
        expect(model.getAtomRadius(atom)).toBe(0);

        model.setStyle({}, { sphere: { scale: NaN } });
        expect(model.getAtomRadius(atom)).toBe(0);

        model.setStyle({}, { stick: { radius: -1 } });
        expect(model.getAtomRadius(atom)).toBe(0);

        model.setStyle({}, { stick: { radius: Infinity } });
        expect(model.getAtomRadius(atom)).toBe(0);

        // Matches drawBondSticks, where falsy stick.radius falls back to defaultStickRadius.
        model.setStyle({}, { stick: { radius: NaN } });
        expect(model.getAtomRadius(atom)).toBeCloseTo(0.25);

        model.setStyle({}, { sphere: { radius: NaN }, stick: { radius: 2 } });
        expect(model.getAtomRadius(atom)).toBeCloseTo(2);
    });
});

describe("zoomTo visual radius", () => {
    test("a large sphere radius widens the zoom distance and slab", () => {
        const viewer = makeViewer();
        addAtoms(viewer, [{ x: 0, y: 0, z: 0 }], { sphere: { radius: 10 } });

        expect(zoomedRadius(viewer)).toBeCloseTo(10);
        const slab = viewer.getSlab();
        expect(slab.far).toBeGreaterThanOrEqual(10);
        expect(slab.near).toBeLessThanOrEqual(-10);
    });

    test("subset zoomTo keeps framing to selection while widening slab for unselected radii", () => {
        const viewer = makeViewer();
        const model = addAtoms(viewer, [
            { x: 0, y: 0, z: 0 },
            { x: 20, y: 0, z: 0 }
        ]);
        model.setStyle({ x: 0 }, { sphere: { radius: 1 } });
        model.setStyle({ x: 20 }, { sphere: { radius: 15 } });

        expect(zoomedRadius(viewer, { x: 0 })).toBeCloseTo(5);
        const slab = viewer.getSlab();
        // Bounding box diagonal 20 + 2 * 15 = 50 -> slabFar = 25, slabNear = -50 / 1.9.
        expect(slab.far).toBeCloseTo(25);
        expect(slab.near).toBeCloseTo(-50 / 1.9);
    });

    test("each atom contributes its own center distance plus radius", () => {
        const viewer = makeViewer();
        const model = addAtoms(viewer, [
            { x: 0, y: 0, z: 0 },
            { x: 10, y: 0, z: 0 },
            { x: 20, y: 0, z: 0 }
        ]);
        model.setStyle({ x: [0, 20] }, { sphere: { radius: 1 } });
        model.setStyle({ x: 10 }, { sphere: { radius: 9 } });

        // center x=10: outer surfaces reach 10+1=11; the middle atom reaches 9, not 10+9.
        expect(zoomedRadius(viewer)).toBeCloseTo(11);
    });

    test("vdw radius scaled by getRadiusFromStyle is included", () => {
        const viewer = makeViewer();
        addAtoms(viewer, [{ x: 0, y: 0, z: 0 }], { sphere: { scale: 4 } });

        // C vdw radius 1.7 * 4 exceeds the default minimumZoomToDistance of 5.
        expect(zoomedRadius(viewer)).toBeCloseTo(6.8);
    });

    test("stick radius is included", () => {
        const viewer = makeViewer();
        addAtoms(viewer, [
            { x: -1, y: 0, z: 0, bonds: [1] },
            { x: 1, y: 0, z: 0, bonds: [0] }
        ], { stick: { radius: 8 } });

        expect(zoomedRadius(viewer)).toBeCloseTo(9);
    });

    test("cross radius is included", () => {
        const viewer = makeViewer();
        addAtoms(viewer, [{ x: 0, y: 0, z: 0 }], { cross: { radius: 7 } });

        expect(zoomedRadius(viewer)).toBeCloseTo(7);
    });

    test("minimumZoomToDistance is a floor that a larger visual radius wins over", () => {
        const small = makeViewer({ minimumZoomToDistance: 2 });
        addAtoms(small, [{ x: 0, y: 0, z: 0 }], { sphere: { radius: 0.5 } });
        expect(zoomedRadius(small)).toBeCloseTo(2);

        const large = makeViewer({ minimumZoomToDistance: 2 });
        addAtoms(large, [{ x: 0, y: 0, z: 0 }], { sphere: { radius: 4 } });
        expect(zoomedRadius(large)).toBeCloseTo(4);
    });

    test.each([
        ["unstyled", undefined],
        ["empty style", {}],
        ["line", { line: {} }],
        ["cartoon", { cartoon: {} }],
        ["hidden sphere", { sphere: { radius: 10, hidden: true } }],
        ["hidden stick", { stick: { radius: 10, hidden: true } }],
        ["hidden cross", { cross: { radius: 10, hidden: true } }]
    ])("%s atoms keep the coordinate-only minimum extent", (_name, style) => {
        const viewer = makeViewer();
        addAtoms(viewer, [{ x: 0, y: 0, z: 0 }, { x: 3, y: 0, z: 0 }], style);

        expect(zoomedRadius(viewer)).toBeCloseTo(5);
    });

    test("a single styled atom below the minimum keeps existing framing", () => {
        const viewer = makeViewer();
        addAtoms(viewer, [{ x: 0, y: 0, z: 0 }], { sphere: {} });

        expect(zoomedRadius(viewer)).toBeCloseTo(5);
    });

    test("empty selection still frames shapes alongside atoms without treating them as styled atoms", () => {
        const viewer = makeViewer();
        addAtoms(viewer, [{ x: 0, y: 0, z: 0 }], { sphere: { radius: 0.5 } });
        const shape = viewer.addShape({ color: "red" });
        shape.addSphere({ center: { x: 40, y: 0, z: 0 }, radius: 2 });

        viewer.zoomTo();
        const distance = viewer.getPerceivedDistance();
        expect(Number.isFinite(distance)).toBe(true);
        expect(distance * halfFovTan(viewer)).toBeGreaterThan(40);
    });

    test("shape-only scene keeps coordinate-only framing without atoms", () => {
        const viewer = makeViewer();
        const shape = viewer.addShape({ color: "blue" });
        shape.addSphere({ center: { x: 20, y: 0, z: 0 }, radius: 5 });

        // Shape bounding box corners sit at (±5, ±5, ±5) from the sphere center.
        expect(zoomedRadius(viewer)).toBeCloseTo(Math.hypot(5, 5, 5));
        expect(Number.isFinite(viewer.getSlab().far)).toBe(true);
    });

    test("non-finite radii do not poison zoom distance or slab", () => {
        const viewer = makeViewer();
        addAtoms(viewer, [{ x: 0, y: 0, z: 0 }], { sphere: { radius: Infinity } });

        expect(zoomedRadius(viewer)).toBeCloseTo(5);
        const slab = viewer.getSlab();
        expect(Number.isFinite(slab.near)).toBe(true);
        expect(Number.isFinite(slab.far)).toBe(true);
    });

    test("models use their own atom radii", () => {
        const viewer = makeViewer();
        addAtoms(viewer, [{ x: 0, y: 0, z: 0 }], { sphere: { radius: 10 } });
        addAtoms(viewer, [{ x: 30, y: 0, z: 0 }], { sphere: { radius: 1 } });

        // center x=15: outer surfaces reach 15+10=25 and 15+1=16.
        expect(zoomedRadius(viewer)).toBeCloseTo(25);
    });

    test("animated zoomTo uses the radius-adjusted target distance", () => {
        const viewer = makeViewer();
        addAtoms(viewer, [{ x: 0, y: 0, z: 0 }], { sphere: { radius: 10 } });
        const animate = jest.spyOn(viewer, "animateMotion").mockImplementation(() => {});

        viewer.zoomTo({}, 500);
        expect(animate).toHaveBeenCalledTimes(1);
        const finalz = animate.mock.calls[0][3];
        expect((viewer.CAMERA_Z - finalz) * halfFovTan(viewer)).toBeCloseTo(10);
    });
});
