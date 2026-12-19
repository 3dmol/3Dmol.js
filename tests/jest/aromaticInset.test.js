global.URL.createObjectURL = function () {};
const $3Dmol = require("../../build/3Dmol.js");
const imposters = { supportsImposters: true, supportsAIA: false };
const group = { add() {}, remove() {} };
const radius = 0.2;

function ring() {
    return Array.from({ length: 6 }, (_, i) => ({
        elem: "C", x: 1.4 * Math.cos(i * Math.PI / 3), y: 1.4 * Math.sin(i * Math.PI / 3), z: 0,
        bonds: [(i + 5) % 6, (i + 1) % 6], bondOrder: [4, 4]
    }));
}

function pair(order) {
    return [
        { elem: "C", x: 0, y: 0, z: 0, bonds: [1], bondOrder: [order] },
        { elem: "C", x: 1.4, y: 0, z: 0, bonds: [0], bondOrder: [order] }
    ];
}

function draw(atoms, style = {}, options = imposters) {
    const model = new $3Dmol.GLModel(0);
    model.addAtoms(atoms);
    model.addFrame(model.getInternalState().atoms);
    if (Array.isArray(style)) {
        style.forEach((stick, index) => model.setStyle({ index }, { stick: { radius, color: "red", ...stick } }));
    } else {
        model.setStyle({}, { stick: { radius, color: "red", ...style } });
    }
    model.globj(group, options);
    return model;
}

// Read the cylinders actually sent to the GPU. Each imposter quad stores its
// endpoints in the position/normal arrays and its radius in the radius array.
function cylinders(model) {
    const result = [];
    function visit(node) {
        if (node.material?.shaderID === "stickimposter") {
            for (const g of node.geometry.geometryGroups) {
                for (let v = 0; v < g.vertices; v += 4) {
                    result.push({
                        from: Array.from(g.vertexArray.subarray(3 * v, 3 * v + 3)),
                        to: Array.from(g.normalArray.subarray(3 * v, 3 * v + 3)),
                        radius: Math.abs(g.radiusArray[v]),
                        color: Array.from(g.colorArray.subarray(3 * v, 3 * v + 3), value => Math.round(Math.abs(value) * 255)),
                        alpha: node.geometry.alpha ? g.alphaArray[v] : node.material.opacity
                    });
                }
            }
        }
        node.children.forEach(visit);
    }
    visit(model.renderedMolObj);
    return result;
}

const xyz = atom => [atom.x, atom.y, atom.z];
const closePoint = point => point.map(value => expect.closeTo(value, 5));
const expectedCylinder = (from, to, r, properties = {}) => expect.objectContaining({
    from: closePoint(from), to: closePoint(to), radius: expect.closeTo(r, 5), ...properties
});
const sphereRenderers = [
    ["imposters", imposters, $3Dmol.GLModel.prototype, "drawSphereImposter"],
    ["polygon meshes", { supportsImposters: false, supportsAIA: false }, $3Dmol.GLDraw, "drawSphere"]
];

afterEach(() => jest.restoreAllMocks());

describe("inset aromatic sticks", () => {
    test("the ring perimeter stays centered at full radius, with two thinner dashes inside each bond", () => {
        const atoms = ring();
        const rendered = cylinders(draw(atoms, { aromaticStyle: "inset" }));
        expect(rendered).toHaveLength(24); // twelve perimeter half-sticks and twelve inset dashes
        for (let i = 0; i < atoms.length; i++) {
            const j = (i + 1) % atoms.length;
            const a = xyz(atoms[Math.min(i, j)]), b = xyz(atoms[Math.max(i, j)]);
            const mid = a.map((value, k) => (value + b[k]) / 2);
            // The regular hexagon's center is the origin, so -mid points inward.
            const inset = mid.map(value => -value / Math.hypot(...mid) * 1.5 * radius);
            const along = t => a.map((value, k) => value + (b[k] - value) * t + inset[k]);
            expect(rendered).toEqual(expect.arrayContaining([
                expectedCylinder(a, mid, radius),
                expectedCylinder(mid, b, radius),
                expectedCylinder(along(0.24), along(0.44), radius * 0.4),
                expectedCylinder(along(0.56), along(0.76), radius * 0.4)
            ]));
        }
    });

    test("the default dashed style and circle style retain their existing geometry", () => {
        const implicit = cylinders(draw(ring()));
        const dashed = cylinders(draw(ring(), { aromaticStyle: "dashed" }));
        expect(implicit).toEqual(dashed);
        expect(dashed.filter(cylinder => Math.abs(cylinder.radius - radius * 0.4) < 1e-6)).toHaveLength(12);
        expect(dashed.some(cylinder => Math.abs(cylinder.radius - radius * 0.2) < 1e-6)).toBe(true);
        expect(dashed.every(cylinder => cylinder.radius < radius / 2)).toBe(true);

        const circle = cylinders(draw(ring(), { aromaticStyle: "circle" }));
        expect(circle).toHaveLength(12);
        expect(circle.every(cylinder => Math.abs(cylinder.radius - radius) < 1e-6)).toBe(true);
    });

    test.each(sphereRenderers)("inset rings omit redundant atom spheres with %s", (_name, options, target, method) => {
        const spheres = jest.spyOn(target, method);
        draw(ring(), { aromaticStyle: "inset" }, options);
        expect(spheres).not.toHaveBeenCalled();
        if (options.supportsImposters) {
            // Translucent sticks have their own cap geometry, which must also stay empty.
            draw(ring(), Array.from({ length: 6 }, (_, i) => ({ aromaticStyle: "inset", opacity: i % 2 ? 1 : 0.5 })), options);
            expect(spheres).not.toHaveBeenCalled();
        }
    });

    test.each(sphereRenderers)("default dashed and circle styles retain their atom spheres with %s", (_name, options, target, method) => {
        const spheres = jest.spyOn(target, method);
        for (const aromaticStyle of [undefined, "circle"]) {
            spheres.mockClear();
            draw(ring(), { aromaticStyle }, options);
            expect(spheres).toHaveBeenCalledTimes(6);
            expect(spheres.mock.calls.every(call => call[2] === radius)).toBe(true);
        }
    });

    test.each(sphereRenderers)("an undisplayed aromatic bond does not remove a needed double-bond joint sphere with %s", (_name, options, target, method) => {
        const spheres = jest.spyOn(target, method);
        for (const hidden of [true, false]) {
            spheres.mockClear();
            const atoms = [
                { elem: "C", x: 0, y: 0, z: 0, bonds: [1, 2], bondOrder: [4, 2] },
                { elem: "C", x: 1.4, y: 0, z: 0, bonds: [0], bondOrder: [4] },
                { elem: "O", x: 0, y: 1.4, z: 0, bonds: [0], bondOrder: [2] }
            ];
            if (!hidden) atoms[0].bondStyles = [{ iswire: true }];
            draw(atoms, [
                { aromaticStyle: "inset" },
                { aromaticStyle: "inset", hidden },
                { aromaticStyle: "inset" }
            ], options);
            const central = spheres.mock.calls.filter(([, atom]) => atom.x === 0 && atom.y === 0 && atom.z === 0);
            expect(central).toHaveLength(1);
            expect(central[0][2]).toBe(radius);
        }
    });

    test.each(sphereRenderers)("inset sticks preserve requested nonbonded and explicit atom spheres with %s", (_name, options, target, method) => {
        const spheres = jest.spyOn(target, method);
        const isolated = [{ elem: "C", x: 0, y: 0, z: 0, bonds: [], bondOrder: [] }];
        draw(isolated, { aromaticStyle: "inset", showNonBonded: true }, options);
        expect(spheres).toHaveBeenCalledTimes(1);
        expect(spheres.mock.calls[0][2]).toBe(radius);

        spheres.mockClear();
        const model = draw(ring(), { aromaticStyle: "inset" }, options);
        model.setStyle({}, {
            stick: { radius, aromaticStyle: "inset" }, sphere: { radius: 0.35, color: "blue" }
        });
        model.globj(group, options);
        expect(spheres).toHaveBeenCalledTimes(6);
        expect(spheres.mock.calls.every(call => call[2] === 0.35)).toBe(true);
    });

    test.each([1, 2, 3])("bond order %i is unaffected by the aromatic style", order => {
        const baseline = cylinders(draw(pair(order)));
        expect(cylinders(draw(pair(order), { aromaticStyle: "inset" }))).toEqual(baseline);
        expect(baseline).toHaveLength(2 * order);
    });

    test.each(["dashed", "inset", "circle"])("%s respects atom and per-bond single-bond overrides", aromaticStyle => {
        const ordinaryRing = ring().map(atom => ({ ...atom, bondOrder: [1, 1] }));
        const baseline = draw(ordinaryRing);
        for (const perBond of [false, true]) {
            const atoms = ring();
            if (perBond) atoms.forEach(atom => { atom.bondStyles = atom.bonds.map(() => ({ singleBond: true })); });
            const model = draw(atoms, { aromaticStyle, singleBonds: !perBond });
            expect(cylinders(model)).toEqual(cylinders(baseline));
            // The circle style must not leave a torus behind when valence display is disabled.
            expect(model.renderedMolObj.children.map(child => child.material.shaderID))
                .toEqual(baseline.renderedMolObj.children.map(child => child.material.shaderID));
            expect(model.selectedAtoms({}).every(atom => atom.bondOrder.every(order => order === 4))).toBe(true);
        }
    });

    test("moving an inset ring rebuilds its visible dashes and picking geometry together", async () => {
        const model = draw(ring().map(atom => ({ ...atom, clickable: true })), { aromaticStyle: "inset" });
        const atoms = model.getInternalState().atoms;
        const picking = () => JSON.parse(JSON.stringify(atoms.map(atom => atom.intersectionShape)));
        const initialPicks = picking(), initialCylinders = cylinders(model), previous = model.renderedMolObj;
        const pickedDashes = atoms.flatMap(atom => atom.intersectionShape.cylinder)
            .filter(cylinder => cylinder.radius < radius / 2);
        expect(pickedDashes).toHaveLength(12);
        expect(initialCylinders).toEqual(expect.arrayContaining(pickedDashes.map(cylinder =>
            expectedCylinder(xyz(cylinder.c1), xyz(cylinder.c2), cylinder.radius))));

        atoms[1].x += 0.4;
        atoms[1].y += 0.2;
        expect(model.syncAtomPositions()).toBe(false);
        expect(cylinders(model)).toEqual(initialCylinders);
        expect(picking()).toEqual(initialPicks);

        await model.setFrame(0, { fast: true });
        model.globj(group, imposters);
        expect(model.renderedMolObj).not.toBe(previous);
        const expected = draw(atoms.map(atom => ({
            elem: atom.elem, x: atom.x, y: atom.y, z: atom.z,
            bonds: atom.bonds.slice(), bondOrder: atom.bondOrder.slice(), clickable: true
        })), { aromaticStyle: "inset" });
        expect(cylinders(model)).toEqual(cylinders(expected));
        expect(model.selectedAtoms({}).map(atom => atom.intersectionShape))
            .toEqual(expected.selectedAtoms({}).map(atom => atom.intersectionShape));
    });

    test.each([
        ["different colors", "blue", [0, 0, 255]],
        ["the same color", "red", [255, 0, 0]]
    ])("each half-stick and dash keeps its atom's opacity with %s", (_name, secondColor, secondRGB) => {
        const model = draw(pair(4), [
            { aromaticStyle: "inset", color: "red", opacity: 0.5 },
            { aromaticStyle: "inset", color: secondColor, opacity: 1 }
        ]);
        const rendered = cylinders(model);
        expect(rendered).toHaveLength(4);
        expect(rendered).toEqual(expect.arrayContaining([
            expectedCylinder([0, 0, 0], [0.7, 0, 0], radius, { color: [255, 0, 0], alpha: 0.5 }),
            expectedCylinder([0.7, 0, 0], [1.4, 0, 0], radius, { color: secondRGB, alpha: 1 })
        ]));
        const dashes = rendered.filter(cylinder => cylinder.radius < radius / 2).sort((a, b) => a.from[0] - b.from[0]);
        expect(dashes).toHaveLength(2);
        for (const [index, dash] of dashes.entries()) {
            expect(dash.from[0]).toBeCloseTo(1.4 * (index ? 0.56 : 0.24), 5);
            expect(dash.to[0]).toBeCloseTo(1.4 * (index ? 0.76 : 0.44), 5);
            expect(Math.hypot(dash.from[1], dash.from[2])).toBeCloseTo(1.5 * radius, 5);
            expect(dash.radius).toBeCloseTo(0.4 * radius, 5);
            expect(dash.color).toEqual(index ? secondRGB : [255, 0, 0]);
            expect(dash.alpha).toBe(index ? 1 : 0.5);
        }
    });
});
