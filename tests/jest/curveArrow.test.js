global.URL.createObjectURL = function () {};
const $3Dmol = require("../../build/3Dmol.js");

const points = [{ x: 5, y: 5, z: 0 }, { x: 6, y: 5, z: 0 }, { x: 7, y: 5, z: 0 }];

function arrowStarts(spec) {
    const shape = new $3Dmol.GLShape({});
    shape.addCurve({ points: points.map(p => new $3Dmol.Vector3(p.x, p.y, p.z)), radius: 2, ...spec });
    // each arrow records a picking sphere at its tail
    return shape.intersectionShape.sphere.map(s => s.center);
}

describe("arrows on a curve shorter than the arrowhead", () => {
    test.each([
        ["toArrow", { toArrow: true }],
        ["fromArrow", { fromArrow: true }],
        ["both arrows", { toArrow: true, fromArrow: true }],
    ])("%s stays on the curve", (_, spec) => {
        const starts = arrowStarts(spec);
        expect(starts.length).toBeGreaterThan(0);
        for (const start of starts) {
            expect(start.y).toBeCloseTo(5);
            expect(start.x).toBeGreaterThanOrEqual(5);
            expect(start.x).toBeLessThanOrEqual(7);
        }
    });
});
