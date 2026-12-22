global.URL.createObjectURL = function () {};
const $3Dmol = require("../../build/3Dmol.js");

const { addLine, addLineDashed, getSelectionCenter } = $3Dmol.GLViewer.prototype;
const draw = spec => addLine.call({ shapes: [], addLineDashed, getSelectionCenter }, spec);

function vertices(shape) {
    const points = [];
    for (const group of shape.geo.geometryGroups) {
        points.push(...group.vertexArray.slice(0, group.vertices * 3));
    }
    return points;
}

const along = x => ({ x, y: 0, z: 0 });
const style = { dashed: true, dashLength: 1, gapLength: 1 };

describe("dashed line", () => {
    test("uses the same default end as a solid line when end is omitted", () => {
        const shape = draw({ ...style, start: along(0) });
        expect(vertices(shape)).toEqual([0, 0, 0, 1, 0, 0, 2, 0, 0, 3, 0, 0]);
    });

    test("leaves the requested end points on the spec", () => {
        const spec = { ...style, start: along(0), end: along(5) };
        draw(spec);
        expect(spec.start).toEqual(along(0));
        expect(spec.end).toEqual(along(5));
    });
});
