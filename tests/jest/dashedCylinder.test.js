global.URL.createObjectURL = function () {};
const $3Dmol = require("../../build/3Dmol.js");

const xyz = point => ({ x: point.x, y: point.y, z: point.z });

function dashes(spec) {
    const shape = new $3Dmol.GLShape({});
    shape.addDashedCylinder(spec);
    return shape.intersectionShape.cylinder.map(c => [xyz(c.c1), xyz(c.c2)]);
}

const along = x => ({ x, y: 0, z: 0 });

describe("dashed cylinder end points", () => {
    test.each([
        ["shorter than one dash", 0.5, [[0, 0.5]]],
        ["partial last dash", 2.5, [[0, 1], [2, 2.5]]],
        ["last dash fits", 3, [[0, 1], [2, 3]]],
    ])("%s stays within the requested segment", (_, length, expected) => {
        const spec = { start: along(0), end: along(length), dashLength: 1, gapLength: 1 };
        expect(dashes(spec)).toEqual(expected.map(([a, b]) => [along(a), along(b)]));
    });

    test.each([
        ["start", { end: along(1) }, [along(0), along(1)]],
        ["end", { start: along(2) }, [along(2), along(3)]],
    ])("uses the default when %s is omitted", (_, spec, expected) => {
        expect(dashes({ ...spec, dashLength: 1, gapLength: 1 })).toEqual([expected]);
    });
});
