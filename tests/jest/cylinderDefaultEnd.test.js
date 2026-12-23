global.URL.createObjectURL = function () {};
const $3Dmol = require("../../build/3Dmol.js");

const xyz = point => ({ x: point.x, y: point.y, z: point.z });

function ends(spec) {
    const shape = new $3Dmol.GLShape({});
    shape.addCylinder(spec);
    return shape.intersectionShape.cylinder.map(c => [xyz(c.c1), xyz(c.c2)]);
}

const along = x => ({ x, y: 0, z: 0 });

describe("cylinder omitted end", () => {
    test.each([
        ["no other fields", {}],
        ["only a radius", { radius: 0.5 }],
    ])("draws to (3, 0, 0) with %s", (_, spec) => {
        expect(ends(spec)).toEqual([[along(0), along(3)]]);
    });

    test("keeps an explicit end", () => {
        expect(ends({ start: along(1), end: along(4), radius: 0.5 })).toEqual([[along(1), along(4)]]);
    });
});
