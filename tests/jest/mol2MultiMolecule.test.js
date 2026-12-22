global.URL.createObjectURL = function () {};
const $3Dmol = require("../../build/3Dmol.js");

const molecule = (name, natoms = 2, bonds = true) => [
    "@<TRIPOS>MOLECULE",
    name,
    ` ${natoms} ${bonds ? 1 : 0}`,
    "SMALL",
    "NO_CHARGES",
    "",
    "@<TRIPOS>ATOM",
    "1 C1 0.0 0.0 0.0 C.3",
    "2 O1 1.4 0.0 0.0 O.3",
    ...(bonds ? ["@<TRIPOS>BOND", "1 1 2 1"] : []),
].join("\n");

const substructure = "\n@<TRIPOS>SUBSTRUCTURE\n1 LIG 1";

const parse = (data, options) =>
    $3Dmol.Parsers.MOL2(data, options).map(atoms => [atoms.length, atoms.reduce((n, a) => n + a.bonds.length, 0)]);

describe("MOL2 files with several molecules", () => {
    const two = [molecule("first"), molecule("second")];

    test.each([
        ["back to back", two.join("\n")],
        ["a trailing newline", two.join("\n") + "\n"],
        ["a blank line between molecules", two.join("\n\n")],
        ["a SUBSTRUCTURE section", two.map(m => m + substructure).join("\n") + "\n"],
        ["no BOND section in the first", [molecule("first", 2, false), molecule("second")].join("\n")],
    ])("reads one model per molecule with %s", (_, data) => {
        const models = parse(data, { multimodel: true });
        expect(models.map(([atoms]) => atoms)).toEqual([2, 2]);
        expect(models[1][1]).toBe(2);
    });

    test("merges every molecule into one model with onemol", () => {
        const data = two.join("\n\n") + "\n";
        expect(parse(data, { multimodel: true, onemol: true })).toEqual([[4, 4]]);
    });

    test("reads only the first molecule without multimodel", () => {
        expect(parse(two.join("\n\n"), {})).toEqual([[2, 2]]);
    });
});
