global.URL.createObjectURL = function () {};
const $3Dmol = require("../../build/3Dmol.js");
const fs = require("fs");
const path = require("path");

const row = (values, format) => {
    const lines = [];
    for (let i = 0; i < values.length; i += 10) lines.push(values.slice(i, i + 10).map(format).join(""));
    // an empty section still has one blank line
    return lines.length ? lines : [""];
};
const ints = values => row(values, v => String(v).padStart(8));

// Bonds are given as [atom, atom] and written as in the file: coordinate offsets and a type.
const topology = (names, withHydrogen, withoutHydrogen, last = ["%FLAG ANGLES_INC_HYDROGEN", "%FORMAT(10I8)", ""]) => {
    const bonds = list => ints(list.flatMap(([a, b]) => [a * 3, b * 3, 1]));
    return [
        "%VERSION  VERSION_STAMP = V0001.000",
        "%FLAG POINTERS",
        "%FORMAT(10I8)",
        ...ints([names.length, 1, withHydrogen.length, withoutHydrogen.length, 0, 0, 0, 0, 0, 0, 0, 1]),
        "%FLAG ATOM_NAME",
        "%FORMAT(20a4)",
        names.map(n => n.padEnd(4)).join(""),
        "%FLAG BONDS_INC_HYDROGEN",
        "%FORMAT(10I8)",
        ...bonds(withHydrogen),
        "%FLAG BONDS_WITHOUT_HYDROGEN",
        "%FORMAT(10I8)",
        ...bonds(withoutHydrogen),
        ...last,
    ].join("\n");
};

const neighbors = atoms => atoms.map(a => [...a.bonds].sort((x, y) => x - y));

describe("bonds of AMBER prmtop files", () => {
    // ethanol: a full first line of bonds and a shorter last one
    const names = ["C1", "C2", "O1", "H1", "H2", "H3", "H4", "H5", "H6"];
    const withHydrogen = [[0, 3], [0, 4], [0, 5], [1, 6], [1, 7], [2, 8]];
    const withoutHydrogen = [[0, 1], [1, 2]];
    const expected = [[1, 3, 4, 5], [0, 2, 6, 7], [1, 8], [0], [0], [0], [1], [1], [2]];

    test("every bond is stored on both atoms with order 1", () => {
        const [atoms] = $3Dmol.Parsers.PRMTOP(topology(names, withHydrogen, withoutHydrogen));
        expect(neighbors(atoms)).toEqual(expected);
        expect(atoms.map(a => a.bondOrder)).toEqual(expected.map(b => b.map(() => 1)));
    });

    test("the order of the two atoms in the file does not matter", () => {
        const swapped = withHydrogen.map(([a, b]) => [b, a]);
        const [atoms] = $3Dmol.Parsers.PRMTOP(topology(names, swapped, withoutHydrogen));
        expect(neighbors(atoms)).toEqual(expected);
    });

    test("an empty bond section adds no bonds", () => {
        const [atoms] = $3Dmol.Parsers.PRMTOP(topology(["O", "H1", "H2"], [[0, 1], [0, 2]], []));
        expect(neighbors(atoms)).toEqual([[1, 2], [0], [0]]);
    });

    test.each([["", []], [" with a trailing newline", [""]]])("a bond section can end the file%s", (_, last) => {
        const [atoms] = $3Dmol.Parsers.PRMTOP(topology(names, withHydrogen, withoutHydrogen, last));
        expect(neighbors(atoms)).toEqual(expected);
    });

    // bond counts are NBONH + MBONA from the POINTERS section
    test.each([
        ["TRPcage.prmtop", 150 + 160],
        ["model1.prmtop", 26161 + 1904],
    ])("reads every bond of %s", (file, count) => {
        const [atoms] = $3Dmol.Parsers.PRMTOP(fs.readFileSync(path.join(__dirname, "../auto/data", file), "utf8"));
        const pairs = new Set(atoms.flatMap(a => a.bonds.map(b => `${Math.min(a.index, b)}-${Math.max(a.index, b)}`)));
        expect(pairs.size).toBe(count);
        expect(atoms.filter(a => a.bonds.includes(a.index) || a.bonds.length !== a.bondOrder.length)).toEqual([]);
        expect(atoms.reduce((n, a) => n + a.bonds.length, 0)).toBe(2 * count);
    });
});
