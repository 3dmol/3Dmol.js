global.URL.createObjectURL = function () {};
const $3Dmol = require("../../build/3Dmol.js");

const pdbWithConect = (x2, conect) => [
    "HETATM    1  C1  LIG A   1       0.000   0.000   0.000  1.00  0.00           C",
    `HETATM    2  O1  LIG A   1    ${x2.toFixed(3).padStart(8)}   0.000   0.000  1.00  0.00           O`,
    ...conect,
    "END",
].join("\n");

describe("PDB one-way CONECT bonds involving the first atom", () => {
    test("makes a one-way CONECT from the first atom bidirectional with assignBonds: false", () => {
        const [atoms] = $3Dmol.Parsers.PDB(pdbWithConect(1.4, ["CONECT    1    2"]), { assignBonds: false });
        expect(atoms[0].bonds).toEqual([1]);
        expect(atoms[0].bondOrder).toEqual([1]);
        expect(atoms[1].bonds).toEqual([0]);
        expect(atoms[1].bondOrder).toEqual([1]);
    });

    test("preserves bond order on a one-way double CONECT from the first atom", () => {
        const [atoms] = $3Dmol.Parsers.PDB(pdbWithConect(1.2, ["CONECT    1    2    2"]), { assignBonds: false });
        expect(atoms[0].bonds).toEqual([1]);
        expect(atoms[0].bondOrder).toEqual([2]);
        expect(atoms[1].bonds).toEqual([0]);
        expect(atoms[1].bondOrder).toEqual([2]);
    });

    test("makes a long-range one-way CONECT from the first atom bidirectional with default options", () => {
        const [atoms] = $3Dmol.Parsers.PDB(pdbWithConect(5.0, ["CONECT    1    2"]), {});
        expect(atoms[0].bonds).toEqual([1]);
        expect(atoms[0].bondOrder).toEqual([1]);
        expect(atoms[1].bonds).toEqual([0]);
        expect(atoms[1].bondOrder).toEqual([1]);
    });

    test("keeps a one-way CONECT to the first atom bidirectional", () => {
        const [atoms] = $3Dmol.Parsers.PDB(pdbWithConect(1.4, ["CONECT    2    1"]), { assignBonds: false });
        expect(atoms[0].bonds).toEqual([1]);
        expect(atoms[0].bondOrder).toEqual([1]);
        expect(atoms[1].bonds).toEqual([0]);
        expect(atoms[1].bondOrder).toEqual([1]);
    });

    test("ignores CONECT entries referencing missing atom serials", () => {
        const [atoms] = $3Dmol.Parsers.PDB(pdbWithConect(1.4, ["CONECT    1  999"]), { assignBonds: false });
        expect(atoms[0].bonds).toEqual([]);
        expect(atoms[1].bonds).toEqual([]);
    });
});
