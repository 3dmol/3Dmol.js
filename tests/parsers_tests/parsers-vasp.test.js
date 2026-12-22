
global.$ = require("jquery");
global.URL.createObjectURL = function() {};
let $3Dmol = require("../../build/3Dmol.js");
const fs = require('fs');
const path = require("path");

describe('Function VASP | Input: CONTCAR |', () => {
    const data = fs.readFileSync(path.resolve(__dirname, '../test_structs/CONTCAR'), 'utf-8');
    let atoms = $3Dmol.Parsers.VASP(data);
    
    test("Atom is empty if input has less than 3 lines", () => {
        let str = "data";
        let result = $3Dmol.Parsers.VASP(str);
        expect(result).toEqual([[]]);
    });

    test("Atom is empty if second line of input is not a number", () => {
        let str = "line\nline\nline";
        let result = $3Dmol.Parsers.VASP(str);
        expect(result).toEqual([[]]);
    });

    test("Atoms is empty if second line of input is negative", () => {
        let str = "line1\n-1\nline3";
        let result = $3Dmol.Parsers.VASP(str);
        expect(result).toEqual([[]]);
    });
    
    test("Atoms length is 1", () => {
        expect(atoms.length).toBe(1);
    });
    
    test("Atoms should match the snapshot", ()=>{
        expect(atoms).toMatchSnapshot();
    });

    test("Non-orthogonal lattice vectors are stored as columns in cryst.matrix", () => {
        const poscar = [
            "Non-orthogonal test",
            "1.0",
            "  4.0  0.0  0.0",
            "  1.0  5.0  0.0",
            "  0.5  0.2  6.0",
            "H",
            "1",
            "Direct",
            "  0.25  0.50  0.75",
        ].join("\n");

        const parsed = $3Dmol.Parsers.VASP(poscar);
        const matrix = parsed.modelData[0].cryst.matrix;

        // Applying matrix to basis vectors (1,0,0), (0,1,0), (0,0,1) should yield lattice vectors a, b, c
        const a = new $3Dmol.Vector3(1, 0, 0).applyMatrix3(matrix);
        const b = new $3Dmol.Vector3(0, 1, 0).applyMatrix3(matrix);
        const c = new $3Dmol.Vector3(0, 0, 1).applyMatrix3(matrix);

        expect(a.x).toBeCloseTo(4.0, 5);
        expect(a.y).toBeCloseTo(0.0, 5);
        expect(a.z).toBeCloseTo(0.0, 5);

        expect(b.x).toBeCloseTo(1.0, 5);
        expect(b.y).toBeCloseTo(5.0, 5);
        expect(b.z).toBeCloseTo(0.0, 5);

        expect(c.x).toBeCloseTo(0.5, 5);
        expect(c.y).toBeCloseTo(0.2, 5);
        expect(c.z).toBeCloseTo(6.0, 5);

        // Fractional coordinates transformed by cryst.matrix should match parsed Cartesian atom coordinates
        const atom = parsed[0][0];
        const expected = new $3Dmol.Vector3(0.25, 0.5, 0.75).applyMatrix3(matrix);
        expect(expected.x).toBeCloseTo(atom.x, 5);
        expect(expected.y).toBeCloseTo(atom.y, 5);
        expect(expected.z).toBeCloseTo(atom.z, 5);
    });

});
