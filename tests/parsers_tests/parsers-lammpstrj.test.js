
global.$ = require("jquery");
global.URL.createObjectURL = function() {};
let $3Dmol = require("../../build/3Dmol.js");
const fs = require('fs');
const path = require('path');

describe('Function LAMMPSTRJ | Input:Al.lammpstrj |', ()=>{
    const data = fs.readFileSync(path.resolve(__dirname, '../auto/data/Al.lammpstrj'), 'utf-8')
    let atoms = $3Dmol.Parsers.LAMMPSTRJ(data, {});

    test("Atoms should match the snapshot (assignBonds is undefined/false)", ()=>{
        expect(atoms).toMatchSnapshot();
    });

});

describe('Function LAMMPSTRJ | Input:Al.lammpstrj | option:assignBonds |', ()=>{
    const data = fs.readFileSync(path.resolve(__dirname, '../auto/data/Al.lammpstrj'), 'utf-8')
    let atoms = $3Dmol.Parsers.LAMMPSTRJ(data, {assignBonds:true});

    test("Atoms should match the snapshot (assignBonds:true)", ()=>{
        expect(atoms).toMatchSnapshot();
    });

});

describe('Function LAMMPSTRJ | scaled coordinates |', ()=>{
    const frame = (bounds, rows, columns, ...atoms) => [
        "ITEM: TIMESTEP", "0", "ITEM: NUMBER OF ATOMS", String(atoms.length),
        `ITEM: BOX BOUNDS ${bounds}`, ...rows,
        `ITEM: ATOMS id type ${columns}`, ...atoms.map((a, i) => `${i + 1} 1 ${a}`), ""
    ].join("\n");
    const positions = (data) => $3Dmol.Parsers.LAMMPSTRJ(data, {})
        .map((atoms) => atoms.map(({x, y, z}) => [x, y, z]));
    const expectPositions = (actual, expected) => {
        expect(actual).toHaveLength(expected.length);
        actual.forEach((position, i) => position.forEach((value, axis) =>
            expect(value).toBeCloseTo(expected[i][axis], 6)));
    };
    const box = ["-5 5", "0 20", "10 40"];

    test.each(["xs ys zs", "xsu ysu zsu"])("%s are fractions of the box", (columns)=>{
        const [atoms] = positions(frame("pp pp pp", box, columns, "0 0 0", "0.5 0.25 0.1", "1 1 1"));
        expectPositions(atoms, [[-5, 0, 10], [0, 5, 13], [5, 20, 40]]);
    });

    test.each(["x y z", "xu yu zu"])("%s are left unchanged", (columns)=>{
        const [atoms] = positions(frame("pp pp pp", box, columns, "0.5 0.25 0.1"));
        expect(atoms).toEqual([[0.5, 0.25, 0.1]]);
    });

    test("only the scaled axes are converted", ()=>{
        const [atoms] = positions(frame("pp pp ff", box, "xs ys z", "0.5 0.25 12"));
        expectPositions(atoms, [[0, 5, 12]]);
    });

    test("each frame uses its own box", ()=>{
        const frames = positions(
            frame("pp pp pp", box, "xs ys zs", "0.5 0.5 0.5") +
            frame("pp pp pp", ["0 2", "0 4", "0 6"], "xs ys zs", "0.5 0.5 0.5"));
        expect(frames).toHaveLength(2);
        expectPositions(frames[0], [[0, 10, 25]]);
        expectPositions(frames[1], [[1, 2, 3]]);
    });

    test("restricted triclinic box", ()=>{
        // xlo xhi = 1 11, ylo yhi = 2 22, zlo zhi = 3 33, xy xz yz = -2 3 -4
        const rows = ["-1 14 -2", "-2 22 3", "3 33 -4"];
        const [atoms] = positions(frame("xy xz yz pp pp pp", rows, "xs ys zs",
            "0 0 0", "1 0 0", "0 1 0", "0 0 1", "0.5 0.5 0.5"));
        expectPositions(atoms, [[1, 2, 3], [11, 2, 3], [-1, 22, 3], [4, -2, 33], [6.5, 10, 18]]);
    });

    test("general triclinic box", ()=>{
        const rows = ["0 10 0 1", "-20 0 0 2", "1 2 30 3"];
        const [atoms] = positions(frame("abc origin pp pp pp", rows, "xs ys zs",
            "0 0 0", "1 0 0", "0 1 0", "0 0 1"));
        expectPositions(atoms, [[1, 2, 3], [1, 12, 3], [-19, 2, 3], [2, 4, 33]]);
    });
});
