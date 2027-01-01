global.URL.createObjectURL = function () {};
const $3Dmol = require("../../build/3Dmol.js");
const fs = require("fs");
const path = require("path");

// 2HR9 is an NMR ensemble of 20 models with 2752 atoms each
const ensemble = fs.readFileSync(path.resolve(__dirname, "../auto/data/2hr9.cif"), "utf8");

const maxBonds = atoms => Math.max(...atoms.map(atom => atom.bonds.length));

// Two models of N-CA, and an assembly with one additional copy
const twoModelBlock = ({ name = "two", y = 0, cellSize = 10, assemblyOffset = 50 } = {}) => `data_${name}
_cell.length_a ${cellSize}
_cell.length_b ${cellSize}
_cell.length_c ${cellSize}
_cell.angle_alpha 90
_cell.angle_beta 90
_cell.angle_gamma 90
loop_
_pdbx_struct_oper_list.id
_pdbx_struct_oper_list.matrix[1][1]
_pdbx_struct_oper_list.matrix[1][2]
_pdbx_struct_oper_list.matrix[1][3]
_pdbx_struct_oper_list.vector[1]
_pdbx_struct_oper_list.matrix[2][1]
_pdbx_struct_oper_list.matrix[2][2]
_pdbx_struct_oper_list.matrix[2][3]
_pdbx_struct_oper_list.vector[2]
_pdbx_struct_oper_list.matrix[3][1]
_pdbx_struct_oper_list.matrix[3][2]
_pdbx_struct_oper_list.matrix[3][3]
_pdbx_struct_oper_list.vector[3]
1 1 0 0 0 0 1 0 0 0 0 1 0
2 1 0 0 ${assemblyOffset} 0 1 0 0 0 0 1 0
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.pdbx_PDB_model_num
ATOM 1 N N ALA A 1 0 ${y} 0 1
ATOM 2 C CA ALA A 1 1.5 ${y} 0 1
ATOM 3 N N ALA A 1 0 ${y + 1} 0 2
ATOM 4 C CA ALA A 1 1.5 ${y + 1} 0 2
#
`;
const twoModels = twoModelBlock();

describe("CIF files with several models in a data block", () => {
    test("only the first model is read by default", () => {
        const models = $3Dmol.Parsers.cif(ensemble, {});
        expect(models.length).toBe(1);
        expect(models[0].length).toBe(2752);
        expect(maxBonds(models[0])).toBe(4);
    });

    test("multimodel reads every model separately", () => {
        const models = $3Dmol.Parsers.cif(ensemble, { multimodel: true });
        expect(models.map(atoms => atoms.length)).toEqual(Array(20).fill(2752));
        expect(models.modelData.length).toBe(20);
        for (const atoms of models) {
            expect(maxBonds(atoms)).toBe(4);
            expect(atoms.every((atom, i) => atom.index === i)).toBe(true);
        }
    });

    test("onemol combines the models without bonds between them", () => {
        const models = $3Dmol.Parsers.cif(twoModels, { multimodel: true, onemol: true });
        expect(models.length).toBe(1);
        expect(models.modelData.length).toBe(1);
        expect(models[0].map(atom => atom.index)).toEqual([0, 1, 2, 3]);
        expect(models[0].map(atom => atom.bonds)).toEqual([[1], [0], [3], [2]]);
    });

    test("the assembly is generated for every model", () => {
        const models = $3Dmol.Parsers.cif(twoModels, {
            multimodel: true, doAssembly: true, duplicateAssemblyAtoms: true
        });
        expect(models.map(atoms => atoms.map(atom => [atom.x, atom.y]))).toEqual([
            [[0, 0], [1.5, 0], [50, 0], [51.5, 0]],
            [[0, 1], [1.5, 1], [50, 1], [51.5, 1]]
        ]);
    });
});

describe("CIF ensembles in separate data blocks", () => {
    // Both blocks reuse model numbers 1 and 2, but have different cells and assemblies.
    const data = twoModels + twoModelBlock({
        name: "second", y: 10, cellSize: 20, assemblyOffset: 100
    });
    const firstBlock = [
        [[0, 0], [1.5, 0], [50, 0], [51.5, 0]],
        [[0, 1], [1.5, 1], [50, 1], [51.5, 1]]
    ];
    const secondBlock = [
        [[0, 10], [1.5, 10], [100, 10], [101.5, 10]],
        [[0, 11], [1.5, 11], [100, 11], [101.5, 11]]
    ];

    test.each([
        ["default reads the first model of each block", {},
            [firstBlock[0], secondBlock[0]], [10, 20]],
        ["multimodel keeps every model separate", { multimodel: true },
            [...firstBlock, ...secondBlock], [10, 10, 20, 20]],
        ["onemol combines models only within their block", { multimodel: true, onemol: true },
            [firstBlock.flat(), secondBlock.flat()], [10, 20]]
    ])("%s", (_name, options, coordinates, cellSizes) => {
        const models = $3Dmol.Parsers.cif(data, {
            ...options, doAssembly: true, duplicateAssemblyAtoms: true
        });
        expect(models.map(atoms => atoms.map(atom => [atom.x, atom.y]))).toEqual(coordinates);
        expect(models.modelData.map(model => model.cryst.a)).toEqual(cellSizes);
        for (const atoms of models) {
            atoms.forEach((atom, i) => {
                expect(atom.index).toBe(i);
                // Each N-CA pair bonds only to itself, including after onemol merging.
                expect(atom.bonds).toEqual([i % 2 === 0 ? i + 1 : i - 1]);
            });
        }
    });
});
