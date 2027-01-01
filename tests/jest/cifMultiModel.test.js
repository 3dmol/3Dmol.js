global.URL.createObjectURL = function () {};
const $3Dmol = require("../../build/3Dmol.js");
const fs = require("fs");
const path = require("path");

// 2HR9 is an NMR ensemble of 20 models with 2752 atoms each
const ensemble = fs.readFileSync(path.resolve(__dirname, "../auto/data/2hr9.cif"), "utf8");

const maxBonds = atoms => Math.max(...atoms.map(atom => atom.bonds.length));

// Two models of N-CA, and an assembly with one additional copy
const twoModels = `data_two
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
2 1 0 0 50 0 1 0 0 0 0 1 0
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
ATOM 1 N N ALA A 1 0 0 0 1
ATOM 2 C CA ALA A 1 1.5 0 0 1
ATOM 3 N N ALA A 1 0 1 0 2
ATOM 4 C CA ALA A 1 1.5 1 0 2
#
`;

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
