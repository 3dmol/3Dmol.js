global.URL.createObjectURL = function () {};
const $3Dmol = require("../../build/3Dmol.js");

const frame = (size, x = 0) => [
    "2",
    size ? `Lattice="${size} 0 0 0 ${size} 0 0 0 ${size}" Properties=species:S:1:pos:R:3` : "no cell",
    `C ${x} 0 0`,
    `O ${x + 1.2} 0 0`,
].join("\n");

const cellSize = model => model.getCrystData()?.matrix.elements[0] ?? null;

describe("extended XYZ files with a Lattice in every frame", () => {
    const data = [frame(10), frame(11, 1), frame(12, 2)].join("\n") + "\n";
    let viewer;

    beforeEach(() => {
        document.body.innerHTML = "<div id='viewer' style='width: 400px; height: 400px'></div>";
        viewer = $3Dmol.createViewer("viewer");
    });

    const sizesByFrame = async (model, count) => {
        const sizes = [cellSize(model)];
        for (let i = 1; i < count; i++) {
            await model.setFrame(i);
            sizes.push(cellSize(model));
        }
        return sizes;
    };

    test("addModelsAsFrames switches the unit cell with the frame", async () => {
        const model = viewer.addModelsAsFrames(data, "xyz");
        expect(model.getNumFrames()).toBe(3);
        expect(await sizesByFrame(model, 3)).toEqual([10, 11, 12]);
    });

    test("a frame without a Lattice has no unit cell", async () => {
        const mixed = [frame(10), frame(null), frame(12)].join("\n") + "\n";
        const model = viewer.addModelsAsFrames(mixed, "xyz");
        expect(await sizesByFrame(model, 3)).toEqual([10, null, 12]);
    });

    test("addModels gives each model its own unit cell", () => {
        const models = viewer.addModels(data, "xyz").filter(m => m.selectedAtoms({}).length);
        expect(models.map(cellSize)).toEqual([10, 11, 12]);
    });

    test("addAsOneMolecule keeps the unit cell of the first frame", () => {
        const model = viewer.addAsOneMolecule(data, "xyz");
        expect(model.selectedAtoms({}).length).toBe(6);
        expect(cellSize(model)).toBe(10);
    });

    test("files without a Lattice have no model data", () => {
        const atoms = $3Dmol.Parsers.XYZ([frame(null), frame(null)].join("\n"), { multimodel: true });
        expect(atoms.modelData).toBeUndefined();
    });
});
