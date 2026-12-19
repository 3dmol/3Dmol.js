/** @jest-environment node */
// Model and state tests need DOM globals but never use native canvas rendering.
jest.mock("canvas", () => ({}));
const { JSDOM } = require("jsdom");
const dom = new JSDOM("<!doctype html><html><body></body></html>");
global.window = dom.window;
global.document = dom.window.document;
global.URL.createObjectURL = jest.fn();
dom.window.URL.createObjectURL = jest.fn();
Object.defineProperty(global, "$3Dmol", {
    configurable: true,
    get: () => dom.window.$3Dmol,
    set: value => { dom.window.$3Dmol = value; }
});
const $3Dmol = require("../../build/3Dmol.js");
const { StateManager } = require("../../build/3Dmol.ui.js");
afterAll(() => {
    dom.window.close();
    delete global.window;
    delete global.document;
    delete global.$3Dmol;
});

// Exercise real model selection and per-frame styling without a WebGL renderer.
function fixture() {
    const model = new $3Dmol.GLModel(0);
    model.addMolData("2\nfirst\nC 0 0 0\nO 1 0 0\n2\nsecond\nC 0 1 0\nO 1 1 0\n", "xyz", {
        multimodel: true, frames: true
    });
    const surfaceObjects = new Map();
    const externalLabel = { owner: 'host' };
    const labels = new Set([externalLabel]);
    const viewer = {
        getInternalState: () => ({ models: [model.getInternalState()] }),
        getModel: () => model,
        selectedAtoms: spec => model.selectedAtoms(spec),
        setStyle: (spec, style) => model.setStyle(spec, style),
        addStyle: (spec, style) => model.setStyle(spec, style, true),
        render: jest.fn(),
        addResLabels: jest.fn(spec => model.selectedAtoms(spec).map(atom => {
            const label = { atom };
            labels.add(label);
            return label;
        })),
        removeLabels: jest.fn(batch => batch.forEach(label => labels.delete(label))),
        setSurfaceMaterialStyle: jest.fn(),
        getSurface: id => surfaceObjects.get(id),
        removeSurface: jest.fn(id => surfaceObjects.delete(id)),
        addSurface: jest.fn(() => {
            surfaceObjects.set(7, {});
            // Symmetry surfaces resolve an array; the promise ID is authoritative.
            return Object.assign(Promise.resolve([19, 23]), { surfid: 7 });
        })
    };
    return { model, viewer, surfaceObjects, labels, externalLabel };
}

function modelRemovalFixture() {
    const makeModel = id => {
        const model = new $3Dmol.GLModel(id);
        model.addAtoms([{ elem: "C", x: id, y: 0, z: 0, bonds: [] }]);
        return model;
    };
    const other = makeModel(0);
    const target = makeModel(1);
    const viewer = Object.assign(Object.create($3Dmol.GLViewer.prototype), {
        models: [other, target], modelGroup: { remove: jest.fn() }, surfaces: {},
        render: jest.fn(), removeSurface: jest.fn(function (id) { delete this.surfaces[id]; })
    });
    return { viewer, target, other, makeModel };
}

describe("UI appearance state", () => {
    let mount;
    beforeEach(() => {
        mount = jest.spyOn(StateManager.prototype, "initiateUI").mockImplementation(function () {
            this.ui = { destroy: jest.fn(), resize: jest.fn() };
            return this.ui;
        });
    });
    afterEach(() => mount.mockRestore());

    test("overlapping appearances restore previous layers and original styles on every frame", () => {
        const { model, viewer } = fixture();
        model.setStyle({}, { line: { color: "blue" } });
        const state = new StateManager(viewer);
        const base = state.addSelection({});
        state.addStyle({ stick: { radius: 0.2 } }, base);
        const carbon = state.addSelection({ elem: "C" });
        state.addStyle({ sphere: { color: "red" } }, carbon);

        const frames = model.getInternalState().frames;
        expect(frames).toHaveLength(2);
        for (const frame of frames) {
            expect(frame[0].style).toEqual({ sphere: { color: "red" } });
            expect(frame[1].style).toEqual({ stick: { radius: 0.2 } });
        }
        state.toggleHide(carbon);
        for (const frame of frames) expect(frame[0].style).toEqual({ stick: { radius: 0.2 } });
        state.removeSelection(base);
        for (const frame of frames) {
            expect(frame[0].style).toEqual({ line: { color: "blue" } });
            expect(frame[1].style).toEqual({ line: { color: "blue" } });
        }
        state.destroy();
    });

    test("editing a selection restores atoms that no longer match", () => {
        const { model, viewer } = fixture();
        const state = new StateManager(viewer);
        const selection = state.addSelection({ elem: "C" });
        state.addStyle({ sphere: { color: "red" } }, selection);
        state.addSelection({ elem: "O" }, selection);
        for (const frame of model.getInternalState().frames) {
            expect(frame[0].style).toEqual({ line: {} });
            expect(frame[1].style).toEqual({ sphere: { color: "red" } });
        }
        state.destroy();
    });

    test("nested batches apply complete appearance layers with one render and notification", () => {
        const { model, viewer } = fixture();
        const state = new StateManager(viewer);
        const notify = jest.fn(); state.subscribe(notify);
        const apply = jest.spyOn(viewer, 'setStyle');
        state.batch(() => {
            state.createSelectionAndStyle({}, { cartoon: {} });
            state.batch(() => {
                const detail = state.addSelection({ elem: 'C' });
                state.addStyle({ stick: { radius: 0.2 } }, detail);
                state.renameSelection(detail, 'Carbon');
                state.refresh();
                expect(apply).not.toHaveBeenCalled();
                expect(viewer.render).not.toHaveBeenCalled();
                expect(notify).not.toHaveBeenCalled();
            });
            expect(apply).not.toHaveBeenCalled();
            expect(viewer.render).not.toHaveBeenCalled();
        });
        expect(model.selectedAtoms({ elem: 'C' })[0].style).toEqual({ stick: { radius: 0.2 } });
        expect(model.selectedAtoms({ elem: 'O' })[0].style).toEqual({ cartoon: {} });
        expect(viewer.render).toHaveBeenCalledTimes(1);
        expect(notify).toHaveBeenCalledTimes(1);
        state.destroy();
    });

    test("batch cleanup flushes completed edits on error and does not leave future edits suspended", () => {
        const { viewer } = fixture();
        const state = new StateManager(viewer);
        const notify = jest.fn(); state.subscribe(notify);
        expect(() => state.batch(() => {
            state.createSelectionAndStyle({}, { stick: {} });
            throw new Error('Interrupted edits');
        })).toThrow('Interrupted edits');
        expect(viewer.render).toHaveBeenCalledTimes(1);
        expect(notify).toHaveBeenCalledTimes(1);
        state.createSelectionAndStyle({ elem: 'C' }, { sphere: {} });
        expect(viewer.render).toHaveBeenCalledTimes(2);
        expect(notify).toHaveBeenCalledTimes(2);
        state.destroy();
    });

    test("additive layers preserve earlier styles and can return to replacing them", () => {
        const { model, viewer } = fixture();
        const state = new StateManager(viewer);
        const base = state.createSelectionAndStyle({}, { stick: { radius: 0.2 } });
        const detail = state.createSelectionAndStyle({ elem: 'C' }, { sphere: { scale: 0.3 } });
        state.setSelectionAdditive(detail, true);
        for (const frame of model.getInternalState().frames) {
            expect(frame[0].style).toEqual({ stick: { radius: 0.2 }, sphere: { scale: 0.3 } });
            expect(frame[1].style).toEqual({ stick: { radius: 0.2 } });
        }
        state.setSelectionAdditive(detail, false);
        expect(model.selectedAtoms({ elem: 'C' })[0].style).toEqual({ sphere: { scale: 0.3 } });
        state.setSelectionAdditive(detail, true);
        state.removeSelection(base);
        expect(model.selectedAtoms({ elem: 'C' })[0].style).toEqual({ line: {}, sphere: { scale: 0.3 } });
        state.destroy();
    });

    test("explicit residue-label styling survives toggles and selection edits without mutating the caller", () => {
        const { viewer } = fixture();
        const state = new StateManager(viewer);
        const id = state.addSelection({ elem: 'C' });
        const style = { fontSize: 14, backgroundOpacity: 0.8, screenOffset: { x: 2, y: 3 } };
        state.setResidueLabels(id, true, style);
        style.screenOffset.x = 50;
        state.setResidueLabels(id, false);
        state.setResidueLabels(id, true);
        state.addSelection({ elem: 'O' }, id);
        expect(viewer.addResLabels).toHaveBeenLastCalledWith({ elem: 'O' }, {
            fontSize: 14, backgroundOpacity: 0.8, screenOffset: { x: 2, y: 3 }
        });
        state.setResidueLabels(id, true, {});
        expect(viewer.addResLabels).toHaveBeenLastCalledWith({ elem: 'O' }, {});
        state.destroy();
    });

    test("view settings notify embeddings and keep an independent readable snapshot", () => {
        const { viewer } = fixture();
        viewer.setBackgroundColor = jest.fn(); viewer.setProjection = jest.fn();
        const onViewChange = jest.fn();
        const state = new StateManager(viewer, { view: { background: 'navy', projection: 'orthographic' }, onViewChange });
        expect(viewer.setBackgroundColor).toHaveBeenLastCalledWith('#000080', 1);
        expect(viewer.setProjection).toHaveBeenLastCalledWith('orthographic');
        const changed = jest.fn(); state.subscribe(changed);
        state.setViewSettings({ backgroundAlpha: 0.5 });
        expect(onViewChange).toHaveBeenCalledWith({ background: '#000080', backgroundAlpha: 0.5, projection: 'orthographic', transparencyMode: 'single', depthPeelLayers: 2 });
        expect(changed).toHaveBeenCalledTimes(1);
        state.getViewSettings().background = '#ff0000';
        expect(state.getViewSettings().background).toBe('#000080');
        expect(() => state.setViewSettings({ backgroundAlpha: -1 })).toThrow();
        state.destroy();
    });

    test.each(['weighted', 'hybrid', 'exact'])("%s transparency starts from the requested viewer mode and roundtrips through view settings", selected => {
        const { viewer } = fixture();
        viewer.setBackgroundColor = jest.fn(); viewer.setProjection = jest.fn();
        let mode = selected;
        viewer.getTransparencyMode = () => mode;
        viewer.getEffectiveTransparencyMode = () => 'single';
        viewer.setTransparencyMode = jest.fn(value => { mode = value; });
        const onViewChange = jest.fn(), state = new StateManager(viewer, { onViewChange });
        expect(state.getViewSettings().transparencyMode).toBe(selected);
        state.setViewSettings({ transparencyMode: 'single' });
        expect(viewer.setTransparencyMode).toHaveBeenLastCalledWith('single');
        expect(onViewChange).toHaveBeenLastCalledWith(expect.objectContaining({ transparencyMode: 'single' }));
        const saved = JSON.parse(JSON.stringify(state.getViewSettings()));
        state.setViewSettings({ transparencyMode: selected });
        state.setViewSettings(saved);
        expect(state.getViewSettings().transparencyMode).toBe('single');
        const calls = viewer.setTransparencyMode.mock.calls.length;
        expect(() => state.setViewSettings({ transparencyMode: 'invalid' })).toThrow();
        expect(viewer.setTransparencyMode).toHaveBeenCalledTimes(calls);
        expect(state.getViewSettings().transparencyMode).toBe('single');
        // External viewer API calls must also survive UI snapshots and unrelated UI edits.
        viewer.setTransparencyMode(selected);
        expect(state.getViewSettings().transparencyMode).toBe(selected);
        state.setViewSettings({ backgroundAlpha: 0.5 });
        expect(state.getViewSettings().transparencyMode).toBe(selected);
        state.destroy();
    });

    test('invalid initial mode leaves an existing UI untouched', () => {
        const { viewer } = fixture();
        viewer.setTransparencyMode = jest.fn();
        const state = new StateManager(viewer);
        const destroy = jest.spyOn(state, 'destroy');
        expect(() => new StateManager(viewer, { view: { transparencyMode: 'invalid' } })).toThrow();
        expect(viewer.ui).toBe(state);
        expect(destroy).not.toHaveBeenCalled();
        expect(viewer.setTransparencyMode).not.toHaveBeenCalled();
        state.destroy();
    });

    test('peel count follows external API changes and survives managed view updates', () => {
        const { viewer } = fixture();
        let layers = 3;
        viewer.getDepthPeelLayers = () => layers;
        viewer.setDepthPeelLayers = jest.fn(value => { layers = value; });
        viewer.setBackgroundColor = jest.fn(); viewer.setProjection = jest.fn();
        const state = new StateManager(viewer);
        expect(state.getViewSettings().depthPeelLayers).toBe(3);
        state.setViewSettings({ depthPeelLayers: 7 });
        expect(viewer.setDepthPeelLayers).toHaveBeenLastCalledWith(7);
        const saved = JSON.parse(JSON.stringify(state.getViewSettings()));
        viewer.setDepthPeelLayers(11);
        state.setViewSettings({ backgroundAlpha: 0.5 });
        expect(state.getViewSettings().depthPeelLayers).toBe(11);
        state.setViewSettings(saved);
        expect(layers).toBe(7);
        state.destroy();
    });

    test.each([0, -1, 1.5, NaN, Infinity, '8', null, Number.MAX_SAFE_INTEGER + 1])('invalid UI peel count %j rejects before changing view or replacing controls', layers => {
        const { viewer } = fixture();
        viewer.setDepthPeelLayers = jest.fn(); viewer.setTransparencyMode = jest.fn();
        const state = new StateManager(viewer);
        const destroy = jest.spyOn(state, 'destroy');
        expect(() => state.setViewSettings({ transparencyMode: 'hybrid', depthPeelLayers: layers })).toThrow();
        expect(() => new StateManager(viewer, { view: { depthPeelLayers: layers } })).toThrow();
        expect(viewer.ui).toBe(state);
        expect(destroy).not.toHaveBeenCalled();
        expect(viewer.setDepthPeelLayers).not.toHaveBeenCalled();
        expect(viewer.setTransparencyMode).not.toHaveBeenCalled();
        state.destroy();
    });

    test("static residue labels remember their creation frame until they are recreated", () => {
        const { viewer } = fixture();
        let frame = 2;
        viewer.getFrame = () => frame;
        const state = new StateManager(viewer);
        const id = state.addSelection({ elem: 'C' });
        state.setResidueLabels(id, true);
        expect(state.selections.get(id).labelFrame).toBe(2);
        frame = 5;
        state.addStyle({ stick: {} }, id);
        state.setResidueLabels(id, true);
        expect(viewer.addResLabels).toHaveBeenCalledTimes(1);
        expect(state.selections.get(id).labelFrame).toBe(2);
        state.setResidueLabels(id, false);
        frame = 4;
        state.setResidueLabels(id, true);
        expect(viewer.addResLabels).toHaveBeenCalledTimes(2);
        expect(state.selections.get(id).labelFrame).toBe(4);
        state.destroy();
    });

    test("surface snapshots remember the calculation frame rather than the completion frame", async () => {
        const { viewer, surfaceObjects } = fixture();
        let frame = 3, finish;
        viewer.getFrame = () => frame;
        viewer.addSurface = jest.fn(() => {
            surfaceObjects.set(8, {});
            return Object.assign(new Promise(resolve => { finish = resolve; }), { surfid: 8 });
        });
        const state = new StateManager(viewer);
        const pending = state.addSurface(1, {}, {});
        frame = 5; finish(8);
        const id = await pending;
        expect(state.surfaces.get(id).frame).toBe(3);
        state.destroy();
    });

    test("renaming trims text and keeps atom and representation settings intact", () => {
        const { model, viewer } = fixture();
        const state = new StateManager(viewer);
        const id = state.addSelection({ elem: "C" });
        state.addStyle({ stick: { radius: 0.3 } }, id);
        expect(state.renameSelection(id, "  Binding site  ")).toBe("Binding site");
        expect(state.renameSelection(id, "  ")).toBe("Binding site");
        expect(state.selections.get(id).spec).toEqual({ elem: "C" });
        expect(model.selectedAtoms({ elem: "C" })[0].style).toEqual({ stick: { radius: 0.3 } });
        state.destroy();
    });

    test("one selection visibility setting enables all its representations on every frame", () => {
        const { model, viewer } = fixture();
        const state = new StateManager(viewer);
        const id = state.addSelection({});
        const stick = state.addStyle({ stick: { radius: 0.2 } }, id);
        state.addStyle({ sphere: { scale: 0.3 } }, id);
        state.toggleHideStyle(id, stick);
        state.setSelectionVisible(id, true);
        for (const frame of model.getInternalState().frames) {
            expect(frame[0].style).toEqual({ stick: { radius: 0.2 }, sphere: { scale: 0.3 } });
        }
        state.setSelectionVisible(id, false);
        for (const frame of model.getInternalState().frames) expect(frame[0].style).toEqual({ line: {} });
        state.setSelectionVisible(id, true);
        for (const frame of model.getInternalState().frames) {
            expect(frame[0].style).toEqual({ stick: { radius: 0.2 }, sphere: { scale: 0.3 } });
        }
        state.destroy();
    });

    test("residue-label toggles avoid duplicates and keep labels scoped to their selection", () => {
        const { viewer, labels, externalLabel } = fixture();
        const state = new StateManager(viewer);
        const carbon = state.addSelection({ elem: "C" });
        const oxygen = state.addSelection({ elem: "O" });
        state.setResidueLabels(carbon, true);
        const carbonLabel = viewer.addResLabels.mock.results[0].value[0];
        state.setResidueLabels(carbon, true);
        expect(viewer.addResLabels).toHaveBeenCalledTimes(1);
        state.setResidueLabels(oxygen, true);
        const oxygenLabel = viewer.addResLabels.mock.results[1].value[0];
        expect(labels).toEqual(new Set([externalLabel, carbonLabel, oxygenLabel]));

        state.setSelectionVisible(carbon, false);
        expect(state.selections.get(carbon).labelsEnabled).toBe(true);
        expect(labels).toEqual(new Set([externalLabel, oxygenLabel]));
        state.setSelectionVisible(carbon, true);
        expect(viewer.addResLabels).toHaveBeenCalledTimes(3);
        state.setResidueLabels(carbon, false);
        expect(labels).toEqual(new Set([externalLabel, oxygenLabel]));
        state.removeSelection(oxygen);
        expect(labels).toEqual(new Set([externalLabel]));
        state.setResidueLabels(carbon, true);
        state.destroy();
        expect(labels).toEqual(new Set([externalLabel]));
        expect(viewer.removeLabels.mock.calls.flatMap(([batch]) => batch)).not.toContain(externalLabel);
    });

    test("clearing many residue labels draws once and preserves other selections and host labels", () => {
        const { viewer } = fixture();
        const makeLabel = () => ({ sprite: {}, dispose: jest.fn() });
        const hostLabel = makeLabel();
        const owned = Array.from({ length: 500 }, makeLabel);
        const otherSelectionLabels = [makeLabel(), makeLabel()];
        const viewerLabels = [hostLabel];
        Object.assign(viewer, {
            labels: viewerLabels,
            modelGroup: { remove: jest.fn() },
            show: jest.fn(),
            removeLabels: $3Dmol.GLViewer.prototype.removeLabels,
            render: jest.fn(function () { this.show(); })
        });
        viewer.addResLabels.mockImplementationOnce(() => {
            viewerLabels.push(...owned);
            return owned;
        }).mockImplementationOnce(() => {
            viewerLabels.push(...otherSelectionLabels);
            return otherSelectionLabels;
        });
        const state = new StateManager(viewer);
        const first = state.addSelection({ elem: "C" });
        const second = state.addSelection({ elem: "O" });
        state.setResidueLabels(first, true);
        state.setResidueLabels(second, true);
        viewer.show.mockClear();
        viewer.render.mockClear();

        state.setResidueLabels(first, false);

        expect(viewer.show).toHaveBeenCalledTimes(1);
        expect(viewer.render).not.toHaveBeenCalled();
        expect(viewer.labels).toBe(viewerLabels);
        expect(viewerLabels).toEqual([hostLabel, ...otherSelectionLabels]);
        for (const label of owned) {
            expect(label.dispose).toHaveBeenCalledTimes(1);
            expect(viewer.modelGroup.remove).toHaveBeenCalledWith(label.sprite);
        }
        expect(hostLabel.dispose).not.toHaveBeenCalled();
        otherSelectionLabels.forEach(label => expect(label.dispose).not.toHaveBeenCalled());
        state.destroy();
        expect(viewerLabels).toEqual([hostLabel]);
    });

    test("enabled residue labels follow selection edits and wait until a hidden selection is shown", () => {
        const { viewer, labels, externalLabel } = fixture();
        const state = new StateManager(viewer);
        const id = state.addSelection({ elem: "C" });
        state.setSelectionVisible(id, false);
        state.setResidueLabels(id, true);
        expect(viewer.addResLabels).not.toHaveBeenCalled();
        state.setSelectionVisible(id, true);
        const original = viewer.addResLabels.mock.results[0].value[0];
        state.addSelection({ elem: "O" }, id);
        expect(viewer.removeLabels).toHaveBeenCalledWith([original]);
        expect(viewer.addResLabels).toHaveBeenLastCalledWith({ elem: "O" }, expect.any(Object));
        expect(labels.has(original)).toBe(false);
        state.destroy();
        expect(labels).toEqual(new Set([externalLabel]));
    });

    test("surface color-scheme edits preserve material settings and clear conflicting color modes", async () => {
        const { viewer } = fixture();
        const state = new StateManager(viewer);
        const id = await state.addSurface(1, { opacity: 0.55, wireframe: true, color: "red" }, {});
        state.updateSurface(id, { colorscheme: "greenCarbon" });
        expect(viewer.setSurfaceMaterialStyle).toHaveBeenLastCalledWith(7, {
            opacity: 0.55, wireframe: true, colorscheme: "greenCarbon"
        });
        expect(state.surfaces.get(id).style).toEqual({ opacity: 0.55, wireframe: true, colorscheme: "greenCarbon" });
        state.updateSurface(id, { color: "#000066" });
        expect(viewer.setSurfaceMaterialStyle).toHaveBeenLastCalledWith(7, {
            opacity: 0.55, wireframe: true, color: "#000066"
        });
        expect(viewer.addSurface).toHaveBeenCalledTimes(1);
        state.destroy();
    });

    test("styles applied by an embedding before the first UI edit become the baseline", () => {
        const { model, viewer } = fixture();
        const state = new StateManager(viewer);
        model.setStyle({}, { sphere: { color: "orange" } });
        const selection = state.addSelection({ elem: "C" });
        state.addStyle({ stick: {} }, selection);
        state.removeSelection(selection);
        for (const frame of model.getInternalState().frames) {
            expect(frame[0].style).toEqual({ sphere: { color: "orange" } });
            expect(frame[1].style).toEqual({ sphere: { color: "orange" } });
        }
        state.destroy();
    });

    test("trajectory frames added after a UI appearance restore the original baseline", () => {
        const { model, viewer } = fixture();
        const state = new StateManager(viewer);
        const selection = state.addSelection({});
        state.addStyle({ sphere: { color: "red" } }, selection);
        model.setCoordinates([[[0, 0, 0], [1, 0, 0]], [[0, 2, 0], [1, 2, 0]]], "array");
        state.removeSelection(selection);
        for (const frame of model.getInternalState().frames) {
            expect(frame[0].style).toEqual({ line: {} });
            expect(frame[1].style).toEqual({ line: {} });
        }
        state.destroy();
    });

    test("tracks the actual surface ID for symmetry-expanded surface results", async () => {
        const { viewer } = fixture();
        const state = new StateManager(viewer);
        const id = await state.addSurface(1, { opacity: 0.5 }, {});
        expect(state.surfaces.get(id).surfaceId).toBe(7);
        state.removeSurface(id);
        expect(viewer.removeSurface).toHaveBeenCalledWith(7);
        expect(state.surfaces.size).toBe(0);
        state.destroy();
    });

    test("surface display and calculation selections are independent snapshots", async () => {
        const { viewer } = fixture();
        const state = new StateManager(viewer);
        const shown = { elem: ["C"] };
        const calculation = { elem: ["C", "O"] };
        const pending = state.addSurface(1, { opacity: 0.5 }, shown, "Carbon surface", calculation);
        shown.elem.push("O");
        calculation.elem.splice(0, 1);
        const id = await pending;

        expect(viewer.addSurface).toHaveBeenCalledWith(1, { opacity: 0.5 },
            { elem: ["C"] }, { elem: ["C", "O"] });
        expect(state.surfaces.get(id)).toMatchObject({
            name: "Carbon surface", spec: { elem: ["C"] }, calculationSpec: { elem: ["C", "O"] }
        });
        state.destroy();
    });

    test("surface calculation defaults to shown atoms and preserves explicit All atoms", async () => {
        const { viewer } = fixture();
        const state = new StateManager(viewer);
        const shown = { elem: "C" };
        const defaultId = await state.addSurface(1, {}, shown);
        expect(viewer.addSurface).toHaveBeenLastCalledWith(1, {}, shown, shown);
        expect(state.surfaces.get(defaultId).calculationSpec).toEqual(shown);
        expect(state.surfaces.get(defaultId).calculationSpec).not.toBe(state.surfaces.get(defaultId).spec);

        const allId = await state.addSurface(1, {}, shown, "Carbon in molecule", {});
        expect(viewer.addSurface).toHaveBeenLastCalledWith(1, {}, shown, {});
        expect(state.surfaces.get(allId).calculationSpec).toEqual({});
        state.destroy();
    });

    test.each([
        [{ elem: "N" }, {}, "Select atoms before creating a surface"],
        [{ elem: "C" }, { elem: "N" }, "Select atoms to calculate the surface"],
        [{}, { elem: "C" }, "Calculation atoms must include all shown atoms"],
        [{ elem: "C" }, { elem: "O" }, "Calculation atoms must include all shown atoms"]
    ])("rejects invalid surface selections before starting a calculation: %j, %j", async (shown, calculation, message) => {
        const { viewer } = fixture();
        const state = new StateManager(viewer);
        await expect(state.addSurface(1, {}, shown, "Invalid surface", calculation)).rejects.toThrow(message);
        expect(viewer.addSurface).not.toHaveBeenCalled();
        expect(state.surfaces.size).toBe(0);
        state.destroy();
    });

    test("calculation containment distinguishes atoms with the same index in different models", async () => {
        const { viewer, target, other } = modelRemovalFixture();
        viewer.addSurface = jest.fn();
        const state = new StateManager(viewer);
        expect(target.selectedAtoms({})[0].index).toBe(other.selectedAtoms({})[0].index);
        await expect(state.addSurface(1, {}, { model: other }, "Invalid surface", { model: target }))
            .rejects.toThrow("Calculation atoms must include all shown atoms");
        expect(viewer.addSurface).not.toHaveBeenCalled();
        state.destroy();
    });

    test.each(["loadSurface", "createSurface"])("%s preserves imported calculation selections and explicit overrides", method => {
        const { viewer, surfaceObjects } = fixture();
        const state = new StateManager(viewer);
        const calculation = { elem: ["C", "O"] };
        surfaceObjects.set(7, { allsel: calculation });
        const inferred = state[method](1, { elem: "C" }, {}, 7);
        const overridden = state[method](1, { elem: "C" }, {}, 7, {});
        surfaceObjects.set(8, {});
        const fallback = state[method](1, { elem: "O" }, {}, 8);
        calculation.elem.splice(0, 1);

        expect(state.surfaces.get(inferred).calculationSpec).toEqual({ elem: ["C", "O"] });
        expect(state.surfaces.get(overridden).calculationSpec).toEqual({});
        expect(state.surfaces.get(fallback).calculationSpec).toEqual({ elem: "O" });
        state.destroy();
    });

    test("surfaces finishing after destruction are removed and failures propagate", async () => {
        const { viewer, surfaceObjects } = fixture();
        let resolve;
        viewer.addSurface.mockImplementation(() => {
            surfaceObjects.set(9, {});
            return Object.assign(new Promise(done => { resolve = done; }), { surfid: 9 });
        });
        const state = new StateManager(viewer);
        const pending = state.addSurface(1, {}, {});
        state.destroy();
        resolve(9);
        await expect(pending).rejects.toThrow("closed");
        expect(viewer.removeSurface).toHaveBeenCalledWith(9);
    });

    test("surface computation failures clean up the partial surface and remain visible to the caller", async () => {
        const { viewer, surfaceObjects } = fixture();
        viewer.addSurface.mockImplementation(() => {
            surfaceObjects.set(8, {});
            return Object.assign(Promise.reject(new Error("Surface calculation failed")), { surfid: 8 });
        });
        const state = new StateManager(viewer);
        await expect(state.addSurface(1, {}, {})).rejects.toThrow("Surface calculation failed");
        expect(viewer.removeSurface).toHaveBeenCalledWith(8);
        expect(state.surfaces.size).toBe(0);
        state.destroy();
    });

    test.each(['destroyed', 'failed', 'replaced'])("stale %s surface work cannot remove a new surface that reused its ID", async outcome => {
        const { viewer, surfaceObjects } = fixture();
        let finish, fail;
        viewer.addSurface.mockImplementation(() => {
            surfaceObjects.set(9, { owner: 'old' });
            return Object.assign(new Promise((resolve, reject) => { finish = resolve; fail = reject; }), { surfid: 9 });
        });
        const state = new StateManager(viewer);
        const pending = state.addSurface(1, {}, {});
        if (outcome === 'destroyed') state.destroy();
        surfaceObjects.clear();
        const replacement = { owner: 'new' };
        surfaceObjects.set(9, replacement);
        if (outcome === 'failed') fail(new Error('Old calculation failed'));
        else finish(9);
        await expect(pending).rejects.toThrow(outcome === 'destroyed' ? 'closed'
            : outcome === 'failed' ? 'Old calculation failed' : 'removed before it finished');
        expect(viewer.getSurface(9)).toBe(replacement);
        expect(viewer.removeSurface).not.toHaveBeenCalled();
        expect(state.surfaces.size).toBe(0);
        state.destroy();
    });

    test("finishing stale work retains tracking for a newer pending surface using the same ID", async () => {
        const { viewer, target, other } = modelRemovalFixture();
        const completions = [];
        viewer.addSurface = () => {
            viewer.surfaces[44] = [];
            return Object.assign(new Promise(resolve => completions.push(resolve)), { surfid: 44 });
        };
        const state = new StateManager(viewer);
        const old = state.addSurface(1, {}, { model: other });
        const current = state.addSurface(1, {}, { model: target });
        completions[0](44);
        await expect(old).rejects.toThrow('removed before it finished');
        state.removeModel(target);
        expect(viewer.getSurface(44)).toBeUndefined();
        completions[1](44);
        await expect(current).rejects.toThrow('model used by this surface was removed');
        state.destroy();
    });

    test("destroy releases subscriptions and repeated installation disposes the old UI", () => {
        const { viewer } = fixture();
        const first = new StateManager(viewer);
        const listener = jest.fn();
        const unsubscribe = first.subscribe(listener);
        first.refresh();
        expect(listener).toHaveBeenCalledTimes(1);
        unsubscribe();
        first.refresh();
        expect(listener).toHaveBeenCalledTimes(1);
        const second = new StateManager(viewer);
        expect(first.ui.destroy).toHaveBeenCalledTimes(1);
        expect(viewer.ui).toBe(second);
        second.destroy();
        second.destroy();
        expect(second.ui.destroy).toHaveBeenCalledTimes(1);
        expect(viewer.ui).toBeUndefined();
    });

    test("removing a model prunes direct and nested references before its ID can be reused", () => {
        const { viewer, target, other, makeModel } = modelRemovalFixture();
        const state = new StateManager(viewer);
        const retained = [state.addSelection({}), state.addSelection({ model: other })];
        const affected = [
            { model: 1 }, { model: target }, { model: [0, 1] }, { model: -1 },
            { and: [{ model: 1 }] }, { or: [{ model: target }] },
            { not: { model: 1 } }, { within: { distance: 5, sel: { model: target } } },
            { and: [{ or: [{ within: { distance: 5, sel: { not: { model: 1 } } } }] }] }
        ].map(spec => state.addSelection(spec));
        state.addStyle({ sphere: { color: "red" } }, affected[2]);
        state.modelTitles.set(1, "Deleted molecule");
        expect(other.selectedAtoms({})[0].style).toEqual({ sphere: { color: "red" } });

        state.removeModel(target);
        expect(state.getSelectionList()).toEqual(retained);
        expect(state.modelTitles.has(1)).toBe(false);
        expect(viewer.getNextModelId()).toBe(1);
        expect(other.selectedAtoms({})[0].style).toEqual({ line: {} });

        const replacement = makeModel(1);
        viewer.models.push(replacement);
        state.toggleHide(retained[0]);
        expect(replacement.selectedAtoms({})[0].style).toEqual({ line: {} });
        state.destroy();
    });

    test("model removal discards shared/dependent surfaces and preserves other-model surfaces", () => {
        const { viewer, target } = modelRemovalFixture();
        const state = new StateManager(viewer);
        viewer.surfaces = { 41: [], 42: [], 43: [] };
        state.loadSurface(1, {}, {}, 41);
        state.loadSurface(1, { model: 1 }, {}, 42);
        const retained = state.loadSurface(1, { model: 0 }, {}, 43);
        state.removeModel(target);
        expect(viewer.removeSurface).toHaveBeenCalledWith(41);
        expect(viewer.removeSurface).toHaveBeenCalledWith(42);
        expect(viewer.removeSurface).not.toHaveBeenCalledWith(43);
        expect(Array.from(state.surfaces.keys())).toEqual([retained]);
        state.destroy();
    });

    test("model removal discards surfaces that only use the model for calculation", () => {
        const { viewer, target } = modelRemovalFixture();
        const state = new StateManager(viewer);
        viewer.surfaces = { 41: [], 42: [], 43: [] };
        state.loadSurface(1, { model: 0 }, {}, 41, { model: [0, 1] });
        state.loadSurface(1, { model: 0 }, {}, 42, {});
        const retained = state.loadSurface(1, { model: 0 }, {}, 43, { model: 0 });
        state.removeModel(target);
        expect(viewer.removeSurface).toHaveBeenCalledWith(41);
        expect(viewer.removeSurface).toHaveBeenCalledWith(42);
        expect(viewer.removeSurface).not.toHaveBeenCalledWith(43);
        expect(Array.from(state.surfaces.keys())).toEqual([retained]);
        state.destroy();
    });

    test("a pending surface is discarded when a calculation-only model is removed", async () => {
        const { viewer, target, other } = modelRemovalFixture();
        let finish;
        viewer.addSurface = () => {
            viewer.surfaces[44] = [];
            return Object.assign(new Promise(resolve => { finish = resolve; }), { surfid: 44 });
        };
        const state = new StateManager(viewer);
        const pending = state.addSurface(1, {}, { model: other }, "Context surface", { model: [other, target] });
        state.removeModel(target);
        expect(viewer.getModel(0)).toBe(other);
        expect(viewer.getSurface(44)).toBeUndefined();
        finish(44);
        await expect(pending).rejects.toThrow("model used by this surface was removed");
        expect(state.surfaces.size).toBe(0);
        state.destroy();
    });

    test("a surface finishing after its model is removed cannot reappear", async () => {
        const { viewer, target } = modelRemovalFixture();
        let finish;
        viewer.addSurface = () => {
            viewer.surfaces[44] = [];
            return Object.assign(new Promise(resolve => { finish = resolve; }), { surfid: 44 });
        };
        const state = new StateManager(viewer);
        const pending = state.addSurface(1, {}, { model: target });
        state.removeModel(target);
        expect(viewer.getSurface(44)).toBeUndefined();
        finish(44);
        await expect(pending).rejects.toThrow("model used by this surface was removed");
        expect(state.surfaces.size).toBe(0);
        state.destroy();
    });
});

describe("viewer trajectory state", () => {
    function viewer(models = [], shapes = [], labels = []) {
        return Object.assign(Object.create($3Dmol.GLViewer.prototype), {
            models, shapes, labels, viewer_frame: 0
        });
    }

    function modelWithFrames(count, id = 0) {
        const model = new $3Dmol.GLModel(id);
        model.addMolData(Array.from({ length: count }, (_, frame) => `1\nframe ${frame}\nC 0 ${frame} 0\n`).join(''), "xyz", {
            multimodel: true, frames: true
        });
        return model;
    }

    test("setFrame updates immediately while its promise waits for models and propagates failures", async () => {
        let finish;
        const model = { getNumFrames: () => 3, setFrame: jest.fn(() => new Promise(resolve => { finish = resolve; })) };
        const instance = viewer([model]);
        const pending = instance.setFrame(2);
        expect(instance.getFrame()).toBe(2);
        finish();
        await expect(pending).resolves.toBeUndefined();
        expect(instance.getFrame()).toBe(2);
        model.setFrame.mockRejectedValue(new Error("Frame unavailable"));
        await expect(instance.setFrame(1)).rejects.toThrow("Frame unavailable");
        expect(instance.getFrame()).toBe(1);
    });

    test.each([[50, 2], [-2, 1], [1.5, 1]])("resolves viewer frame %s before updating models and skips removed models", async (frame, expected) => {
        const model = { getNumFrames: () => 3, setFrame: jest.fn(() => Promise.resolve()) };
        const instance = viewer([undefined, model]);
        const pending = instance.setFrame(frame);
        expect(instance.getFrame()).toBe(expected);
        expect(model.setFrame).toHaveBeenCalledWith(expected, {});
        await expect(pending).resolves.toBeUndefined();
    });

    test("fast frame updates preserve geometry after wrapping and fall back when replay is unavailable", async () => {
        const model = modelWithFrames(3);
        const instance = viewer([undefined, model]);
        const geometry = {};
        model.molObj = geometry;
        const replay = jest.spyOn(model, "syncAtomPositions").mockReturnValue(true);

        const pending = instance.setFrame(-1, { fast: true });
        expect(instance.getFrame()).toBe(2);
        expect(model.selectedAtoms({})[0].y).toBe(2);
        expect(replay).toHaveBeenCalledTimes(1);
        expect(model.molObj).toBe(geometry);
        await expect(pending).resolves.toBeUndefined();

        replay.mockReturnValue(false);
        await instance.setFrame(-2, { fast: true });
        expect(model.selectedAtoms({})[0].y).toBe(1);
        expect(replay).toHaveBeenCalledTimes(2);
        expect(model.molObj).toBeNull();

        replay.mockClear();
        model.molObj = geometry;
        await instance.setFrame(0);
        expect(replay).not.toHaveBeenCalled();
        expect(model.molObj).toBeNull();
    });

    test.each([
        [undefined, 0, false],
        [{ fast: true, loop: "forward" }, 0, true],
        [{ fast: true, loop: "backward" }, 2, true],
        [{ fast: true, loop: "backAndForth" }, 0, true]
    ])("animate(%j) forwards frame options", async (options, frame, fast) => {
        jest.useFakeTimers();
        const instance = Object.assign(viewer([modelWithFrames(3)]), {
            animated: 0, animationTimers: new Set(),
            render: jest.fn(), getCanvas: () => ({ isConnected: true })
        });
        const setFrame = jest.spyOn(instance, "setFrame");
        try {
            expect(instance.animate(options)).toBe(instance);
            await jest.advanceTimersByTimeAsync(0);
            expect(setFrame).toHaveBeenCalledWith(frame, { fast });
            expect(instance.getFrame()).toBe(frame);
            expect(instance.render).toHaveBeenCalledTimes(1);
        } finally {
            instance.stopAnimate();
            jest.useRealTimers();
        }
    });

    test.each([
        [-1, 2, 0], [-2, 1, 1], [-3, 0, 0], [-4, 2, 0],
        [0, 0, 0], [1, 1, 1], [3, 0, 0], [4, 1, 1],
        [1.9, 1, 1], [-1.9, 2, 0], [NaN, 0, 0], [Infinity, 0, 0], [-Infinity, 0, 0]
    ])("frame %s immediately renders one wrapped overlay and each model's wrapped coordinates", async (frame, expected, shorterExpected) => {
        const model = modelWithFrames(2);
        const longer = modelWithFrames(3, 1);
        model.globj = jest.fn();
        longer.globj = jest.fn();
        const shapes = [0, 1, 2].map(frame => ({ frame, globj: jest.fn(), removegl: jest.fn() }));
        const labels = [0, 1, 2].map(frame => ({ frame, sprite: {} }));
        const visible = new Set();
        const instance = Object.assign(viewer([undefined, model, longer], shapes, labels), {
            renderer: { setViewport: jest.fn(), supportedExtensions: () => ({}) },
            updateClickables: jest.fn(), getView: jest.fn(), setView: jest.fn(), surfaces: {},
            modelGroup: { add: sprite => visible.add(sprite), remove: sprite => visible.delete(sprite) }
        });

        const pending = instance.setFrame(frame);
        instance.render();
        expect(instance.getFrame()).toBe(expected);
        expect(model.selectedAtoms({})[0].y).toBe(shorterExpected);
        expect(longer.selectedAtoms({})[0].y).toBe(expected);
        for (const shape of shapes) {
            expect(shape.globj).toHaveBeenCalledTimes(shape.frame === expected ? 1 : 0);
            expect(shape.removegl).toHaveBeenCalledTimes(shape.frame === expected ? 0 : 1);
        }
        expect([...visible]).toEqual([labels[expected].sprite]);
        await pending;
        expect(instance.getFrame()).toBe(expected);
    });

    test("negative viewer frames and replayed getFrame values preserve a shared timeline across model lengths", async () => {
        const shorter = modelWithFrames(3);
        const longer = modelWithFrames(5, 1);
        const instance = viewer([shorter, longer]);
        const coordinates = () => [shorter, longer].map(model => model.selectedAtoms({})[0].y);
        await instance.setFrame(-1);
        expect(instance.getFrame()).toBe(4);
        expect(coordinates()).toEqual([1, 4]);
        const savedFrame = instance.getFrame();
        const savedCoordinates = coordinates();
        await instance.setFrame(0);
        await instance.setFrame(instance.getNumFrames() - 1);
        expect(coordinates()).toEqual(savedCoordinates);
        await instance.setFrame(savedFrame);
        expect(instance.getFrame()).toBe(savedFrame);
        expect(coordinates()).toEqual(savedCoordinates);
    });

    test.each([[-1, 3], [-2, 2], [-4, 0], [-5, 3], [4, 0], [5, 1]])("direct model frame %s wraps to %s", async (frame, expected) => {
        const model = modelWithFrames(4);
        const pending = model.setFrame(frame);
        expect(model.selectedAtoms({})[0].y).toBe(expected);
        await expect(pending).resolves.toBeUndefined();
    });

    describe("remote trajectory frames", () => {
        const url = "https://trajectory.example";
        const path = "data/md.xtc";
        let model, instance, fetchMock;

        beforeEach(async () => {
            fetchMock = jest.spyOn(global, "fetch").mockImplementation(async request => {
                if (request === `${url}/traj/numframes/${path}`) {
                    return { ok: true, text: async () => "50\n" };
                }
                const match = request.match(/\/traj\/frame\/(\d+)\//);
                if (!match) throw new Error(`Unexpected trajectory request: ${request}`);
                const buffer = new ArrayBuffer(44 + 3 * Float32Array.BYTES_PER_ELEMENT);
                new Float32Array(buffer, 44).set([Number(match[1]), 0, 0]);
                return { ok: true, arrayBuffer: async () => buffer };
            });
            model = new $3Dmol.GLModel(0);
            model.addAtoms([{ elem: "C", x: -1, y: 0, z: 0, bonds: [] }]);
            await model.setCoordinatesFromURL(url, path);
            instance = viewer([model]);
        });

        afterEach(() => fetchMock.mockRestore());

        test("exposes the server's text frame count as a number", () => {
            expect(model.getNumFrames()).toBe(50);
            expect(instance.getNumFrames()).toBe(50);
            expect(model.selectedAtoms({})[0].x).toBe(0);
        });

        test.each(["model", "viewer"])("%s requests the selected remote frame and wraps indices numerically", async target => {
            for (const [requested, expected] of [[10, 10], [20, 20], [30, 30], [40, 40], [-1, 49], [-51, 49], [50, 0], [60, 10]]) {
                await (target === "model" ? model : instance).setFrame(requested);
                expect(fetchMock).toHaveBeenLastCalledWith(`${url}/traj/frame/${expected}/${path}`, {
                    method: "POST", body: undefined
                });
                expect(model.selectedAtoms({})[0].x).toBe(expected);
                if (target === "viewer") expect(instance.getFrame()).toBe(expected);
            }
        });

        test("animation advances a remote trajectory in steps of ten", async () => {
            jest.useFakeTimers();
            const renderedFrames = [];
            Object.assign(instance, {
                animated: 0, animationTimers: new Set(),
                render: () => renderedFrames.push(model.selectedAtoms({})[0].x),
                getCanvas: () => ({ isConnected: true })
            });
            try {
                instance.animate({ loop: "forward", reps: 1, step: 10 });
                await jest.advanceTimersByTimeAsync(500);
                expect(renderedFrames).toEqual([0, 10, 20, 30, 40]);
                expect(instance.getFrame()).toBe(40);
                expect(instance.isAnimated()).toBe(false);
            } finally {
                instance.stopAnimate();
                jest.useRealTimers();
            }
        });
    });

    test("counts shape and label frames in sparse scenes, including frame zero", () => {
        expect(viewer([], [undefined, { frame: 0 }]).getNumFrames()).toBe(1);
        expect(viewer([undefined], [undefined, { frame: 2 }], [undefined, { frame: 4 }]).getNumFrames()).toBe(5);
    });

    test("selections referring to removed or missing models are empty", () => {
        const instance = viewer([undefined]);
        expect(instance.selectedAtoms({ model: 99 })).toEqual([]);
        expect(instance.selectedAtoms({ model: [0, 99] })).toEqual([]);
    });

    test.each([-2, 0, 7])("frame %s keeps empty scenes at zero and empty model atoms intact", async frame => {
        const model = new $3Dmol.GLModel(0);
        const empty = viewer();
        const instance = viewer([undefined, model]);
        const pending = instance.setFrame(frame);
        expect(instance.getFrame()).toBe(0);
        await expect(pending).resolves.toBeUndefined();
        await expect(empty.setFrame(frame)).resolves.toBeUndefined();
        expect(empty.getFrame()).toBe(0);
        expect(model.getInternalState().atoms).toEqual([]);
    });
});


describe("batch label removal", () => {
    const makeLabel = () => ({ sprite: {}, dispose: jest.fn() });
    const makeViewer = labels => Object.assign(Object.create($3Dmol.GLViewer.prototype), {
        labels, modelGroup: { remove: jest.fn() }, show: jest.fn()
    });

    test("removes only requested labels once, preserving order, shared array and caller list", () => {
        const labels = Array.from({ length: 1000 }, makeLabel);
        const original = [...labels];
        const viewer = makeViewer(labels);
        const foreign = makeLabel();
        const requested = [original[990], original[2], original[600], original[2], foreign];
        const snapshot = [...requested];
        // A batch must not call the single-label operation repeatedly.
        viewer.removeLabel = jest.fn(() => { throw new Error("Unexpected single removal"); });
        const splice = jest.spyOn(labels, "splice");
        expect(viewer.removeLabels(requested)).toBe(viewer);
        expect(viewer.labels).toBe(labels);
        expect([...labels]).toEqual(original.filter(label => !snapshot.includes(label)));
        expect(requested).toEqual(snapshot);
        expect(splice).not.toHaveBeenCalled();
        expect(viewer.removeLabel).not.toHaveBeenCalled();
        expect(viewer.show).toHaveBeenCalledTimes(1);
        expect(viewer.modelGroup.remove).toHaveBeenCalledTimes(3);
        for (const label of original) expect(label.dispose).toHaveBeenCalledTimes(snapshot.includes(label) ? 1 : 0);
        expect(foreign.dispose).not.toHaveBeenCalled();
        splice.mockRestore();
    });

    test("empty, unknown and already removed labels do not redraw or dispose twice", () => {
        const label = makeLabel();
        const foreign = makeLabel();
        const viewer = makeViewer([label]);
        viewer.removeLabels([]);
        viewer.removeLabels([foreign]);
        expect(viewer.show).not.toHaveBeenCalled();
        viewer.removeLabels([label, label]);
        viewer.removeLabels([label]);
        expect(viewer.show).toHaveBeenCalledTimes(1);
        expect(label.dispose).toHaveBeenCalledTimes(1);
        expect(foreign.dispose).not.toHaveBeenCalled();
    });

    test("supports the viewer label array itself as input", () => {
        const labels = Array.from({ length: 3 }, makeLabel);
        const original = [...labels];
        const viewer = makeViewer(labels);
        viewer.removeLabels(labels);
        expect(viewer.labels).toBe(labels);
        expect(labels).toEqual([]);
        original.forEach(label => expect(label.dispose).toHaveBeenCalledTimes(1));
        expect(viewer.show).toHaveBeenCalledTimes(1);
    });

    test("single-label removal delegates and continues to display immediately", () => {
        const label = makeLabel();
        const viewer = makeViewer([label]);
        const batch = jest.spyOn(viewer, "removeLabels");
        expect(viewer.removeLabel(label)).toBe(viewer);
        expect(batch).toHaveBeenCalledWith([label]);
        expect(viewer.labels).toEqual([]);
        expect(viewer.modelGroup.remove).toHaveBeenCalledWith(label.sprite);
        expect(label.dispose).toHaveBeenCalledTimes(1);
        expect(viewer.show).toHaveBeenCalledTimes(1);
    });
});
