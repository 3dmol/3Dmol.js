global.URL.createObjectURL = function () {};
const M = require('../../build/3Dmol.js');

let viewers, containers, setup;
beforeEach(() => {
    jest.useFakeTimers(); viewers = []; containers = [];
    setup = jest.spyOn(M.GLViewer.prototype, 'setupRenderer').mockImplementation(function () {
        const canvas = document.createElement('canvas');
        this.renderer = {
            domElement: canvas, getCanvas: () => canvas, getAspect: () => 1,
            getXRatio: () => 1, getYRatio: () => 1, setSize() {},
            setClearColorHex() {}, dispose() {}
        };
    });
});
afterEach(() => {
    viewers.forEach(v => v.destroy()); containers.forEach(c => c.remove());
    jest.clearAllTimers(); jest.restoreAllMocks(); jest.useRealTimers();
});

function viewer(mouseControls, extra = {}) {
    const container = document.createElement('div'); document.body.append(container); containers.push(container);
    const v = new M.GLViewer(container, { autoDestroy: false, mouseControls, ...extra }); viewers.push(v);
    v.WIDTH = v.HEIGHT = 400;
    v.show = jest.fn(() => { v.setSlabAndFog(); v.scene.updateMatrixWorld(); v.camera.updateMatrixWorld(); });
    v.setView([0, 0, 0, -50, 0, 0, 0, 1]); v.setSlab(-50, 50); v.show(); v.show.mockClear();
    return v;
}
const snapshot = v => ({ view: v.getView(), slab: v.getSlab() });
function mouse(v, type, button = 0, x = 200, y = 200, modifiers = {}) {
    const event = new MouseEvent(type, { bubbles: true, cancelable: true, clientX: x, clientY: y, button, ...modifiers });
    (type === 'mouseup' ? document.body : v.getCanvas()).dispatchEvent(event);
    return event;
}
function drag(v, button = 0, dx = 40, dy = 20, modifiers = {}, start = [200, 200]) {
    mouse(v, 'mousedown', button, ...start, modifiers);
    mouse(v, 'mousemove', button, start[0] + dx, start[1] + dy, modifiers);
    mouse(v, 'mouseup', button, start[0] + dx, start[1] + dy, modifiers);
}
function wheel(v, modifiers = {}, deltaY = 100) {
    const event = new WheelEvent('wheel', { bubbles: true, cancelable: true, clientX: 200, clientY: 200, deltaY, ...modifiers });
    v.getCanvas().dispatchEvent(event); return event;
}
function expectOnlyPan(v) {
    expect(v.getView().slice(0, 3)).not.toEqual([0, 0, 0]);
    expect(v.getView().slice(3)).toEqual([-50, 0, 0, 0, 1]);
    expect(v.getSlab()).toEqual({ near: -50, far: 50 });
}
function expectOnlyZoom(v) {
    expect(v.getView()[3]).not.toBe(-50);
    expect(v.getView().slice(0, 3)).toEqual([0, 0, 0]);
    expect(v.getView().slice(4)).toEqual([0, 0, 0, 1]);
    expect(v.getSlab()).toEqual({ near: -50, far: 50 });
}

describe('compatible default mouse controls', () => {
    test.each([undefined, 'default', '3dmol'])('default %s uses native DOM buttons for rotate, pan, zoom and clipping', preset => {
        const rotate = viewer(preset), pan = viewer(preset), zoom = viewer(preset), slab = viewer(preset);
        drag(rotate, 0, 40, 0);
        expect(rotate.getView().slice(0, 4)).toEqual([0, 0, 0, -50]);
        expect(Math.abs(rotate.getView()[7])).toBeCloseTo(Math.cos(Math.PI / 10));
        expect(rotate.getSlab()).toEqual({ near: -50, far: 50 });
        drag(pan, 1); expectOnlyPan(pan);
        drag(zoom, 2, 0, 40); expectOnlyZoom(zoom);
        expect(zoom.getView()[3]).toBeCloseTo(-33);
        drag(slab, 2, 40, 20, { ctrlKey: true });
        expect(slab.getView()).toEqual([0, 0, 0, -50, 0, 0, 0, 1]);
        expect(slab.getSlab()).toEqual({ near: -40, far: 45 });
    });

    test('legacy modifier combinations retain their precedence and .which handler support', () => {
        const pan = viewer(), zoom = viewer(), slab = viewer(), legacy = viewer();
        drag(pan, 0, 40, 20, { ctrlKey: true, altKey: true }); expectOnlyPan(pan);
        drag(zoom, 0, 0, 40, { ctrlKey: true, shiftKey: true }); expectOnlyZoom(zoom);
        drag(slab, 2, 40, 20, { ctrlKey: true, shiftKey: true });
        expect(slab.getSlab()).toEqual({ near: -40, far: 45 });
        const event = { preventDefault() {}, which: 2, pageX: 200, pageY: 200 };
        legacy._handleMouseDown(event);
        legacy._handleMouseMove({ ...event, pageX: 240, pageY: 220 });
        legacy._handleMouseUp({ ...event, pageX: 240, pageY: 220 });
        expect(snapshot(legacy)).toEqual(snapshot(pan));
    });

    test.each([undefined, 'default', '3dmol'].flatMap(preset => [
        [preset, 'rotate', {}], [preset, 'zoom', { shiftKey: true }], [preset, 'pan', { ctrlKey: true }]
    ]))('default %s direct handlers preserve %s for synthetic events without button fields', (preset, action, modifiers) => {
        const implicit = viewer(preset, { nomouse: true }), explicit = viewer(preset, { nomouse: true });
        const before = snapshot(implicit);
        for (const [v, button] of [[implicit, {}], [explicit, { which: 1 }]]) {
            const down = { preventDefault() {}, pageX: 200, pageY: 200, ...button, ...modifiers };
            const move = { ...down, pageX: 240, pageY: 220 };
            v._handleMouseDown(down); v._handleMouseMove(move); v._handleMouseUp(move);
        }
        expect(snapshot(implicit)).toEqual(snapshot(explicit));
        expect(snapshot(implicit)).not.toEqual(before);
    });

    test('default zoom preserves its existing dependence on intermediate move events', () => {
        const direct = viewer(), intermediate = viewer();
        drag(direct, 2, 0, 40);
        mouse(intermediate, 'mousedown', 2);
        mouse(intermediate, 'mousemove', 2, 200, 220);
        expect(intermediate.getView()[3]).toBeCloseTo(-41.5, 8);
        mouse(intermediate, 'mousemove', 2, 200, 240);
        mouse(intermediate, 'mouseup', 2, 200, 240);
        // The legacy scale uses the current distance while displacement remains
        // relative to mouse-down, so these equal endpoints intentionally differ.
        expect(direct.getView()[3]).toBeCloseTo(-33, 8);
        expect(intermediate.getView()[3]).toBeCloseTo(-33.7225, 8);
        expectOnlyZoom(intermediate);
    });

    test.each([{ detail: 1 }, { wheelDelta: 120 }])('legacy wheel events retain Ctrl direction reversal (%j)', delta => {
        const normal = viewer(), control = viewer();
        const event = { preventDefault: jest.fn(), pageX: 200, pageY: 200, ...delta };
        normal._handleMouseScroll(event); control._handleMouseScroll({ ...event, ctrlKey: true });
        expect(normal.getView()[3]).not.toBe(-50);
        expect(normal.getView()[3] + control.getView()[3]).toBeCloseTo(-100);
        expect(event.preventDefault).toHaveBeenCalled();
    });
});

describe('molecular visualization presets', () => {
    test.each(['pymol', 'chimera'])('%s has middle-button pan and right-button zoom', preset => {
        const pan = viewer(preset), zoom = viewer(preset);
        drag(pan, 1); expectOnlyPan(pan);
        drag(zoom, 2, 0, 40); expectOnlyZoom(zoom);
    });

    test('Chimera Shift movement provides fine pan and zoom', () => {
        const preset = 'chimera';
        const normalPan = viewer(preset), finePan = viewer(preset), normalZoom = viewer(preset), fineZoom = viewer(preset);
        drag(normalPan, 1); drag(finePan, 1, 40, 20, { shiftKey: true });
        expectOnlyPan(finePan);
        const panLength = v => Math.hypot(...v.getView().slice(0, 3));
        expect(panLength(finePan)).toBeGreaterThan(0);
        expect(panLength(finePan)).toBeLessThan(panLength(normalPan));
        drag(normalZoom, 2, 0, 40); drag(fineZoom, 2, 0, 40, { shiftKey: true });
        expectOnlyZoom(fineZoom);
        expect(Math.abs(fineZoom.getView()[3] + 50)).toBeLessThan(Math.abs(normalZoom.getView()[3] + 50));
    });

    test('ChimeraX uses middle/right pan and Shift swaps rotate and pan', () => {
        for (const button of [1, 2]) {
            const pan = viewer('chimerax'), rotate = viewer('chimerax');
            drag(pan, button); expectOnlyPan(pan);
            drag(rotate, button, 40, 20, { shiftKey: true });
            expect(rotate.getView().slice(0, 4)).toEqual([0, 0, 0, -50]);
            expect(rotate.getView().slice(4)).not.toEqual([0, 0, 0, 1]);
        }
        const shiftLeft = viewer('chimerax'), select = viewer('chimerax');
        drag(shiftLeft, 0, 40, 20, { shiftKey: true }); expectOnlyPan(shiftLeft);
        const before = snapshot(select); drag(select, 0, 40, 20, { ctrlKey: true }); expect(snapshot(select)).toEqual(before);
    });

    test('PyMOL wheel chords control clipping width, slab position and coupled zoom', () => {
        const width = viewer('pymol'), position = viewer('pymol'), coupled = viewer('pymol'), zoom = viewer('pymol');
        wheel(width); wheel(position, { shiftKey: true }); wheel(coupled, { ctrlKey: true });
        wheel(zoom, { ctrlKey: true, shiftKey: true });
        expect(width.getView()).toEqual([0, 0, 0, -50, 0, 0, 0, 1]);
        expect(width.getSlab().far - width.getSlab().near).not.toBe(100);
        expect(width.getSlab().far + width.getSlab().near).toBeCloseTo(0);
        expect(position.getView()).toEqual(width.getView());
        expect(position.getSlab().near).not.toBe(-50);
        expect(position.getSlab().far - position.getSlab().near).toBeCloseTo(100);
        expect(coupled.getView()[3]).not.toBe(-50); expect(coupled.getSlab().near).not.toBe(-50);
        expect(coupled.getSlab().far - coupled.getSlab().near).toBeCloseTo(100);
        expectOnlyZoom(zoom);
    });

    test.each(['jmol', 'jsmol'])('%s combines dominant-axis zoom/roll and reserves the unmodified right button', preset => {
        const roll = viewer(preset), zoom = viewer(preset), menu = viewer(preset), pan = viewer(preset);
        drag(roll, 1, 80, 10);
        expect(roll.getView().slice(0, 4)).toEqual([0, 0, 0, -50]);
        expect(roll.getView()[4]).toBeCloseTo(0); expect(roll.getView()[5]).toBeCloseTo(0);
        expect(Math.abs(roll.getView()[6])).toBeGreaterThan(0);
        drag(zoom, 1, 10, 80); expectOnlyZoom(zoom);
        const unchanged = snapshot(menu); drag(menu, 2); expect(snapshot(menu)).toEqual(unchanged);
        drag(pan, 2, 40, 20, { ctrlKey: true }); expectOnlyPan(pan);
    });

    test('Jmol zoomRoll resets to the drag-start view when the dominant direction switches', () => {
        const v = viewer('jmol'); v.rotate(25, 'y');
        const initial = snapshot(v);
        mouse(v, 'mousedown', 1);
        mouse(v, 'mousemove', 1, 240, 210);
        const rolled = snapshot(v);
        expect(rolled.view[3]).toBe(initial.view[3]);
        expect(rolled.view.slice(4)).not.toEqual(initial.view.slice(4));
        mouse(v, 'mousemove', 1, 210, 240);
        const zoomed = snapshot(v);
        expect(zoomed.view[3]).toBeCloseTo(-33, 8);
        expect(zoomed.view.slice(4)).toEqual(initial.view.slice(4));
        mouse(v, 'mousemove', 1, 240, 210);
        expect(snapshot(v)).toEqual(rolled);
        mouse(v, 'mousemove', 1, 210, 240);
        mouse(v, 'mouseup', 1, 210, 240);
        expect(snapshot(v)).toEqual(zoomed);
        expect(v.getSlab()).toEqual(initial.slab);
    });

    test('Molstar uses right pan, middle focus/zoom, and Shift-wheel clipping', () => {
        const pan = viewer('molstar'), focus = viewer('molstar'), clip = viewer('molstar'), zoom = viewer('molstar');
        drag(pan, 2); expectOnlyPan(pan);
        drag(focus, 1, 0, 40);
        expect(focus.getView()[3]).not.toBe(-50);
        expect(focus.getSlab()).not.toEqual({ near: -50, far: 50 });
        wheel(clip, { shiftKey: true });
        expect(clip.getView()).toEqual([0, 0, 0, -50, 0, 0, 0, 1]);
        expect(clip.getSlab()).not.toEqual({ near: -50, far: 50 });
        wheel(zoom); expectOnlyZoom(zoom);
    });
});

describe('custom mouse bindings', () => {
    test('an exact drag override preserves unspecified preset gestures and the caller configuration', () => {
        const binding = Object.freeze({ button: 'primary', modifiers: Object.freeze(['shift']), action: 'translate', sensitivity: 0.25 });
        const config = Object.freeze({ preset: 'pymol', drag: Object.freeze([binding]) });
        const before = JSON.stringify(config);
        const custom = viewer(config), original = viewer('pymol'), retained = viewer(config);
        drag(custom, 0, 40, 20, { shiftKey: true }); expectOnlyPan(custom);
        drag(original, 1); drag(retained, 1);
        expect(snapshot(retained)).toEqual(snapshot(original));
        for (let axis = 0; axis < 3; axis++) expect(custom.getView()[axis]).toBeCloseTo(original.getView()[axis] * 0.25);
        expect(JSON.stringify(config)).toBe(before);
    });

    test('modifier matching is exact and axis selection controls zoom independently', () => {
        const config = { preset: 'none', drag: [{ button: 'primary', modifiers: ['alt'], action: 'zoom', axis: 'x' }] };
        const matched = viewer(config), extra = viewer(config), wrongAxis = viewer(config);
        drag(matched, 0, 40, 0, { altKey: true }); expectOnlyZoom(matched);
        const before = snapshot(extra); drag(extra, 0, 40, 0, { altKey: true, shiftKey: true }); expect(snapshot(extra)).toEqual(before);
        drag(wrongAxis, 0, 0, 40, { altKey: true }); expect(snapshot(wrongAxis)).toEqual(before);
    });

    test('wheel overrides preserve preset zoom and allow an exact disabled chord to scroll the page', () => {
        const config = { preset: 'molstar', wheel: [{ modifiers: ['shift'], action: 'none' }] };
        const zoom = viewer(config), disabled = viewer(config), before = snapshot(disabled);
        expect(wheel(zoom).defaultPrevented).toBe(true); expectOnlyZoom(zoom);
        expect(wheel(disabled, { shiftKey: true }).defaultPrevented).toBe(false);
        expect(snapshot(disabled)).toEqual(before);
        const disabledAll = viewer({ wheel: 'none' });
        expect(wheel(disabledAll, { ctrlKey: true, shiftKey: true, metaKey: true }).defaultPrevented).toBe(false);
        expect(snapshot(disabledAll)).toEqual(before);
    });

    test('custom sensitivity and inversion scale wheel zoom without changing clipping', () => {
        const normal = viewer({ preset: 'none', wheel: 'zoom' });
        const inverted = viewer({ preset: 'none', wheel: [{ action: 'zoom', sensitivity: 0.5, invert: true }] });
        wheel(normal); wheel(inverted);
        expectOnlyZoom(normal); expectOnlyZoom(inverted);
        expect(inverted.getView()[3] + 50).toBeCloseTo(-(normal.getView()[3] + 50) * 0.5);
    });

    test('edge roll is optional and keeps a central rotation around the screen axes', () => {
        const config = { preset: 'none', drag: [{ button: 'primary', action: 'rotate', edgeRoll: true }] };
        const center = viewer(config), edge = viewer(config), ordinary = viewer({ preset: 'none', drag: [{ button: 'primary', action: 'rotate' }] });
        drag(center, 0, 0, 40); drag(edge, 0, 0, 40, {}, [390, 200]); drag(ordinary, 0, 0, 40, {}, [390, 200]);
        expect(center.getView()[6]).toBeCloseTo(0);
        expect(Math.abs(center.getView()[4])).toBeGreaterThan(0);
        expect(edge.getView()[4]).toBeCloseTo(0); expect(edge.getView()[5]).toBeCloseTo(0);
        expect(Math.abs(edge.getView()[6])).toBeGreaterThan(0);
        expect(ordinary.getView()).toEqual(center.getView());
    });

    test('fine edge rotation stays continuous across the left edge angle boundary', () => {
        const v = viewer('chimera');
        // These points straddle atan2's -pi/pi boundary, only two pixels apart.
        drag(v, 0, 0, 2, { shiftKey: true }, [10, 199]);
        const expectedAngle = 2 * Math.atan(1 / 190) * 0.1;
        expect(v.getView().slice(0, 4)).toEqual([0, 0, 0, -50]);
        expect(v.getView()[4]).toBeCloseTo(0); expect(v.getView()[5]).toBeCloseTo(0);
        expect(Math.abs(v.getView()[6])).toBeCloseTo(Math.sin(expectedAngle / 2), 8);
        expect(Math.abs(v.getView()[7])).toBeCloseTo(Math.cos(expectedAngle / 2), 8);
    });

    test('a drag starting exactly at the edge-roll threshold stays in roll across moves', () => {
        const v = viewer({ preset: 'none', drag: [{ button: 'primary', action: 'rotate', edgeRoll: true }] });
        mouse(v, 'mousedown', 0, 360, 200);
        for (const x of [361, 362, 363]) {
            mouse(v, 'mousemove', 0, x, 201);
            const angle = Math.atan2(-0.005, x / 200 - 1), view = v.getView();
            expect(view.slice(0, 4)).toEqual([0, 0, 0, -50]);
            expect(view[4]).toBeCloseTo(0, 10); expect(view[5]).toBeCloseTo(0, 10);
            expect(view[6]).toBeCloseTo(Math.sin(angle / 2), 10);
            expect(view[7]).toBeCloseTo(Math.cos(angle / 2), 10);
        }
        mouse(v, 'mouseup', 0, 363, 201);
    });

    test('edge roll shares ordinary rotation layout reads and follows viewport changes during a grid drag', () => {
        const pair = [false, true].map(edgeRoll => viewer({ preset: 'none', drag: [
            { button: 'primary', action: 'rotate', edgeRoll }
        ] }, { row: 0, col: 1, rows: 2, cols: 2, viewers: [] }));
        let rect = { left: 40, top: 70, width: 400, height: 400 };
        const reads = pair.map(v => {
            v.renderer.getXRatio = v.renderer.getYRatio = () => 2;
            return jest.spyOn(v.getCanvas(), 'getBoundingClientRect').mockImplementation(() => rect);
        });
        pair.forEach(v => mouse(v, 'mousedown', 0, 425, 370));
        const counts = [];
        const move = expectedAngle => {
            reads.forEach(read => read.mockClear());
            pair.forEach(v => mouse(v, 'mousemove', 0, 425, 390));
            counts.push(reads.map(read => read.mock.calls.length));
            const view = pair[1].getView();
            expect(view.slice(0, 4)).toEqual([0, 0, 0, -50]);
            expect(view[4]).toBeCloseTo(0); expect(view[5]).toBeCloseTo(0);
            expect(view[6]).toBeCloseTo(Math.sin(expectedAngle / 2), 8);
            expect(view[7]).toBeCloseTo(Math.cos(expectedAngle / 2), 8);
        };
        move(Math.atan2(-0.2, 0.85));
        rect = { left: 50, top: 80, width: 380, height: 440 };
        pair.forEach(v => { v.WIDTH = 380; v.HEIGHT = 440; });
        move(Math.atan2(2 / 11, 18 / 19) - Math.atan2(4 / 11, 18 / 19));
        for (const [ordinary, edge] of counts) {
            expect(ordinary).toBeGreaterThan(0);
            expect(edge).toBe(ordinary);
        }
    });

    test('zoomSlab couples camera distance with slab translation and translateZ moves the model', () => {
        const coupled = viewer({ preset: 'none', drag: [{ button: 'primary', action: 'zoomSlab' }] });
        const depth = viewer({ preset: 'none', drag: [{ button: 'primary', action: 'translateZ' }] });
        drag(coupled, 0, 0, 40);
        expect(coupled.getView()[3]).not.toBe(-50);
        const slab = coupled.getSlab();
        expect(slab.near).not.toBe(-50); expect(slab.far - slab.near).toBeCloseTo(100);
        drag(depth, 0, 0, 40);
        expect(depth.getView().slice(0, 2)).toEqual([0, 0]); expect(depth.getView()[2]).not.toBe(0);
        expect(depth.getView().slice(3)).toEqual([-50, 0, 0, 0, 1]);
    });

    test.each(['wheel', 'drag'])('zoomSlab %s moves clipping only by the distance allowed by zoom limits', input => {
        const v = viewer({ preset: 'none', wheel: 'zoomSlab', drag: [{ button: 'primary', action: 'zoomSlab' }] });
        v.setZoomLimits(180, 220);
        const initial = snapshot(v);
        const steps = input === 'wheel' ? [400, 400, -400, -400] : [160, 180, -160, -180];
        const positions = input === 'wheel' ? [-70, -70, -30, -30] : [-30, -30, -70, -70];
        if (input === 'drag') mouse(v, 'mousedown');
        steps.forEach((delta, index) => {
            if (input === 'wheel') wheel(v, {}, delta);
            else mouse(v, 'mousemove', 0, 200, 200 + delta);
            const current = snapshot(v), shift = current.view[3] - initial.view[3];
            expect(current.view[3]).toBeCloseTo(positions[index], 8);
            expect(current.slab.near).toBeCloseTo(initial.slab.near + shift, 8);
            expect(current.slab.far).toBeCloseTo(initial.slab.far + shift, 8);
            expect(current.view.slice(0, 3)).toEqual(initial.view.slice(0, 3));
            expect(current.view.slice(4)).toEqual(initial.view.slice(4));
        });
        if (input === 'drag') mouse(v, 'mouseup', 0, 200, 200 + steps[steps.length - 1]);
    });

    test('depth translation follows the screen normal after rotating the model', () => {
        const v = viewer({ preset: 'none', drag: [{ button: 'primary', action: 'translateZ' }] });
        v.rotate(37, 'y');
        const origin = { x: 0, y: 0, z: 0 }, before = v.modelToScreen(origin), orientation = v.getView().slice(3);
        drag(v, 0, 0, 40);
        const after = v.modelToScreen(origin);
        // Projection matrices use Float32 storage; allow subpixel roundoff.
        expect(after.x).toBeCloseTo(before.x, 4);
        expect(after.y).toBeCloseTo(before.y, 4);
        expect(v.getView().slice(3)).toEqual(orientation);
        expect(v.getView()[0]).not.toBe(0);
        expect(v.getView()[2]).not.toBe(0);
    });

    test.each(['slabNear', 'slabFar', 'slabTranslate', 'slabWidth'])('%s changes only its intended clipping relationship', action => {
        const v = viewer({ preset: 'none', drag: [{ button: 'primary', action }] });
        drag(v, 0, 0, 40);
        expect(v.getView()).toEqual([0, 0, 0, -50, 0, 0, 0, 1]);
        const { near, far } = v.getSlab();
        if (action === 'slabNear') { expect(near).not.toBe(-50); expect(far).toBe(50); }
        if (action === 'slabFar') { expect(near).toBe(-50); expect(far).not.toBe(50); }
        if (action === 'slabTranslate') { expect(near).not.toBe(-50); expect(far - near).toBeCloseTo(100); }
        if (action === 'slabWidth') { expect(far - near).not.toBe(100); expect(near + far).toBeCloseTo(0); }
    });

    test('invalid configuration rejects before creating a renderer or installing mouse listeners', () => {
        const rule = patch => ({ drag: [{ button: 'primary', action: 'zoom', ...patch }] });
        const invalid = ['unknown-preset', { preset: 'unknown-preset' }, { drag: {} }, rule({ button: 'unknown' }),
            rule({ action: 'unknown' }), rule({ modifiers: ['unknown'] }), rule({ axis: 'z' }), rule({ edgeRoll: 'yes' }),
            ...[0, -1, NaN, Infinity, '2'].map(sensitivity => rule({ sensitivity })),
            { wheel: 'unknown' }, { wheel: [{ action: 'zoom', sensitivity: 0 }] }];
        const registrations = jest.spyOn(HTMLCanvasElement.prototype, 'addEventListener');
        setup.mockClear();
        for (const mouseControls of invalid) expect(() => viewer(mouseControls)).toThrow();
        expect(setup).not.toHaveBeenCalled(); expect(registrations).not.toHaveBeenCalled();
    });
});

describe('mouse presets preserve other input behavior', () => {
    test('right-click contextmenu after mouseup retains canvas coordinates and suppresses the click callback', () => {
        const v = viewer('none'), selected = { callback: jest.fn() }, intersections = [{ clickable: selected }];
        v.clickables = [selected]; v.contextMenuEnabledObjects = [selected];
        jest.spyOn(v, 'targetedObjects').mockReturnValue(intersections);
        jest.spyOn(v.getCanvas(), 'getBoundingClientRect').mockReturnValue({ left: 40, top: 70, width: 400, height: 400 });
        v.userContextMenuHandler = jest.fn();
        mouse(v, 'mousedown', 2, 123, 234);
        mouse(v, 'mouseup', 2, 123, 234);
        expect(selected.callback).not.toHaveBeenCalled();
        const event = mouse(v, 'contextmenu', 2, 123, 234);
        expect(v.userContextMenuHandler).toHaveBeenCalledWith(selected, 83, 164, intersections, event);
        expect(v.userContextMenuHandler).toHaveBeenCalledTimes(1);
        expect(event.defaultPrevented).toBe(true);
        mouse(v, 'mousedown', 0, 123, 234); mouse(v, 'mouseup', 0, 123, 234);
        expect(selected.callback).toHaveBeenCalledTimes(1);
    });

    test('a long-touch context menu suppresses the following touchend click but not a later tap', () => {
        const v = viewer('none'), selected = { callback: jest.fn() };
        v.clickables = [selected]; v.contextMenuEnabledObjects = [selected];
        jest.spyOn(v, 'targetedObjects').mockReturnValue([{ clickable: selected }]);
        v.userContextMenuHandler = jest.fn();
        const touches = [{ pageX: 120, pageY: 180, clientX: 120, clientY: 180 }];
        const down = { preventDefault() {}, targetTouches: touches };
        const up = { preventDefault() {}, targetTouches: [], changedTouches: touches };
        // jsdom versions without PointerEvent can use MouseEvent for this timer's
        // contextmenu event; the production touch handlers and listener still run.
        const PointerEvent = global.PointerEvent;
        if (!PointerEvent) global.PointerEvent = MouseEvent;
        try {
            v._handleMouseDown(down); jest.advanceTimersByTime(1000);
            expect(v.userContextMenuHandler).toHaveBeenCalledTimes(1);
            expect(v.userContextMenuHandler.mock.calls[0].slice(0, 3)).toEqual([selected, 120, 180]);
            v._handleMouseUp(up); expect(selected.callback).not.toHaveBeenCalled();
            v._handleMouseDown(down); v._handleMouseUp(up);
            expect(selected.callback).toHaveBeenCalledTimes(1);
        } finally {
            if (PointerEvent) global.PointerEvent = PointerEvent;
            else delete global.PointerEvent;
        }
    });

    test('none leaves wheel events scrollable and camera fixed while retaining clicks and hover', () => {
        const v = viewer('none'), before = snapshot(v);
        const click = jest.spyOn(v, 'handleClickSelection').mockImplementation(() => {});
        const hover = jest.spyOn(v, 'handleHoverSelection').mockImplementation(() => {});
        v.hoverables = [{}];
        drag(v); expect(click).not.toHaveBeenCalled(); expect(snapshot(v)).toEqual(before);
        expect(wheel(v).defaultPrevented).toBe(false); expect(snapshot(v)).toEqual(before);
        mouse(v, 'mousedown'); mouse(v, 'mouseup'); expect(click).toHaveBeenCalledTimes(1);
        mouse(v, 'mousemove', 0, 230, 230); jest.advanceTimersByTime(500);
        expect(hover).toHaveBeenCalledTimes(1);
    });

    test.each([1, 2, 3])('none preserves legacy %i-finger touch gestures', count => {
        const legacy = viewer(), disabled = viewer('none');
        const touches = (x, y, spread) => Array.from({ length: count }, (_, i) => ({ pageX: x + i * spread, pageY: y }));
        for (const v of [legacy, disabled]) {
            const start = { preventDefault() {}, targetTouches: touches(150, 150, 30) };
            const move = { preventDefault() {}, targetTouches: touches(170, 160, 50) };
            v._handleMouseDown(start); v._handleMouseMove(move);
            v._handleMouseUp({ preventDefault() {}, changedTouches: move.targetTouches, targetTouches: [] });
        }
        expect(snapshot(disabled)).toEqual(snapshot(legacy));
        expect(snapshot(disabled)).not.toEqual({ view: [0, 0, 0, -50, 0, 0, 0, 1], slab: { near: -50, far: 50 } });
    });

    test('nomouse still prevents all mouse and touch listener installation', () => {
        const add = jest.spyOn(HTMLCanvasElement.prototype, 'addEventListener');
        const v = viewer('pymol', { nomouse: true }), before = snapshot(v);
        const mouseEvents = new Set(['mousedown', 'mousemove', 'mouseup', 'wheel', 'touchstart', 'touchmove', 'touchend', 'contextmenu']);
        expect(add.mock.calls.filter(([type]) => mouseEvents.has(type))).toEqual([]);
        drag(v); wheel(v); expect(snapshot(v)).toEqual(before);
    });
});

describe('mouse input buffer reuse', () => {
    test('drag and wheel bursts reuse separate buffers per viewer while applying every event', () => {
        const config = { preset: 'none', drag: [{ button: 'primary', action: 'slabTranslate' }], wheel: 'slabWidth' };
        const pair = [viewer(config), viewer(config)];
        const seen = pair.map(v => ({
            drag: jest.spyOn(v, 'applyDragMotion'),
            wheel: jest.spyOn(v, 'applyWheelMotion')
        }));
        pair.forEach((v, index) => {
            const initialView = v.getView();
            mouse(v, 'mousedown');
            for (let step = 1; step <= 24; step++) mouse(v, 'mousemove', 0, 200, 200 + step);
            mouse(v, 'mouseup', 0, 200, 224);
            for (let step = 0; step < 24; step++) wheel(v, {}, 4);
            expect(v.getView()).toEqual(initialView);
            expect(v.getSlab().near).toBeCloseTo(-68, 10);
            expect(v.getSlab().far).toBeCloseTo(80, 10);
            for (const calls of [seen[index].drag.mock.calls, seen[index].wheel.mock.calls]) {
                expect(calls).toHaveLength(24);
                expect(new Set(calls.map(([motion]) => motion)).size).toBe(1);
            }
            expect(seen[index].drag.mock.calls[0][0]).not.toBe(seen[index].wheel.mock.calls[0][0]);
        });
        expect(seen[0].drag.mock.calls[0][0]).not.toBe(seen[1].drag.mock.calls[0][0]);
        expect(seen[0].wheel.mock.calls[0][0]).not.toBe(seen[1].wheel.mock.calls[0][0]);
    });

    test('nested input during projection preserves the outer motion after overwriting its buffer', () => {
        const v = viewer({ preset: 'none', drag: [
            { button: 'primary', action: 'translate' },
            { button: 'primary', modifiers: ['shift'], action: 'slabTranslate' }
        ] });
        const expectedOffset = v.screenOffsetToModel(40, 20);
        const project = v.screenOffsetToModel;
        const apply = jest.spyOn(v, 'applyDragMotion');
        const projection = jest.spyOn(v, 'screenOffsetToModel').mockImplementationOnce(function (dx, dy) {
            const offset = project.call(this, dx, dy);
            mouse(v, 'mousemove', 0, 200, 280, { shiftKey: true });
            return offset;
        });
        drag(v, 0, 40, 20);
        expect(projection).toHaveBeenCalledWith(40, 20);
        expect(apply).toHaveBeenCalledTimes(2);
        expect(apply.mock.calls[0][0]).toBe(apply.mock.calls[1][0]);
        expect(apply.mock.calls[0][0].action).toBe('slabTranslate');
        expect(v.getView().slice(0, 3)).toEqual([expectedOffset.x, expectedOffset.y, expectedOffset.z]);
        expect(v.getView().slice(3)).toEqual([-50, 0, 0, 0, 1]);
        expect(v.getSlab()).toEqual({ near: -30, far: 70 });
    });

    test('disabled and subsequent actions do not retain zoom-roll reset flags', () => {
        const v = viewer({ preset: 'none', drag: [
            { button: 'primary', action: 'zoomRoll' },
            { button: 'primary', modifiers: ['ctrl'], action: 'none' },
            { button: 'primary', modifiers: ['shift'], action: 'slabTranslate' }
        ] });
        mouse(v, 'mousedown');
        mouse(v, 'mousemove', 0, 240, 200);
        const rolled = snapshot(v);
        expect(rolled.view.slice(4)).not.toEqual([0, 0, 0, 1]);
        mouse(v, 'mousemove', 0, 200, 240, { ctrlKey: true });
        expect(snapshot(v)).toEqual(rolled);
        mouse(v, 'mousemove', 0, 200, 240, { shiftKey: true });
        expect(v.getView()).toEqual(rolled.view);
        expect(v.getSlab()).toEqual({ near: -40, far: 60 });
        mouse(v, 'mouseup', 0, 200, 240);
    });
});
