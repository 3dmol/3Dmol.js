/**
 * Named camera-navigation bindings available when creating a viewer. Pass the
 * name as `mouseControls` in {@link ViewerSpec}, or extend it with
 * {@link MouseControlSpec}.
 *
 * Omitting `mouseControls`, or using `"default"` or `"3dmol"`, preserves the
 * existing controls and modifier shortcuts. The other presets follow the
 * camera controls of popular molecular visualization tools. This table shows
 * dragging and scrolling without modifier keys.
 *
 * | Preset | Primary drag | Middle drag | Secondary drag | Wheel |
 * | --- | --- | --- | --- | --- |
 * | `default`, `3dmol` | Rotate | Pan | Zoom | Zoom |
 * | [`pymol`](https://github.com/schrodinger/pymol-open-source/blob/master/modules/pymol/controlling.py) (three-button viewing) | Rotate | Pan | Zoom | Change slab thickness |
 * | [`chimerax`](https://www.cgl.ucsf.edu/chimerax/docs/user/commands/ui.html#mousemode) | Rotate | Pan | Pan | Zoom |
 * | [`chimera`](https://www.cgl.ucsf.edu/chimera/docs/UsersGuide/mouse.html) | Rotate | Pan | Zoom | Zoom |
 * | [`jmol`, `jsmol`](https://wiki.jmol.org/index.php/Mouse_Manual) | Rotate | Zoom vertically; roll horizontally | No camera movement | Zoom |
 * | [`molstar`](https://molstar.org/viewer-docs/) | Rotate | Focus and zoom | Pan | Zoom |
 * | `none` | No camera movement | No camera movement | No camera movement | No camera movement |
 *
 * Preset modifier shortcuts include:
 *
 * - `pymol`: Ctrl+primary or Alt+primary pans; Shift+secondary adjusts clipping.
 *   Shift+wheel moves the slab, Ctrl+wheel changes zoom and clipping together,
 *   and Ctrl+Shift+wheel zooms.
 * - `chimerax`: Shift swaps rotation and panning.
 * - `chimera`: Shift reduces movement to one-tenth speed; Ctrl+middle translates
 *   along the viewing axis.
 * - `jmol` / `jsmol`: Shift+primary uses the same zoom/roll control as middle;
 *   Alt+primary rolls. Ctrl+wheel adjusts near clipping, Shift+wheel adjusts far
 *   clipping, and Ctrl+Shift+wheel moves the slab.
 * - `molstar`: Ctrl+primary pans; Ctrl+Shift+primary rolls;
 *   Shift+wheel changes clipping thickness.
 *
 * These presets configure camera navigation. Click and hover callbacks and
 * touch gestures keep their existing behavior; the presets do not reproduce
 * the other tools' selection, editing, menus, or keyboard modes.
 *
 * @example
 * const viewer = $3Dmol.createViewer('gldiv', { mouseControls: 'pymol' });
 * viewer.addSphere({radius: 1, color: 'royalblue'});
 * viewer.zoomTo();
 * viewer.render();
 */
export type MouseControlPreset = 'default' | '3dmol' | 'pymol' | 'chimerax' | 'chimera' | 'jmol' | 'jsmol' | 'molstar' | 'none';

/**
 * Logical mouse buttons, independent of the browser's button numbering.
 * Primary and secondary usually mean the left and right mouse buttons.
 */
export type MouseButton = 'primary' | 'middle' | 'secondary';
/**
 * Modifier keys used in exact mouse binding combinations. Modifier order does
 * not matter. Omitted modifiers mean no modifier keys, so a Shift binding does
 * not also match Ctrl+Shift. Duplicate modifiers are invalid.
 */
export type MouseModifier = 'shift' | 'ctrl' | 'alt' | 'meta';
/**
 * Navigation and clipping operations available to {@link MouseDragBinding}.
 *
 * - `rotate`, `translate`, and `zoom`: rotate, pan, and zoom the view.
 * - `roll`: rotate around the viewing axis. `zoomRoll` chooses zoom for a mostly
 *   vertical drag and roll for a mostly horizontal drag.
 * - `translateZ`: translate along the viewing axis. `focus` changes zoom and
 *   the clipping radius together, following Mol*'s focus-and-zoom control.
 * - `slab`: adjust the two clipping planes with horizontal and vertical
 *   movement, retaining the default 3Dmol behavior.
 * - `slabNear` and `slabFar`: adjust one clipping plane. `slabTranslate` moves
 *   both; `slabWidth` changes their separation; `zoomSlab` changes zoom and
 *   clipping together. `slabNear`, `slabFar`, and `slabWidth` prevent the planes
 *   from crossing.
 * - `none`: disable camera movement for this binding.
 *
 * See {@link MouseDragBinding} for direction, sensitivity, and edge rotation.
 */
export type MouseDragAction = 'rotate' | 'translate' | 'zoom' | 'slab' | 'roll' | 'zoomRoll' | 'focus'
    | 'translateZ' | 'slabNear' | 'slabFar' | 'slabTranslate' | 'slabWidth' | 'zoomSlab' | 'none';
/**
 * Navigation and clipping operations available to the scroll wheel: `zoom`,
 * `roll`, `slabNear`, `slabFar`, `slabTranslate`, `slabWidth`, and `zoomSlab`
 * have the meanings described in {@link MouseDragAction}. `none` disables
 * camera movement and allows normal page scrolling.
 *
 * Trackpad gestures delivered by the browser as wheel events use these
 * bindings, including their modifier keys. See {@link MouseWheelBinding}.
 */
export type MouseWheelAction = 'zoom' | 'roll' | 'slabNear' | 'slabFar' | 'slabTranslate' | 'slabWidth' | 'zoomSlab' | 'none';

/**
 * Override one exact mouse button and modifier combination in
 * {@link MouseControlSpec}. An override replaces the whole inherited binding.
 * Set `action: "none"` to disable it.
 */
export interface MouseDragBinding {
    /** Mouse button initiating the drag. */
    button: MouseButton;
    /** Exact modifier combination, in any order. Omission means no modifiers. */
    modifiers?: MouseModifier[];
    /** Navigation operation, or none to disable the binding. */
    action: MouseDragAction;
    /** Positive finite multiplier for this binding's motion. Defaults to 1. */
    sensitivity?: number;
    /** Reverse this binding's motion. Defaults to false. */
    invert?: boolean;
    /**
     * Drag direction: x is horizontal and y is vertical. Supported for zoom,
     * roll, focus, translateZ, slabNear, slabFar, slabTranslate, slabWidth, and
     * zoomSlab. Defaults to y, except roll which defaults to x. This setting
     * is invalid for other actions.
     */
    axis?: 'x' | 'y';
    /**
     * For rotate only, roll around the viewing axis when dragging near the
     * viewport edge, as in Chimera and ChimeraX. Defaults to false.
     */
    edgeRoll?: boolean;
}

/**
 * Override scrolling with one exact modifier combination in
 * {@link MouseControlSpec}. An override replaces the whole inherited binding.
 * Unbound wheel gestures and `action: "none"` allow normal page scrolling.
 */
export interface MouseWheelBinding {
    /** Exact modifier combination, in any order. Omission means no modifiers. */
    modifiers?: MouseModifier[];
    /** Navigation operation, or none to allow normal page scrolling. */
    action: MouseWheelAction;
    /** Positive finite multiplier for this binding's motion. Defaults to 1. */
    sensitivity?: number;
    /** Reverse the scroll direction for this binding. Defaults to false. */
    invert?: boolean;
}

/**
 * Creation-time overrides for a mouse navigation preset. Pass this object as
 * `mouseControls` in {@link ViewerSpec}; a preset name can also be passed
 * directly (see {@link MouseControlPreset}).
 *
 * `preset` defaults to `"default"`. Bindings omitted from `drag` or `wheel`
 * inherit from that preset; use `preset: "none"` to start with no mouse camera
 * bindings. Each override matches an exact button and modifier combination;
 * modifier order does not matter, and omitted modifiers mean no modifier keys.
 * For example, a Shift binding does not also match Ctrl+Shift.
 * Set `action: "none"` to disable one inherited binding.
 *
 * A string `wheel` action applies with every modifier combination. An array
 * overrides only the specified combinations; for example,
 * `wheel: [{modifiers: ["shift"], action: "slabTranslate"}]` changes Shift+wheel
 * and inherits other wheel bindings. See {@link MouseDragBinding} and
 * {@link MouseWheelBinding} for sensitivity, direction, and action options.
 *
 * Invalid presets, actions, settings, duplicate bindings or modifiers, and
 * nonpositive or nonfinite sensitivity values throw an error during viewer
 * creation. This option changes mouse camera navigation; touch gestures and
 * click/hover callbacks retain their existing behavior.
 *
 * @example
 * const viewer = $3Dmol.createViewer('gldiv', {
 *   mouseControls: {
 *     preset: 'pymol',
 *     drag: [
 *       {button: 'primary', modifiers: ['shift'], action: 'translate', sensitivity: 0.5},
 *       {button: 'secondary', modifiers: ['ctrl'], action: 'roll', axis: 'x'}
 *     ],
 *     wheel: 'zoom'
 *   }
 * });
 * viewer.addSphere({radius: 1, color: 'royalblue'});
 * viewer.zoomTo();
 * viewer.render();
 */
export interface MouseControlSpec {
    /** Bindings to inherit before applying exact overrides. Defaults to default. */
    preset?: MouseControlPreset;
    /** Exact button/modifier overrides; omitted bindings inherit from the preset. */
    drag?: MouseDragBinding[];
    /** A string applies to every modifier combination; a list overrides exact combinations. */
    wheel?: MouseWheelAction | MouseWheelBinding[];
}

/**
 * A named mouse preset ({@link MouseControlPreset}) or an object containing
 * custom bindings ({@link MouseControlSpec}), passed as `mouseControls` when
 * creating a viewer. Omission preserves the existing 3Dmol controls.
 */
export type MouseControlConfig = MouseControlPreset | MouseControlSpec;

/**
 * Internal normalized drag binding.
 * @ignore
 */
export interface ResolvedDragBinding {
    action: MouseDragAction;
    sensitivity: number;
    invert: boolean;
    axis?: 'x' | 'y';
    edgeRoll?: boolean;
}

/** @ignore */
export interface ResolvedWheelBinding {
    action: MouseWheelAction;
    sensitivity: number;
    invert: boolean;
    legacyWheel?: boolean;
}

/** @ignore */
export interface MouseModifierState {
    shiftKey?: boolean;
    ctrlKey?: boolean;
    altKey?: boolean;
    metaKey?: boolean;
}

/** @ignore */
export interface ResolvedMouseControls {
    drag(button: number | undefined, event: MouseModifierState): ResolvedDragBinding;
    wheel(event: MouseModifierState): ResolvedWheelBinding;
}

/** @ignore */
export type MouseClippingAction = 'slabNear' | 'slabFar' | 'slabTranslate' | 'slabWidth';

/**
 * Make missing internal action implementations a compile-time error.
 * @ignore
 */
export function assertNever(value: never): never {
    throw new Error(`Unsupported mouse action: ${String(value)}.`);
}

const presets = new Set<MouseControlPreset>(['default', '3dmol', 'pymol', 'chimerax', 'chimera', 'jmol', 'jsmol', 'molstar', 'none']);
const dragActions = new Set<MouseDragAction>(['rotate', 'translate', 'zoom', 'slab', 'roll', 'zoomRoll', 'focus',
    'translateZ', 'slabNear', 'slabFar', 'slabTranslate', 'slabWidth', 'zoomSlab', 'none']);
const wheelActions = new Set<MouseWheelAction>(['zoom', 'roll', 'slabNear', 'slabFar', 'slabTranslate', 'slabWidth', 'zoomSlab', 'none']);
const scalarActions = new Set<MouseDragAction>(['zoom', 'roll', 'focus', 'translateZ', 'slabNear', 'slabFar', 'slabTranslate', 'slabWidth', 'zoomSlab']);
const buttonNumbers: Record<MouseButton, 1 | 2 | 3> = { primary: 1, middle: 2, secondary: 3 };
const modifierBits: Record<MouseModifier, number> = { shift: 1, ctrl: 2, alt: 4, meta: 8 };
const noMotion = Object.freeze({ action: 'none' as const, sensitivity: 1, invert: false });

function eventModifiers(event: MouseModifierState): number {
    return (event.shiftKey ? 1 : 0) | (event.ctrlKey ? 2 : 0) | (event.altKey ? 4 : 0) | (event.metaKey ? 8 : 0);
}

function assertRecord(value: unknown, allowed: string[], name: string): asserts value is Record<string, any> {
    if (!value || typeof value !== 'object' || Array.isArray(value)
        || ![Object.prototype, null].includes(Object.getPrototypeOf(value))) {
        throw new Error(`${name} must be an object.`);
    }
    for (const key of Object.keys(value)) {
        if (!allowed.includes(key)) throw new Error(`Unknown ${name} setting: ${key}.`);
    }
}

function bindingModifiers(value: unknown): number {
    if (value === undefined) return 0;
    if (!Array.isArray(value)) throw new Error('Mouse binding modifiers must be a list.');
    let mask = 0;
    for (const modifier of value) {
        if (typeof modifier !== 'string' || !Object.prototype.hasOwnProperty.call(modifierBits, modifier)) {
            throw new Error(`Unknown mouse modifier: ${String(modifier)}.`);
        }
        const bit = modifierBits[modifier];
        if (mask & bit) throw new Error(`Duplicate mouse modifier: ${modifier}.`);
        mask |= bit;
    }
    return mask;
}

function dragBinding(action: MouseDragAction, sensitivity = 1, axis?: 'x' | 'y', edgeRoll?: boolean,
    invert = false): ResolvedDragBinding {
    return Object.freeze({ action, sensitivity, invert,
        ...(scalarActions.has(action) ? { axis: axis ?? (action === 'roll' ? 'x' : 'y') } : {}),
        ...(edgeRoll !== undefined ? { edgeRoll } : {})
    });
}

function wheelBinding(action: MouseWheelAction, sensitivity = 1, legacyWheel = false, invert = false): ResolvedWheelBinding {
    return Object.freeze({ action, sensitivity, invert, legacyWheel });
}

const legacyDragBindings = {
    rotate: dragBinding('rotate'), translate: dragBinding('translate'),
    zoom: dragBinding('zoom'), slab: dragBinding('slab')
};

/**
 * The shared original mouse/touch precedence, independent of configurable presets.
 * @ignore
 */
export function resolveLegacyDragBinding(button: number | undefined, event: MouseModifierState,
    gesture?: 'zoom' | 'translate'): ResolvedDragBinding {
    if (button === 3 && event.ctrlKey) return legacyDragBindings.slab;
    if (gesture === 'zoom' || button === 3 || event.shiftKey) return legacyDragBindings.zoom;
    if (gesture === 'translate' || button === 2 || event.ctrlKey) return legacyDragBindings.translate;
    return legacyDragBindings.rotate;
}

function validatedAction<T extends string>(value: unknown, actions: ReadonlySet<T>, kind: 'drag' | 'wheel'): T {
    if (typeof value !== 'string' || !actions.has(value as T)) {
        throw new Error(`Unknown mouse ${kind} action: ${String(value)}.`);
    }
    return value as T;
}

function validateMotionSettings(value: Record<string, any>): void {
    if (value.sensitivity !== undefined && (typeof value.sensitivity !== 'number'
        || !Number.isFinite(value.sensitivity) || value.sensitivity <= 0)) {
        throw new Error('Mouse sensitivity must be a positive finite number.');
    }
    if (value.invert !== undefined && typeof value.invert !== 'boolean') {
        throw new Error('Mouse invert must be a boolean.');
    }
}

function validateDragBinding(value: Record<string, any>): ResolvedDragBinding {
    const action = validatedAction(value.action, dragActions, 'drag');
    validateMotionSettings(value);
    if (value.axis !== undefined && (!['x', 'y'].includes(value.axis) || !scalarActions.has(action))) {
        throw new Error('Mouse drag axis must be x or y and requires a scalar action.');
    }
    if (value.edgeRoll !== undefined && (typeof value.edgeRoll !== 'boolean' || value.action !== 'rotate')) {
        throw new Error('Mouse edgeRoll must be a boolean and requires rotate.');
    }
    return dragBinding(action, value.sensitivity, value.axis, value.edgeRoll, value.invert);
}

function validateWheelBinding(value: Record<string, any>): ResolvedWheelBinding {
    const action = validatedAction(value.action, wheelActions, 'wheel');
    validateMotionSettings(value);
    return wheelBinding(action, value.sensitivity, false, value.invert);
}

/**
 * Resolve creation-time configuration without mutating caller-owned objects.
 * @ignore
 */
export function resolveMouseControls(config?: MouseControlConfig): ResolvedMouseControls {
    let preset: MouseControlPreset = 'default', spec: MouseControlSpec = {};
    if (typeof config === 'string') preset = config;
    else if (config !== undefined) {
        assertRecord(config, ['preset', 'drag', 'wheel'], 'mouse controls');
        spec = config;
        if (spec.preset !== undefined) preset = spec.preset;
    }
    if (!presets.has(preset)) throw new Error(`Unknown mouse control preset: ${String(preset)}.`);

    const drag = new Map<number, ResolvedDragBinding>(), wheel = new Map<number, ResolvedWheelBinding>();
    const bind = (button: 1 | 2 | 3, modifiers: number, action: MouseDragAction, sensitivity = 1, edgeRoll?: boolean) =>
        drag.set(button * 16 + modifiers, dragBinding(action, sensitivity, undefined, edgeRoll));
    const scroll = (modifiers: number, action: MouseWheelAction, sensitivity = 1, legacy = false) =>
        wheel.set(modifiers, wheelBinding(action, sensitivity, legacy));

    switch (preset) {
    case 'default':
    case '3dmol':
        // Preserve GLViewer's original precedence, including unused Alt/Meta modifiers.
        for (let modifiers = 0; modifiers < 16; modifiers++) {
            for (const button of [1, 2, 3] as const) {
                drag.set(button * 16 + modifiers, resolveLegacyDragBinding(button,
                    { shiftKey: !!(modifiers & 1), ctrlKey: !!(modifiers & 2) }));
            }
            scroll(modifiers, 'zoom', 1, true);
        }
        break;
    case 'pymol':
        // PyMOL's three_button_viewing table; picking chords are intentionally unbound.
        // https://github.com/schrodinger/pymol-open-source/blob/master/modules/pymol/controlling.py
        bind(1, 0, 'rotate'); bind(2, 0, 'translate'); bind(3, 0, 'zoom');
        bind(3, 1, 'slab'); bind(1, 2, 'translate'); bind(3, 3, 'slab'); bind(1, 4, 'translate');
        scroll(0, 'slabWidth'); scroll(1, 'slabTranslate'); scroll(2, 'zoomSlab'); scroll(3, 'zoom');
        break;
    case 'chimerax':
        // ChimeraX defaults: Shift swaps rotation and translation; Ctrl-left selects.
        // Its Ctrl-during-drag behavior depends on key order and is not represented here.
        // https://www.cgl.ucsf.edu/chimerax/docs/user/commands/ui.html#mousemode
        bind(1, 0, 'rotate', 1, true); bind(2, 0, 'translate'); bind(3, 0, 'translate');
        bind(1, 1, 'translate'); bind(2, 1, 'rotate', 1, true); bind(3, 1, 'rotate', 1, true);
        scroll(0, 'zoom');
        break;
    case 'chimera':
        // Chimera uses Shift for fine control, not a different navigation action.
        // Ctrl-left selects and Ctrl-right centers an item; neither is a camera drag.
        // https://www.cgl.ucsf.edu/chimera/docs/UsersGuide/mouse.html
        for (const shift of [0, 1]) {
            const sensitivity = shift ? 0.1 : 1;
            bind(1, shift, 'rotate', sensitivity, true); bind(2, shift, 'translate', sensitivity);
            bind(3, shift, 'zoom', sensitivity); bind(2, shift | 2, 'translateZ', sensitivity);
            scroll(shift, 'zoom', sensitivity);
        }
        break;
    case 'jmol':
    case 'jsmol':
        // Jmol's default binding combines horizontal roll and vertical zoom.
        // https://jmol.sourceforge.net/docs/JmolMouseManual.html
        bind(1, 0, 'rotate'); bind(2, 0, 'zoomRoll'); bind(1, 1, 'zoomRoll');
        bind(3, 2, 'translate'); bind(1, 6, 'translate'); bind(1, 3, 'slabNear');
        bind(1, 4, 'roll'); bind(1, 7, 'slabTranslate');
        scroll(0, 'zoom'); scroll(1, 'slabFar'); scroll(2, 'slabNear'); scroll(3, 'slabTranslate');
        break;
    case 'molstar':
        // Mol* trackball defaults. Middle-drag focus combines zoom and clipping.
        // https://github.com/molstar/molstar/blob/master/src/mol-canvas3d/controls/trackball.ts
        bind(1, 0, 'rotate'); bind(3, 0, 'translate'); bind(1, 2, 'translate');
        bind(2, 0, 'focus'); bind(1, 3, 'roll');
        scroll(0, 'zoom'); scroll(1, 'slabWidth');
        break;
    case 'none':
        break;
    default:
        assertNever(preset);
    }

    if (spec.drag !== undefined) {
        if (!Array.isArray(spec.drag)) throw new Error('Mouse drag bindings must be a list.');
        const seen = new Set<number>();
        for (const entry of spec.drag) {
            assertRecord(entry, ['button', 'modifiers', 'action', 'sensitivity', 'invert', 'axis', 'edgeRoll'], 'mouse drag binding');
            if (typeof entry.button !== 'string' || !Object.prototype.hasOwnProperty.call(buttonNumbers, entry.button)) {
                throw new Error(`Unknown mouse button: ${String(entry.button)}.`);
            }
            const key = buttonNumbers[entry.button] * 16 + bindingModifiers(entry.modifiers);
            if (seen.has(key)) throw new Error('Duplicate mouse drag binding for the same button and modifiers.');
            seen.add(key); drag.set(key, validateDragBinding(entry));
        }
    }
    if (spec.wheel !== undefined) {
        if (typeof spec.wheel === 'string') {
            const binding = validateWheelBinding({ action: spec.wheel });
            for (let modifiers = 0; modifiers < 16; modifiers++) wheel.set(modifiers, binding);
        } else {
            if (!Array.isArray(spec.wheel)) throw new Error('Mouse wheel bindings must be an action or a list.');
            const seen = new Set<number>();
            for (const entry of spec.wheel) {
                assertRecord(entry, ['modifiers', 'action', 'sensitivity', 'invert'], 'mouse wheel binding');
                const modifiers = bindingModifiers(entry.modifiers);
                if (seen.has(modifiers)) throw new Error('Duplicate mouse wheel binding for the same modifiers.');
                seen.add(modifiers); wheel.set(modifiers, validateWheelBinding(entry));
            }
        }
    }
    return {
        drag: (button, event) => button === 1 || button === 2 || button === 3
            ? drag.get(button * 16 + eventModifiers(event)) || noMotion : noMotion,
        wheel: event => wheel.get(eventModifiers(event)) || noMotion
    };
}
