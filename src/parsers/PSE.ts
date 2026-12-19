import type { AtomSpec } from '../specs';
import type { TransparencyMode } from '../WebGL/Renderer';
import type { ParserOptionsSpec } from './ParserOptionsSpec';
import { base64ToArray } from '../utilities';
import { decodePSEPickle } from './utils/pickle';
import { pymolPalette } from './utils/pymolColors';
import { coordinateArray, PymolAtom, pymolAtomReader, pymolBondReader } from './utils/pymolMolecule';
import { PymolDistance, readPymolDistances } from './utils/pymolScene';

export interface PSESceneMetadata {
    /** PyMOL's one-based state number. */
    state: number;
    backgroundColor: number;
    /** Viewer mode corresponding to the saved global transparency_mode, if recognized. */
    transparencyMode?: TransparencyMode;
    view?: number[];
    distances: PymolDistance[];
    unsupported: string[];
}

type Models = AtomSpec[][] & {
    pymol: PSESceneMetadata;
    modelData: { name?: string, pymol: PSESceneMetadata }[];
};

// Serialized IDs in PyMOL's layer1/SettingInfo.h and layer1/Rep.h.
const enum Setting {
    Background = 6, StickRadius = 21, LineWidth = 44, AllStates = 49, Valence = 64,
    NonbondedSize = 65, LabelColor = 66, StaticSingletons = 82,
    SurfaceTransparency = 138, SurfaceColor = 144, MeshColor = 146, SphereScale = 155,
    SphereTransparency = 172, SphereColor = 173, CylindricalHelices = 180, State = 193,
    StickTransparency = 198, TransparencyMode = 213, RibbonColor = 235, CartoonColor = 236,
    CartoonTransparency = 279, StickColor = 376, MatrixMode = 438,
    LineColor = 526, NonbondedSphereSize = 688
}

// PyMOL's fast and uni-layer modes share our single-layer path.
// Multi-layer uses full depth peeling, and real-time OIT uses weighted blending.
const transparencyModes = new Map<number, TransparencyMode>([
    [0, 'single'], [1, 'exact'], [2, 'single'], [3, 'weighted']
]);

const enum Rep {
    Sticks, Spheres, Surface, Labels, NonbondedSpheres, Cartoon, Ribbon, Lines,
    Mesh, Dots, Nonbonded = 11, Ellipsoids = 19
}

// Object type numbers come from cObject_t in PyMOL's PyMOLObject.h.
const skippedObjectTypes = new Map<number, string>([
    [2, 'density map objects'], [3, 'map mesh objects'], [5, 'callback objects'],
    [6, 'compiled graphics objects (CGO)'], [7, 'map surface objects'], [8, 'gadget objects'],
    [9, 'calculator objects'], [10, 'map slice objects'], [11, 'alignment objects'],
    [13, 'volume objects'], [14, 'curve objects']
]);

function sessionSettings(records: any[]): Map<number, number> {
    const settings = new Map<number, number>();
    for (const record of records || []) {
        if (Array.isArray(record) && Number.isInteger(record[0])) {
            const value = record[2];
            if (Number.isFinite(value) || typeof value === 'boolean') settings.set(record[0], Number(value));
        }
    }
    return settings;
}

// Names records are [name, kind, enabled, ..., object type, object, group].
// An individually enabled object can still be hidden by one of its groups.
function visibleObjects(names: any[]): any[][] {
    const objects = names.filter(e => Array.isArray(e) && e[1] === 0);
    const groups = new Map<string, any[]>();
    const visible = new Map<string, boolean>();
    for (const e of objects) if (e[4] === 12) groups.set(e[0], e);
    for (const group of groups.keys()) {
        let name = group;
        const path = new Set<string>();
        while (groups.has(name) && !visible.has(name) && groups.get(name)[2]) {
            if (path.has(name)) throw new Error('Invalid PSE: cyclic object groups');
            path.add(name);
            name = groups.get(name)[6];
        }
        const enabled = visible.get(name) ?? !groups.has(name);
        for (const item of path) visible.set(item, enabled);
        if (groups.has(name) && !groups.get(name)[2]) visible.set(name, false);
    }
    return objects.filter(e => e[2] && visible.get(e[6]) !== false);
}

function molecule(entry: any[], ordinal: number) {
    if (!Array.isArray(entry[5])) throw new Error('Invalid PSE molecule');
    const [header, , bondCount, atomCount, states, , bonds, atoms] = entry[5];
    if (!Array.isArray(header) || !Array.isArray(states)
        || !Number.isSafeInteger(atomCount) || atomCount < 0
        || !Number.isSafeInteger(bondCount) || bondCount < 0) {
        throw new Error('Invalid PSE molecule header');
    }
    return {
        name: entry[0] as string, ordinal, header, bondCount, atomCount, states,
        atom: pymolAtomReader(atoms, atomCount), bond: pymolBondReader(bonds, bondCount),
        settings: sessionSettings(header[8])
    };
}

type Molecule = ReturnType<typeof molecule>;
type Palette = ReturnType<typeof pymolPalette>;
type Settings = (id: Setting) => number | undefined;

function matrix(value: any): number[] {
    if (!Array.isArray(value) || value.length !== 16 || !value.every(Number.isFinite))
        throw new Error('Invalid PSE transformation matrix');
    return value;
}

// Object TTT includes a pretranslation in slots 12..14. State matrices
// instead are ordinary row-major homogeneous transforms.
function transform(m: number[], x: number, y: number, z: number, ttt: boolean) {
    if (ttt) {
        x += m[12];
        y += m[13];
        z += m[14];
    }
    return [
        m[0] * x + m[1] * y + m[2] * z + m[3],
        m[4] * x + m[5] * y + m[6] * z + m[7],
        m[8] * x + m[9] * y + m[10] * z + m[11]
    ];
}

const otherRepresentations = new Map([[Rep.Dots, 'dots'], [Rep.Ellipsoids, 'ellipsoids']]);

function applyStyles(atom: AtomSpec, raw: PymolAtom, color: Palette, objectColor: number,
    get: Settings, unsupported: Set<string>) {
    const style = atom.style = {} as NonNullable<AtomSpec['style']>;
    // PyMOL draws atom representations from AtomInfo.visRep. Object.visRep
    // separately controls object-level features such as the unit cell.
    const visible = (bit: Rep) => !!(raw.reps & (1 << bit));
    const resolved = (id: Setting) => {
        const value = get(id);
        return color(value === -5 ? objectColor : value) ?? atom.color;
    };
    const opacity = (id: Setting) => Math.max(0, Math.min(1, 1 - (get(id) ?? 0)));
    if (visible(Rep.Sticks)) {
        style.stick = {
            color: resolved(Setting.StickColor), radius: get(Setting.StickRadius) ?? 0.25,
            opacity: opacity(Setting.StickTransparency),
            aromaticStyle: 'inset', singleBonds: get(Setting.Valence) === 0
        };
    }
    if (visible(Rep.Lines)) {
        style.line = { color: resolved(Setting.LineColor), linewidth: get(Setting.LineWidth) ?? 1.49 };
    }
    const unbonded = atom.bonds.length === 0;
    if (visible(Rep.Spheres) || (visible(Rep.NonbondedSpheres) && unbonded)) {
        const radius = visible(Rep.Spheres) ? raw.vdw : (get(Setting.NonbondedSphereSize) ?? 0.25);
        style.sphere = {
            color: resolved(Setting.SphereColor), radius,
            scale: visible(Rep.Spheres) ? get(Setting.SphereScale) ?? 1 : 1,
            opacity: opacity(Setting.SphereTransparency)
        };
    }
    if (visible(Rep.Nonbonded) && unbonded) {
        style.cross = { color: atom.color, radius: get(Setting.NonbondedSize) ?? 0.25 };
    }
    if (visible(Rep.Cartoon)) {
        style.cartoon = {
            color: resolved(Setting.CartoonColor), opacity: opacity(Setting.CartoonTransparency),
            tubes: !!get(Setting.CylindricalHelices), arrows: true
        };
    } else if (visible(Rep.Ribbon)) {
        style.cartoon = { color: resolved(Setting.RibbonColor), style: 'trace' };
    }
    if (visible(Rep.Surface)) {
        atom.properties.pymolSurface = true;
        atom.properties.pymolSurfaceOpacity = opacity(Setting.SurfaceTransparency);
        atom.surfaceColor = resolved(Setting.SurfaceColor);
    }
    if (visible(Rep.Mesh)) {
        atom.properties.pymolMesh = true;
        atom.properties.pymolMeshColor = resolved(Setting.MeshColor);
    }
    if (visible(Rep.Labels) && raw.label) {
        atom.properties.pymolLabel = raw.label;
        const labelColor = get(Setting.LabelColor) ?? -6;
        const background = color(get(Setting.Background)) ?? 0;
        atom.properties.pymolLabelColor = labelColor === -6 ? 0xffffff ^ background
            : labelColor === -7 ? background : resolved(Setting.LabelColor);
    }
    for (const [bit, name] of otherRepresentations) if (visible(bit)) unsupported.add(name);
}

interface Context {
    color: Palette;
    settings: Map<number, number>;
    unique: Map<number, Map<number, number>>;
    unsupported: Set<string>;
    parseStyle: boolean;
    // A tiny pickle can reuse a large coordset or repeat a static molecule
    // across many states. Bound materialized work independently of file size.
    remaining: number;
}

function appendState(output: AtomSpec[], mol: Molecule, state: number, ctx: Context) {
    const objectSetting = (id: number) => mol.settings.get(id) ?? ctx.settings.get(id);
    if (mol.states.length > 1 && objectSetting(Setting.AllStates))
        ctx.unsupported.add('simultaneous display of all states');
    const staticObject = mol.states.length === 1 && (objectSetting(Setting.StaticSingletons) ?? true);
    const stateIndex = staticObject ? 0 : state - 1;
    const set = mol.states[stateIndex];
    if (set == null) return;
    const n = set[0];
    if (!Number.isSafeInteger(n) || n < 0 || n > mol.atomCount) throw new Error('Invalid PSE coordinate count');
    ctx.remaining -= n + mol.bondCount + 1;
    if (ctx.remaining < 0) throw new Error('PSE exceeds decoded molecule size limit');
    const coords = coordinateArray(set[2], n * 3);
    const indices = coordinateArray(set[3], n, true);
    const coordsByAtom = new Map<number, number>();
    for (let i = 0; i < n; i++) {
        const index = indices[i];
        if (!Number.isInteger(index) || index < 0 || index >= mol.atomCount || coordsByAtom.has(index))
            throw new Error('Invalid PSE coordinate-to-atom index');
        coordsByAtom.set(index, i);
    }
    // PyMOL allows sparse/reordered coordsets. Keep the stored atom order
    // (also the polymer backbone order used for cartoons).
    const ids = Array.from(coordsByAtom.keys()).sort((a, b) => a - b);
    const offset = output.length;
    const dest = new Map<number, number>();
    const settings = sessionSettings(set[7]);
    const setting = (id: number) => settings.get(id) ?? objectSetting(id);
    const stateMatrix = setting(Setting.MatrixMode) > 0 && set[6]?.[0] ? matrix(set[6][0]) : undefined;
    const objectMatrix = mol.header[7] ? matrix(mol.header[11]) : undefined;
    const rawAtoms: PymolAtom[] = [];
    for (const id of ids) {
        const i = coordsByAtom.get(id) * 3;
        let x = coords[i], y = coords[i + 1], z = coords[i + 2];
        if (![x, y, z].every(Number.isFinite)) throw new Error('Invalid PSE coordinates');
        if (stateMatrix) [x, y, z] = transform(stateMatrix, x, y, z, false);
        if (objectMatrix) [x, y, z] = transform(objectMatrix, x, y, z, true);
        if ((stateMatrix || objectMatrix) && ![x, y, z].every(Number.isFinite))
            throw new Error('Invalid PSE transformed coordinates');
        const a = mol.atom(id);
        const elem = a.elem || 'X';
        if (typeof elem !== 'string') throw new Error('Invalid PSE atom element');
        const index = output.length;
        dest.set(id, index);
        output.push({
            x, y, z, index, atom: a.atom, elem: elem[0].toUpperCase() + elem.slice(1).toLowerCase(),
            resn: a.resn, resi: a.resi, chain: a.chain, icode: a.icode || ' ', altLoc: a.altLoc || ' ',
            rescode: String(a.resi) + (a.icode ? '^' + a.icode : ''), reschain: mol.ordinal,
            ss: a.ss === 'H' ? 'h' : a.ss === 'S' ? 's' : 'c', b: a.b, hetflag: a.hetflag,
            serial: a.serial, bonds: [], bondOrder: [], singleBonds: true,
            properties: {
                pymolObject: mol.name, segi: a.segi, occupancy: a.q, partialCharge: a.partialCharge,
                charge: a.partialCharge, formalCharge: a.formalCharge
            },
            color: ctx.parseStyle ? ctx.color(a.color === -5 ? mol.header[2] : a.color) : undefined
        });
        rawAtoms.push(a);
    }
    for (let i = 0; i < mol.bondCount; i++) {
        const [a, b, order] = mol.bond(i);
        if (!Number.isInteger(a) || !Number.isInteger(b) || a < 0 || a >= mol.atomCount || b < 0 || b >= mol.atomCount)
            throw new Error('Invalid PSE bond endpoint');
        if (!Number.isInteger(order) || order < 0 || order > 4) throw new Error('Invalid PSE bond order');
        const first = dest.get(a), second = dest.get(b);
        if (first === undefined || second === undefined || first === second) continue;
        output[first].bonds.push(second);
        output[second].bonds.push(first);
        output[first].bondOrder.push(order);
        output[second].bondOrder.push(order);
        if (order > 1) output[first].singleBonds = output[second].singleBonds = false;
    }
    if (ctx.parseStyle) rawAtoms.forEach((a, i) => {
        const unique = ctx.unique.get(a.unique);
        applyStyles(output[offset + i], a, ctx.color, mol.header[2],
            id => (id === Setting.Valence ? undefined : unique?.get(id)) ?? setting(id), ctx.unsupported);
    });
}

/** Read molecular data and supported display representations from a PyMOL session.
 * Accepts binary data or a base64-encoded string. Defaults to one merged scene at
 * the saved state. Use multimodel to separate molecules, or frames to load all states.
 * Use {@link GLViewer#addPymolSession} to also restore the saved view, background,
 * transparency mode, labels, distances, and molecular surfaces.
 * @category Parsers
 * @example
   $3Dmol.getbin('data/example.pse', async function(data) {
      await viewer.addPymolSession(data);
      viewer.render();
  });
 */
export function PSE(data: ArrayBuffer | Uint8Array | string, options: ParserOptionsSpec = {}): Models {
    const session = decodePSEPickle(typeof data === 'string' ? base64ToArray(data) : data);
    if (!Array.isArray(session.names)) throw new Error('Invalid PSE: missing session names');
    const ctx: Context = {
        color: pymolPalette(session.colors), settings: sessionSettings(session.settings),
        unique: new Map(), unsupported: new Set(), parseStyle: options.parseStyle !== false, remaining: 2_000_000
    };
    for (const [id, settings] of session.unique_settings || []) ctx.unique.set(id, sessionSettings(settings));
    const state = ctx.settings.get(Setting.State) || 1;
    if (!Number.isSafeInteger(state) || state < 1) throw new Error('Invalid PSE state number');
    const scene: PSESceneMetadata = {
        state, backgroundColor: ctx.color(ctx.settings.get(Setting.Background)) ?? 0,
        transparencyMode: transparencyModes.get(ctx.settings.get(Setting.TransparencyMode)),
        view: Array.isArray(session.view) && session.view.every(Number.isFinite) ? session.view : undefined,
        distances: [], unsupported: []
    };
    const result = [] as unknown as Models;
    result.pymol = scene;
    result.modelData = [];
    const molecules: Molecule[] = [];
    for (const entry of visibleObjects(session.names)) {
        if (entry[4] === 1) molecules.push(molecule(entry, molecules.length));
        else if (entry[4] === 4 && ctx.parseStyle) {
            for (const distance of readPymolDistances(entry[5], state, ctx.color, ctx.unsupported, ctx.settings))
                scene.distances.push(distance);
        } else if (entry[4] !== 12 && entry[4] !== 4) {
            ctx.unsupported.add(skippedObjectTypes.get(entry[4]) ?? 'object type ' + entry[4]);
        }
    }
    const append = (objects: Molecule[], number: number, name?: string) => {
        const output: AtomSpec[] = [];
        for (const m of objects) appendState(output, m, m.settings.get(Setting.State) || number, ctx);
        result.push(output);
        result.modelData.push({ name, pymol: scene });
    };
    if (options.frames && !options.onemol) {
        const count = molecules.reduce((max, m) => Math.max(max, m.states.length), 0);
        if (count * molecules.length > ctx.remaining) throw new Error('PSE exceeds decoded molecule size limit');
        for (let number = 1; number <= count; number++) append(molecules, number);
    } else if (options.multimodel && !options.onemol) {
        for (const m of molecules) append([m], state, m.name);
    } else append(molecules, state);
    scene.unsupported = Array.from(ctx.unsupported);
    return result;
}
