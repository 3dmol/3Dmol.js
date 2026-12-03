// Portable session records are defined by AtomInfoAsPyList, CoordSetAsPyList
// and ObjectMoleculeAsPyList in PyMOL. The optional packed records use the
// stable layouts in AtomInfoHistory.h and BondTypeHistory.h.
function invalid(field: string): never {
    throw new Error('Invalid PSE molecule: ' + field);
}

function bytes(value: unknown): Uint8Array {
    if (value instanceof Uint8Array) return value;
    // Python 2 binary strings can also consist entirely of printable bytes.
    if (typeof value === 'string') return Uint8Array.from(value, c => c.charCodeAt(0));
    return invalid('expected packed data');
}

function dataView(value: unknown) {
    const b = bytes(value);
    return new DataView(b.buffer, b.byteOffset, b.byteLength);
}

function fixedText(data: DataView, offset: number, length: number) {
    let text = '';
    for (let i = 0; i < length && data.getUint8(offset + i); i++) {
        text += String.fromCharCode(data.getUint8(offset + i));
    }
    return text;
}

function stringTable(blob: unknown) {
    const raw = bytes(blob);
    const data = new DataView(raw.buffer, raw.byteOffset, raw.byteLength);
    if (raw.length < 4) invalid('truncated packed string table');
    const count = data.getUint32(0, true);
    let cursor = 4 + count * 4;
    if (cursor > raw.length) invalid('invalid packed string count');
    const strings = new Map<number, string>();
    const decoder = new TextDecoder();
    for (let i = 0; i < count; i++) {
        const end = raw.indexOf(0, cursor);
        if (end === -1) invalid('unterminated packed string');
        const id = data.getInt32(4 + 4 * i, true);
        strings.set(id, decoder.decode(raw.subarray(cursor, end)));
        cursor = end + 1;
    }
    return strings;
}

export function repMask(value: unknown): number {
    // Older sessions used a list of flags, newer ones use a bitmask.
    if (Array.isArray(value)) {
        let mask = 0;
        for (let i = 0; i < Math.min(21, value.length); i++) if (value[i]) mask |= 1 << i;
        return mask;
    }
    return typeof value === 'number' ? value : 0;
}

export function pymolAtomReader(records: any[], count: number) {
    if (!Array.isArray(records)) invalid('missing atoms');
    if (typeof records[0] !== 'number') {
        if (records.length !== count) invalid('atom count mismatch');
        return (index: number) => {
            const r = records[index];
            if (!Array.isArray(r) || r.length < 23) invalid('incomplete atom record');
            if (!Number.isFinite(r[0]) || !Number.isFinite(r[16]) || r[16] < 0
                || typeof r[1] !== 'string' || typeof r[5] !== 'string'
                || typeof r[6] !== 'string' || typeof r[7] !== 'string') invalid('invalid atom fields');
            const label = r[9] instanceof Uint8Array ? new TextDecoder().decode(r[9]) : r[9];
            if (label != null && typeof label !== 'string') invalid('invalid atom label');
            return {
                resi: r[0], chain: r[1], altLoc: r[2], icode: String(r[3] || '').replace(/^-?\d+/, '').trim(),
                segi: r[4], resn: r[5], atom: r[6], elem: r[7], label, ss: r[10],
                b: r[14], q: r[15], vdw: r[16], partialCharge: r[17], formalCharge: r[18],
                hetflag: !!r[19], reps: repMask(r[20]), color: r[21], serial: r[22], unique: r[32]
            };
        };
    }
    if (records[0] !== 181) throw new Error('Unsupported PyMOL packed atom layout: ' + records[0]);
    const blob = dataView(records[1]);
    if (blob.byteLength !== count * 120) invalid('packed atom count mismatch');
    const names = stringTable(records[2]);
    return (index: number) => {
        const base = 120 * index;
        const int = (offset: number) => blob.getInt32(base + offset, true);
        const float = (offset: number) => blob.getFloat32(base + offset, true);
        const name = (offset: number) => names.get(int(offset)) || '';
        return {
            resi: int(40), chain: name(16), altLoc: fixedText(blob, base + 114, 2), icode: fixedText(blob, base + 106, 1).trim(),
            segi: name(12), resn: name(20), atom: name(24), elem: fixedText(blob, base + 107, 5),
            label: name(36), ss: fixedText(blob, base + 112, 2), b: float(52), q: float(56), vdw: float(60),
            partialCharge: float(64), formalCharge: blob.getInt8(base + 101), hetflag: !!(blob.getUint8(base + 100) & 1),
            reps: int(96), color: int(68), serial: int(72), unique: int(80)
        };
    };
}

export type PymolAtom = ReturnType<ReturnType<typeof pymolAtomReader>>;

export function pymolBondReader(records: any[], count: number) {
    if (!Array.isArray(records)) invalid('missing bonds');
    if (typeof records[0] !== 'number') {
        if (records.length !== count) invalid('bond count mismatch');
        return (index: number): number[] => {
            const r = records[index];
            if (!Array.isArray(r) || r.length < 3) invalid('invalid bond record');
            return r;
        };
    }
    if (records[0] !== 181) throw new Error('Unsupported PyMOL packed bond layout: ' + records[0]);
    const blob = dataView(records[1]);
    if (blob.byteLength !== count * 20) invalid('packed bond count mismatch');
    return (index: number): number[] => {
        const base = 20 * index;
        return [blob.getInt32(base, true), blob.getInt32(base + 4, true), blob.getInt8(base + 16)];
    };
}

export function coordinateArray(value: unknown, count: number, integers = false): ArrayLike<number> {
    if (Array.isArray(value)) {
        if (value.length !== count) invalid('coordinate array length');
        return value;
    }
    const view = dataView(value);
    if (view.byteLength !== count * 4) invalid('packed coordinate array length');
    const result = integers ? new Int32Array(count) : new Float32Array(count);
    for (let i = 0; i < count; i++) {
        result[i] = integers ? view.getInt32(i * 4, true) : view.getFloat32(i * 4, true);
    }
    return result;
}
