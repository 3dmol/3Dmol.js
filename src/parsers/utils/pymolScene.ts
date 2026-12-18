import { Quaternion, Vector3, XYZ } from '../../WebGL/math';

export interface PymolDistance {
    start: XYZ;
    end: XYZ;
    color: number;
    labelColor: number;
    digits: number;
    dashLength: number;
    gapLength: number;
    dashWidth: number;
    dashRadius: number;
    roundEnds: boolean;
    pixelScale: number;
    dynamicWidth?: { factor: number; min: number; max: number };
    dash: boolean;
    label: boolean;
}

// ObjectDistAsPyList / DistSetAsPyList. A pair is two consecutive XYZ points.
export function readPymolDistances(payload: any[], state: number,
    resolveColor: (index: number) => number | undefined, unsupported: Set<string>,
    globals: Map<number, number>): PymolDistance[] {
    const header = payload?.[0], states = payload?.[2];
    if (!Array.isArray(header) || !Array.isArray(states)) throw new Error('Invalid PSE measurement object');
    const set = states.length === 1 ? states[0] : states[state - 1];
    if (!set) return [];
    if (set[3] || set[5]) unsupported.add('Angle and dihedral measurements');
    if (header[7]) {
        unsupported.add('Transformed measurement objects');
        return [];
    }
    const reps = header[3];
    const visible = (bit: number) => Array.isArray(reps) ? !!reps[bit] : !!(reps & (1 << bit));
    const dash = visible(10), label = visible(3);
    const points = set[1];
    if ((!dash && !label) || !set[0]) return [];
    if (!Array.isArray(points) || points.length !== 3 * set[0] || points.length % 6) {
        throw new Error('Invalid PSE distance coordinates');
    }
    const setting = (id: number) => {
        const local = header[8]?.find((row: any[]) => row?.[0] === id)?.[2];
        return Number.isFinite(local) || typeof local === 'boolean' ? Number(local) : globals.get(id);
    };
    const objectColor = resolveColor(header[2]) ?? 0xffff00;
    const color = resolveColor(setting(574)) ?? objectColor; // dash_color
    const labelIndex = setting(66) ?? -6; // label_color
    const background = resolveColor(globals.get(6)) ?? 0;
    const labelColor = labelIndex === -6 ? 0xffffff ^ background
        : labelIndex === -7 ? background : resolveColor(labelIndex) ?? objectColor;
    const distanceDigits = setting(530) ?? -1;
    const digits = Math.min(10, Math.max(0, distanceDigits < 0 ? setting(529) ?? 1 : distanceDigits));
    const dashLength = Math.max(0, setting(58) ?? 0.15);
    const gapLength = Math.max(0, setting(59) ?? 0.45);
    // dash_width is in pixels; a positive dash_radius overrides it in Angstroms.
    const dashWidth = Math.max(0, setting(107) ?? 2.5);
    const dashRadius = Math.max(0, setting(108) ?? 0);
    const roundEnds = !!(setting(280) ?? true);
    const pixelScaleSetting = globals.get(327) ?? 1.3;
    const pixelScale = pixelScaleSetting < 0 ? 1 : pixelScaleSetting;
    const dynamicWidth = (globals.get(610) ?? true) ? {
        factor: globals.get(611) ?? 0.06, min: globals.get(612) ?? 0.75, max: globals.get(613) ?? 2.5
    } : undefined;
    const distances: PymolDistance[] = [];
    for (let i = 0; i < points.length; i += 6) {
        if (!points.slice(i, i + 6).every(Number.isFinite)) throw new Error('Invalid PSE distance endpoint');
        const start = {x: points[i], y: points[i + 1], z: points[i + 2]};
        const end = {x: points[i + 3], y: points[i + 4], z: points[i + 5]};
        const lengthSq = (end.x - start.x) ** 2 + (end.y - start.y) ** 2 + (end.z - start.z) ** 2;
        if (!Number.isFinite(lengthSq)) throw new Error('Invalid PSE distance length');
        distances.push({start, end, color, labelColor, digits, dashLength, gapLength,
            dashWidth, dashRadius, roundEnds, pixelScale, dynamicWidth, label, dash});
    }
    return distances;
}

/** Match PyMOL's cylinder width at the imported view. The resulting shape is static. */
export function pymolDistanceRadius(distance: PymolDistance, pixelSize: number) {
    if (distance.dashRadius > 0) return distance.dashRadius;
    const dynamic = distance.dynamicWidth;
    const factor = dynamic ? Math.max(dynamic.min, Math.min(dynamic.max, dynamic.factor / pixelSize)) : 1;
    return Math.max(0, pixelSize * distance.pixelScale * distance.dashWidth * factor / 2);
}

/** PyMOL centers distance dashes around a gap at the midpoint. */
export function pymolDistanceSegments(distance: PymolDistance): { start: XYZ; end: XYZ }[] {
    const {start, end, dashLength, gapLength} = distance;
    const length = Math.hypot(end.x - start.x, end.y - start.y, end.z - start.z);
    if (!(length > 0) || !(dashLength > 0)) return [];
    if (!(gapLength > 0)) return [{start, end}];
    // Bound geometry independently of a session's measurement length.
    const dash = Math.max(dashLength, length / 512);
    const step = dash + gapLength;
    const half = length / 2;
    const point = (offset: number): XYZ => {
        const fraction = 0.5 + offset / length;
        return {x: start.x + (end.x - start.x) * fraction,
            y: start.y + (end.y - start.y) * fraction, z: start.z + (end.z - start.z) * fraction};
    };
    const segments: { start: XYZ; end: XYZ }[] = [];
    for (let used = 0; half - used > gapLength; used += step) {
        const from = used + gapLength / 2;
        const to = from + Math.min(dash, half - used - gapLength);
        segments.push({start: point(from), end: point(to)}, {start: point(-from), end: point(-to)});
    }
    return segments;
}

// SceneGetView stores a column-major rotation followed by the camera-space
// translation, model-space pivot, absolute clip distances and signed FOV.
export function pymolCamera(view: number[], cameraZ: number) {
    if (!Array.isArray(view) || view.length !== 25 || !view.every(Number.isFinite)) return;
    const m = view, trace = m[0] + m[5] + m[10];
    let q: Quaternion;
    if (trace > 0) {
        const s = 2 * Math.sqrt(1 + trace);
        q = new Quaternion((m[6] - m[9]) / s, (m[8] - m[2]) / s, (m[1] - m[4]) / s, s / 4);
    } else if (m[0] >= m[5] && m[0] >= m[10]) {
        const s = 2 * Math.sqrt(1 + m[0] - m[5] - m[10]);
        q = new Quaternion(s / 4, (m[1] + m[4]) / s, (m[8] + m[2]) / s, (m[6] - m[9]) / s);
    } else if (m[5] >= m[10]) {
        const s = 2 * Math.sqrt(1 + m[5] - m[0] - m[10]);
        q = new Quaternion((m[1] + m[4]) / s, s / 4, (m[6] + m[9]) / s, (m[8] - m[2]) / s);
    } else {
        const s = 2 * Math.sqrt(1 + m[10] - m[0] - m[5]);
        q = new Quaternion((m[8] + m[2]) / s, (m[6] + m[9]) / s, s / 4, (m[1] - m[4]) / s);
    }
    q.normalize();
    const pan = new Vector3(m[16], m[17], 0).applyQuaternion(q.clone().conjugate());
    return {
        view: [pan.x - m[19], pan.y - m[20], pan.z - m[21], cameraZ + m[18], q.x, q.y, q.z, q.w, 0, 0],
        near: m[22] + m[18], far: m[23] + m[18],
        // Legacy sessions encode only the projection in the final value.
        fov: Math.abs(m[24]) > 1 && Math.abs(m[24]) < 180 ? Math.abs(m[24]) : 20,
        orthographic: m[24] > 0.5
    };
}
