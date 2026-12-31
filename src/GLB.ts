import { Geometry, GeometryGroup, Line, Material, Matrix4, Object3D } from "./WebGL";

// glTF 2.0 uses linear vertex colors, while 3Dmol passes display RGB to WebGL.
function linear(c: number) {
    c = Math.max(0, Math.min(1, c));
    return c <= 0.04045 ? c / 12.92 : Math.pow((c + 0.055) / 1.055, 2.4);
}

function align4(bytes: number) {
    return Math.ceil(bytes / 4) * 4;
}

/** Encode plain 3Dmol geometry as a single, self-contained binary glTF 2.0 scene. */
export function encodeGLB(roots: Object3D[]): ArrayBuffer {
    const nodes = [], meshes = [], materials = [], accessors = [], bufferViews = [];
    const data: Uint8Array[] = [];
    let length = 0;

    function accessor(array: Float32Array | Uint16Array, bounds = {}) {
        const indices = array instanceof Uint16Array;
        const bufferView = bufferViews.length;
        bufferViews.push({ buffer: 0, byteOffset: length, byteLength: array.byteLength,
            target: indices ? 34963 : 34962 }); // ELEMENT_ARRAY_BUFFER / ARRAY_BUFFER
        data.push(new Uint8Array(array.buffer, array.byteOffset, array.byteLength));
        length += align4(array.byteLength);
        return accessors.push({
            bufferView, componentType: indices ? 5123 : 5126, // UNSIGNED_SHORT / FLOAT
            type: indices ? 'SCALAR' : 'VEC3', count: indices ? array.length : array.length / 3,
            ...bounds
        }) - 1;
    }

    function primitive(group: GeometryGroup, line: boolean, wireframe: boolean) {
        const lines = line || wireframe;
        const count = wireframe ? group.lineidx : group.faceidx;
        if (!group.vertices || (!line && !count)) return null;

        // Spheres and cylinder caps reserve unused vertices with zero normals.
        // Only write referenced vertices so these don't affect bounds or shading.
        const indices = line ? null : (wireframe ? group.lineArray : group.faceArray).slice(0, count);
        const remap = new Int32Array(group.vertices);
        if (indices) {
            remap.fill(-1);
            for (const index of indices) remap[index] = 0;
        }
        let vertices = 0;
        for (let i = 0; i < remap.length; i++) {
            if (remap[i] !== -1) remap[i] = vertices++;
        }
        const positions = new Float32Array(vertices * 3);
        const colors = group.colorArray && new Float32Array(vertices * 3);
        let normals = !lines && group.normalArray ? new Float32Array(vertices * 3) : null;
        const min = [Infinity, Infinity, Infinity], max = [-Infinity, -Infinity, -Infinity];
        for (let i = 0; i < group.vertices; i++) {
            if (remap[i] === -1) continue;
            const src = i * 3, dst = remap[i] * 3;
            for (let axis = 0; axis < 3; axis++) {
                const value = group.vertexArray[src + axis];
                positions[dst + axis] = value;
                min[axis] = Math.min(min[axis], value);
                max[axis] = Math.max(max[axis], value);
                if (colors) colors[dst + axis] = linear(group.colorArray[src + axis]);
            }
            if (normals) {
                const a = group.normalArray;
                const n = Math.hypot(a[src], a[src + 1], a[src + 2]);
                if (!n) normals = null; // Let the reader generate flat normals.
                else for (let j = 0; j < 3; j++) normals[dst + j] = a[src + j] / n;
            }
        }
        const attributes: Record<string, number> = { POSITION: accessor(positions, { min, max }) };
        if (colors) attributes.COLOR_0 = accessor(colors);
        if (normals) attributes.NORMAL = accessor(normals);
        if (indices) {
            for (let i = 0; i < count; i++) indices[i] = remap[indices[i]];
        }
        return {
            attributes, material: materials.length, mode: lines ? 1 : 4, // LINES / TRIANGLES
            indices: indices ? accessor(indices) : undefined
        };
    }

    // Symmetry copies share geometry and material but have different node transforms.
    const cache = new Map<Geometry, { material: Material, mesh: number }>();
    function addMesh(object: Object3D, matrix: Matrix4) {
        const { geometry, material } = object;
        if (!material.visible || material.opacity === 0) return;
        let entry = cache.get(geometry);
        if (!entry || entry.material !== material) {
            const primitives = geometry.geometryGroups
                .map(group => primitive(group, object instanceof Line, material.wireframe))
                .filter(Boolean);
            if (!primitives.length) return;
            materials.push({
                doubleSided: true, alphaMode: material.opacity < 1 ? 'BLEND' : 'OPAQUE',
                pbrMetallicRoughness: { metallicFactor: 0, baseColorFactor: [1, 1, 1, material.opacity] }
            });
            entry = { material, mesh: meshes.push({ primitives }) - 1 };
            cache.set(geometry, entry);
        }
        nodes.push({ mesh: entry.mesh, matrix: matrix.isIdentity() ? undefined : Array.from(matrix.elements) });
    }

    function visit(object: Object3D, parent: Matrix4) {
        if (!object.visible) return;
        const matrix = new Matrix4();
        matrix.multiplyMatrices(parent, object.matrix);
        if (object.geometry && object.material) addMesh(object, matrix);
        for (const child of object.children) visit(child, matrix);
    }
    for (const root of roots) visit(root, new Matrix4());

    const asset = { version: '2.0', generator: '3Dmol.js' };
    const document = nodes.length ? {
        asset, scene: 0, scenes: [{ nodes: nodes.map((_, i) => i) }], nodes,
        meshes, materials, accessors, bufferViews, buffers: [{ byteLength: length }]
    } : { asset, scene: 0, scenes: [{}] };

    // GLB header, space-padded JSON chunk, and optional zero-padded BIN chunk.
    const json = new TextEncoder().encode(JSON.stringify(document));
    const jsonLength = align4(json.length);
    const bytes = new Uint8Array(20 + jsonLength + (length ? 8 + length : 0));
    const header = new DataView(bytes.buffer);
    header.setUint32(0, 0x46546c67, true); // glTF
    header.setUint32(4, 2, true);
    header.setUint32(8, bytes.length, true);
    header.setUint32(12, jsonLength, true);
    header.setUint32(16, 0x4e4f534a, true); // JSON
    bytes.set(json, 20);
    bytes.fill(0x20, 20 + json.length, 20 + jsonLength);
    if (length) {
        header.setUint32(20 + jsonLength, length, true);
        header.setUint32(24 + jsonLength, 0x004e4942, true); // BIN
        data.forEach((chunk, i) => bytes.set(chunk, 28 + jsonLength + bufferViews[i].byteOffset));
    }
    return bytes.buffer;
}
