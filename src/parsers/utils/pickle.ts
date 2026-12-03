import { Inflate } from "pako";

// PyMOL sessions are normally binary protocol 1 pickles, even in Python 3.
// Decode only the wire values used by sessions. Never import a pickle GLOBAL
// or execute a constructor, reduction function, persistent ID, or object hook.
const MAX_BYTES = 128 * 1024 * 1024;
const MAX_OPERATIONS = 8 * 1024 * 1024;
const MAX_ENTRIES = 1024 * 1024;
const MAX_DEPTH = 128;
const storageType = Symbol("PyMOL session storage");
const byteEncoder = Symbol("pickle latin-1 byte encoding");
const emptyBytes = Symbol("pickle bytes");

function invalid(message: string): never {
    throw new Error("PSE: " + message);
}

function isDictionary(value: any): boolean {
    return value !== null && typeof value === "object" && Object.getPrototypeOf(value) === null;
}

// Python memo references preserve identity. A tiny pickle can therefore
// describe cycles or exponentially many occurrences of one record. Bound the
// expanded scene before passing any of it to code which iterates its records.
function checkExpandedSize(root: any) {
    let remaining = MAX_BYTES * 2;
    function visit(value: any, depth: number) {
        if (depth > MAX_DEPTH) invalid("recursive or excessively nested session");
        remaining -= 16;
        if (typeof value === "string") remaining -= 2 * value.length;
        if (value instanceof Uint8Array) remaining -= value.byteLength;
        if (remaining < 0) invalid("expanded session exceeds size limit");
        if (Array.isArray(value)) {
            for (const item of value) visit(item, depth + 1);
        } else if (isDictionary(value)) {
            for (const key in value) {
                remaining -= 2 * key.length;
                visit(value[key], depth + 1);
            }
        }
    }
    visit(root, 0);
}

function compressed(bytes: Uint8Array): boolean {
    return (bytes[0] === 0x1f && bytes[1] === 0x8b) ||
        ((bytes[0] & 0x0f) === 8 && (bytes[0] >> 4) <= 7 && (bytes[0] * 256 + bytes[1]) % 31 === 0);
}

function decompress(bytes: Uint8Array): Uint8Array {
    const inflater = new Inflate();
    let size = 0;
    const collectChunk = inflater.onData.bind(inflater);
    inflater.onData = chunk => {
        size += chunk.byteLength;
        if (size > MAX_BYTES) invalid("decompressed file exceeds size limit");
        collectChunk(chunk);
    };
    if (!inflater.push(bytes, true) || !(inflater.result instanceof Uint8Array)) {
        invalid("invalid compressed session");
    }
    return inflater.result as Uint8Array;
}

function decode(bytes: Uint8Array): any {
    const data = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
    const text = new TextDecoder("utf-8", {fatal: true, ignoreBOM: true});
    const stack: any[] = [];
    const marks: number[] = [];
    const memo = new Map<number, any>();
    const storage = new WeakSet<object>();
    let offset = 0;
    let operations = 0;
    let reconstructedBytes = 0;
    let containers = 0;

    function push(value: any) {
        if (value !== null && typeof value === "object" && ++containers > MAX_ENTRIES) {
            invalid("too many pickle containers");
        }
        if (stack.length >= MAX_ENTRIES) invalid("pickle stack exceeds size limit");
        stack.push(value);
    }

    function take(length: number): number {
        if (!Number.isSafeInteger(length) || length < 0 || length > bytes.length - offset) {
            invalid("truncated pickle data");
        }
        const start = offset;
        offset += length;
        return start;
    }
    function byte() { return bytes[take(1)]; }
    function uint32() { return data.getUint32(take(4), true); }
    function block(length: number) { return bytes.subarray(take(length), offset); }
    function line() {
        const end = bytes.indexOf(10, offset);
        if (end === -1) invalid("unterminated pickle operand");
        const value = text.decode(block(end - offset));
        offset++;
        return value;
    }
    // Each MARK delimits a sub-stack. No operation may pop past it.
    function top() {
        if (stack.length <= (marks[marks.length - 1] || 0)) invalid("pickle stack underflow");
        return stack[stack.length - 1];
    }
    function pop() { top(); return stack.pop(); }
    function items() {
        const mark = marks.pop();
        if (mark === undefined) invalid("missing pickle MARK");
        return stack.splice(mark);
    }
    function set(dict: any, key: any, value: any) {
        if (!isDictionary(dict) || !(typeof key === "string" || typeof key === "number")) {
            invalid("unsupported dictionary or key");
        }
        dict[key] = value;
    }
    function setItems(dict: any, pairs: any[]) {
        if (pairs.length % 2) invalid("incomplete dictionary entry");
        for (let i = 0; i < pairs.length; i += 2) set(dict, pairs[i], pairs[i + 1]);
    }
    function list() {
        const value = top();
        if (!Array.isArray(value)) invalid("expected pickle list");
        return value;
    }
    function remember(index: number) {
        if (memo.size >= MAX_ENTRIES) invalid("pickle memo exceeds size limit");
        memo.set(index, top());
    }
    function recall(index: number) {
        if (!memo.has(index)) invalid("undefined pickle memo entry");
        push(memo.get(index));
    }
    function globalRef(module: any, name: any) {
        if (module === "pymol" && name === "Session_Storage") return storageType;
        if (module === "_codecs" && name === "encode") return byteEncoder;
        if ((module === "builtins" || module === "__builtin__") && name === "bytes") return emptyBytes;
        invalid("unsupported pickle GLOBAL");
    }
    function construct(type: any, args: any[]) {
        if (!Array.isArray(args)) invalid("invalid pickle constructor arguments");
        if (type === storageType && args.length === 0) {
            const record = Object.create(null);
            storage.add(record);
            return record;
        }
        if (type === emptyBytes && args.length === 0) return new Uint8Array(0);
        // Python 3 represents bytes in older protocols with this exact reduction.
        if (type === byteEncoder && args.length === 2 && args[1] === "latin1" && typeof args[0] === "string") {
            const value: string = args[0];
            reconstructedBytes += value.length;
            if (reconstructedBytes > MAX_BYTES) invalid("byte strings exceed size limit");
            const out = new Uint8Array(value.length);
            for (let i = 0; i < out.length; i++) {
                const code = value.charCodeAt(i);
                if (code > 255) invalid("invalid latin-1 byte string");
                out[i] = code;
            }
            return out;
        }
        invalid("unsupported pickle construction");
    }

    while (offset < bytes.length) {
        if (++operations > MAX_OPERATIONS) invalid("pickle exceeds operation limit");
        const op = byte();
        switch (op) {
            case 0x80: // PROTO
                if (byte() > 5) invalid("unsupported pickle protocol");
                break;
            case 0x95: { // FRAME: subsequent instructions are in this same stream.
                const length = uint32();
                if (uint32() !== 0 || length > bytes.length - offset) invalid("invalid pickle frame");
                break;
            }
            case 0x28: // MARK
                if (marks.length >= MAX_DEPTH) invalid("excessively nested pickle");
                marks.push(stack.length);
                break;
            case 0x4e: push(null); break; // NONE
            case 0x88: push(true); break;
            case 0x89: push(false); break;
            case 0x4b: push(byte()); break; // BININT1
            case 0x4d: push(data.getUint16(take(2), true)); break;
            case 0x4a: push(data.getInt32(take(4), true)); break;
            case 0x47: push(data.getFloat64(take(8))); break;
            case 0x49: // protocol 1 still uses INT for Python bools
            case 0x4c: { // LONG: decimal digits followed by L
                const operand = line();
                const value = op === 0x4c ? operand.replace(/L$/, "") : operand;
                if (!/^-?\d+$/.test(value) || !Number.isSafeInteger(Number(value))) invalid("invalid pickle integer");
                push(operand === "00" ? false : operand === "01" ? true : Number(value));
                break;
            }
            case 0x8a: // LONG1 and LONG4, little-endian signed integers
            case 0x8b: {
                const digits = block(op === 0x8a ? byte() : uint32());
                let n = digits[digits.length - 1] >= 128 ? -1 : 0;
                for (let i = digits.length - 1; i >= 0; i--) {
                    n = n * 256 + digits[i];
                    if (!Number.isSafeInteger(n)) invalid("integer outside supported range");
                }
                push(n);
                break;
            }
            case 0x55: // Python 2 SHORT_BINSTRING and BINSTRING: text or raw bytes
            case 0x54: {
                const value = block(op === 0x55 ? byte() : uint32());
                push(value.every(c => c > 8 && c < 127) ? text.decode(value) : value);
                break;
            }
            case 0x58: push(text.decode(block(uint32()))); break; // BINUNICODE
            case 0x8c: push(text.decode(block(byte()))); break; // SHORT_BINUNICODE
            case 0x42: push(block(uint32())); break; // BINBYTES
            case 0x43: push(block(byte())); break;
            case 0x5d: // EMPTY_LIST and EMPTY_TUPLE
            case 0x29: push([]); break;
            case 0x6c: // LIST and TUPLE
            case 0x74: push(items()); break;
            case 0x85: push([pop()]); break; // TUPLE1
            case 0x86: { const b = pop(); push([pop(), b]); break; }
            case 0x87: { const c = pop(), b = pop(); push([pop(), b, c]); break; }
            case 0x61: { const value = pop(); list().push(value); break; } // APPEND
            case 0x65: { // APPENDS; spread would overflow the JS call stack for large sessions.
                const values = items(), target = list();
                for (const value of values) target.push(value);
                break;
            }
            case 0x7d: push(Object.create(null)); break; // EMPTY_DICT
            case 0x64: {
                const dict = Object.create(null);
                setItems(dict, items());
                push(dict);
                break;
            }
            case 0x73: { const value = pop(), key = pop(); set(top(), key, value); break; }
            case 0x75: { const values = items(); setItems(top(), values); break; }
            case 0x71: remember(byte()); break; // BINPUT
            case 0x72: remember(uint32()); break; // LONG_BINPUT
            case 0x94: remember(memo.size); break; // MEMOIZE
            case 0x68: recall(byte()); break;
            case 0x6a: recall(uint32()); break;
            case 0x63: push(globalRef(line(), line())); break;
            case 0x93: { const name = pop(); push(globalRef(pop(), name)); break; }
            case 0x6f: { // OBJ, used by Python 2 for pymol.Session_Storage
                const args = items();
                push(construct(args.shift(), args));
                break;
            }
            case 0x52: // REDUCE and NEWOBJ
            case 0x81: { const args = pop(); push(construct(pop(), args)); break; }
            case 0x62: { // BUILD: PyMOL's user namespace is irrelevant to the rendered scene.
                const state = pop();
                if (!storage.has(top()) || !isDictionary(state)) invalid("unsupported pickle BUILD");
                break;
            }
            case 0x2e: // STOP
                if (stack.length !== 1 || marks.length || offset !== bytes.length) invalid("invalid end of pickle");
                return stack[0];
            default: invalid("unsupported pickle opcode 0x" + op.toString(16));
        }
    }
    invalid("missing end of pickle");
}

/** Read only the data portion of a PyMOL session, including legacy session_compression. */
export function decodePSEPickle(input: ArrayBuffer | Uint8Array): Record<string, any> {
    const bytes = ArrayBuffer.isView(input) ? input : new Uint8Array(input);
    if (bytes.byteLength > MAX_BYTES) invalid("file exceeds size limit");
    let session = decode(compressed(bytes) ? decompress(bytes) : bytes);
    if (session instanceof Uint8Array && compressed(session)) session = decode(decompress(session));
    if (!isDictionary(session)) invalid("expected session dictionary");
    checkExpandedSize(session);
    return session;
}
