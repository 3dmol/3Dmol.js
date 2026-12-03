// PyMOL stores palette indices rather than RGB for most colors. Named
// entries are stable, with five 1000-step spectra and two gray ramps between
// the two blocks (PyMOL layer1/Color.cpp, ColorReset).
function palette(values: string): number[] {
    return values.trim().split(/\s+/).map(hex => parseInt(hex, 16));
}

const basic = palette(`
ffffff 000000 0000ff 00ff00 ff0000 00ffff ffff00 ffff00 ff00ff ff9999 80ff80 8080ff ff0080 ff8000 80ff00 00ff80
8000ff 0080ff c4b200 bf00bf 00bfbf 993333 339933 4040a6 808080 808080 33ff33 3333ff ff4d4d e5e5e5 ffb233 e5c640
ff3333 33ff33 4d4dff ffff33 ffde5e ff8c26 1a1aff 331ae5 4d1acc 661ab2 801a99 991a80 b21a66 cc1a4d e51a33 ff1a1a
ffa6d9 b22121 8e391c a6522b fcd1a6 ff80ff`);
const extended = palette(`
ffff80 80ffff ff8080 a6e5a6 99991a 991a99 1a9999 bfbfff ffcc80 ccffff 66b2b2 85bf00 b24d66 b88c4d 8cb266 8c4099
b28080 ff6b6b ffbfde 40ffbf bfff40 3380cc d9d9ff d93380 ba8c85 d9ffff cc80ff c2ff00 ffb5b5 b3ffff b3e3f5 ab5cf2
8aff00 bfa6a6 f0c8a0 ff8000 1ff01f 80d1e3 8f40d4 3dff00 e6e6e6 bfc2c7 a6a6ab 8a99c7 9c7ac7 e06633 f090a0 50d050
c88033 7d80b0 c28f8f 668f8f bd80e3 ffa100 a62929 5cb8d1 702eb0 00ff00 94ffff 94e0e0 73c2c9 54b5b5 3b9e9e 248f8f
0a7d8c 006985 c0c0c0 ffd98f a67573 668080 9e63b5 d47a00 940094 429eb0 57178f 00c900 70d4ff ffffc7 d9ffc7 c7ffc7
a3ffc7 8fffc7 61ffc7 45ffc7 30ffc7 1fffc7 00ff9c 00e675 00d452 00bf38 00ab24 4dc2ff 4da6ff 2194d6 267dab 266696
175487 d0d0e0 ffd123 b8b8d0 a6544d 575961 9e4fb5 ab5c00 754f45 428296 420066 007d00 70abfa 00baff 00a1ff 008fff
0080ff 006bff 545cf2 785ce3 8a4fe3 a136d4 b31fd4 b31fba b30da6 bd0d87 c70066 cc0059 d1004f d90045 e00038 e6002e
eb0026 e5e5e5 808080 e5e5e5`);
const complementary = palette('ffff00 0000ff ff0000 00ff00 ff00ff 00ffff ffff00 00ff00 0000ff ff00ff ffff00 ff0000 00ffff');
const spectra = [
    palette('ff00ff 0000ff 00ffff 00ff00 ffff00 ff0000 ff00ff'),
    palette('ffff00 00ff00 00ffff 0000ff ff00ff ff0000 ffff00'),
    complementary,
    complementary.flatMap((c, i) => i ? [0xffffff, c] : [c]),
    palette('ff00ff cc00ff 8000ff 0000ff 0000ff 0033ff 0080ff 00ccff 00ffff 00ffcc 00ff80 00ff33 00ff00 33ff00 80ff00 ccff00 ffff00 ffe600 ffbf00 ff9900 ff8000 ff6600 ff4d00 ff3300 ff0000 ff0000 ff0080 ff00cc ff00ff')
];

function spectrum(stops: number[], step: number) {
    const p = step * (stops.length - 1) / 1000;
    const left = stops[Math.floor(p)], right = stops[Math.ceil(p)], mix = p % 1;
    let rgb = 0;
    for (const shift of [16, 8, 0]) {
        rgb |= Math.round(((left >> shift) & 255) * (1 - mix) + ((right >> shift) & 255) * mix) << shift;
    }
    return rgb;
}

function rgbValue(rgb: number[]) {
    return rgb.reduce((color, component) => (color << 8) + Math.round(255 * Math.max(0, Math.min(1, component))), 0);
}

export function pymolPalette(records: any[]) {
    const custom = new Map<number, number>();
    for (const record of records || []) {
        if (Array.isArray(record?.[2]) && record[2].length === 3 && record[2].every(Number.isFinite)) {
            custom.set(record[1], rgbValue(record[2]));
        }
    }
    return (index: number): number | undefined => {
        if (!Number.isInteger(index) || index < 0) return undefined;
        if (custom.has(index)) return custom.get(index);
        if ((index & 0xc0000000) === 0x40000000) return index & 0xffffff;
        if (index < 54) return basic[index];
        if (index < 154) return Math.round(255 * (index - 54) / 99) * 0x10101;
        if (index === 154) return 0xff33cc;
        if (index < 4155) return spectrum(spectra[Math.floor((index - 155) / 1000)], (index - 155) % 1000);
        if (index === 4155) return 0x1a1a99;
        if (index < 4256) return Math.round(255 * (index - 4156) / 99) * 0x10101;
        if (index < 5256) return spectrum(spectra[4], index - 4256);
        return extended[index - 5256];
    };
}
