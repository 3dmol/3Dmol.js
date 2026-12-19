const fs = require('node:fs');
const path = require('node:path');
const zlib = require('node:zlib');
global.URL.createObjectURL = () => {};
const $3Dmol = require('../../build/3Dmol.js');

const fixture = name => fs.readFileSync(path.join(__dirname, 'fixtures', name));
const listSession = fixture('styled-session.pse');
const packedSession = fixture('styled-session-packed.pse');

let viewer;
beforeEach(() => {
    jest.spyOn($3Dmol.GLViewer.prototype, 'setupRenderer').mockImplementation(function () {
        const canvas = document.createElement('canvas');
        this.renderer = {
            domElement: canvas, getCanvas: () => canvas, getAspect: () => 1,
            setSize() {}, setClearColorHex() {}, setViewport() {}, dispose() {},
            supportedExtensions: () => ({}), render() {}
        };
    });
    const element = document.createElement('div');
    document.body.append(element);
    viewer = new $3Dmol.GLViewer(element, {nomouse: true});
});
afterEach(() => {
    viewer.destroy();
    document.body.replaceChildren();
    jest.restoreAllMocks();
});

test.each([['list', listSession], ['packed', packedSession]])(
    'addModel restores the saved molecule coordinates, styles and bonds (%s records)', (_, bytes) => {
        const model = viewer.addModel(bytes, 'session.pse');
        const atoms = model.selectedAtoms({});
        expect(atoms.map(a => a.atom)).toEqual(['C1', 'O1', 'N1', 'ZN']);
        expect(atoms.map(a => [a.x, a.y, a.z])).toEqual([
            [1, 2, 7], [2.25, 2, 7], [3, 0, 1], [3, 0, -1]
        ]);
        expect(atoms.map(a => a.properties.pymolObject)).toEqual(['pair', 'pair', 'marker', 'marker']);
        expect(atoms[0]).toMatchObject({chain: 'Q', resi: 12, icode: 'A', resn: 'LIG', b: 17.5});
        expect(atoms.map(a => a.bonds)).toEqual([[1], [0], [3], [2]]);
        expect(atoms.map(a => a.bondOrder)).toEqual([[2], [2], [1], [1]]);
        expect(atoms.map(a => a.color)).toEqual([0xff8000, 0xff0000, 0x000000, 0x0000ff]);
        expect(atoms.every((a, i) => i < 2 ? a.style.stick : a.style.sphere)).toBe(true);
        expect(atoms[0].style.stick).toMatchObject({aromaticStyle: 'inset', singleBonds: false});
    }
);

test('addModels keeps object-local bonds and addModelsAsFrames keeps static objects across states', async () => {
    const [pair, marker] = viewer.addModels(listSession, 'pse');
    expect(viewer.getModels()).toHaveLength(2);
    expect(pair.selectedAtoms({}).map(a => a.z)).toEqual([7, 7]);
    expect(marker.selectedAtoms({}).map(a => a.bonds)).toEqual([[1], [0]]);

    const trajectory = viewer.addModelsAsFrames(listSession, 'pse');
    expect(trajectory.getNumFrames()).toBe(2);
    expect(trajectory.selectedAtoms({}).map(a => a.z)).toEqual([3, 3, 1, -1]);
    await trajectory.setFrame(1);
    expect(trajectory.selectedAtoms({}).map(a => a.z)).toEqual([7, 7, 1, -1]);
    expect(trajectory.selectedAtoms({}).map(a => a.bonds)).toEqual([[1], [0], [3], [2]]);
});

test.each([
    ['snapshot.pse', zlib.deflateSync(listSession)],
    ['snapshot.PSE.gz', zlib.gzipSync(listSession)],
    ['pse', listSession.toString('base64')]
])(
    'accepts compressed or base64 input through the public loader (%s)', (format, data) => {
        expect(viewer.addModel(data, format).selectedAtoms({}).map(a => a.atom))
            .toEqual(['C1', 'O1', 'N1', 'ZN']);
    }
);

test('reads the legacy binary session included with the browser examples', () => {
    const bytes = fs.readFileSync(path.join(__dirname, '../auto/data/example.pse'));
    const [rec, lig] = viewer.addModels(bytes, 'pse');
    expect(rec.selectedAtoms({})).toHaveLength(6018);
    expect(lig.selectedAtoms({})).toHaveLength(34);
    expect(rec.selectedAtoms({})[0]).toMatchObject({chain: 'A', resn: 'GLY', resi: 128, atom: 'N'});
    expect(rec.selectedAtoms({})[13]).toMatchObject({atom: 'CA', ss: 's', style: {cartoon: {}}});
    expect(lig.selectedAtoms({})[0]).toMatchObject({chain: 'A', resn: 'L08', resi: 328, atom: 'C1'});
    const aromatic = lig.selectedAtoms({}).filter(atom => atom.bondOrder.includes(4));
    expect(aromatic.length).toBeGreaterThan(0);
    expect(aromatic.every(atom => atom.style.stick.aromaticStyle === 'inset'
        && atom.style.stick.singleBonds === false)).toBe(true);
});

test('reports unsupported graphics by type and honors disabled ancestor groups', () => {
    const parsed = $3Dmol.Parsers.pse(listSession, {multimodel: true});
    expect(parsed.pymol.unsupported).toEqual(['compiled graphics objects (CGO)']);
    expect(parsed.modelData.map(item => item.name)).toEqual(['pair', 'marker']);
});

test('rejects invalid sessions before adding a model', () => {
    expect(() => viewer.addModel(listSession.subarray(0, 80), 'pse')).toThrow(/PSE/i);
    expect(() => viewer.addModel(Buffer.from('cother\nOpaqueType\n.'), 'pse')).toThrow(/GLOBAL/i);
    // A protocol-1 dictionary whose names entry points back to itself.
    const cyclic = Buffer.from('7d710055056e616d65736800732e', 'hex');
    expect(() => viewer.addModel(cyclic, 'pse')).toThrow(/PSE/i);
    expect(viewer.getModels()).toHaveLength(0);
});
