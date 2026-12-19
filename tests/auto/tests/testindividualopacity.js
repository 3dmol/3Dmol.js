// Individual alpha sweeps: spheres and double-bond halves/caps share one model.
// Cartoon opacity is varied by chain; line/cross opacity is varied by model,
// since those styles do not support independent per-atom alpha within a model.
var container = document.getElementById('gldiv');
container.style.width = '780px'; container.style.height = '650px';
var panels = $3Dmol.createViewerGrid(container, { rows: 1, cols: 3, control_all: true },
    { backgroundColor: 'white', disableFog: true })[0];
var modes = ['single', 'weighted', 'hybrid'], values = [0, 0.25, 0.5, 0.75, 1];
var animated = [], surfaces = [];
$3Dmol.setSyncSurface(true);
panels.forEach(function (panel, column) {
    panel.setTransparencyMode(modes[column]); panel.setProjection('orthographic');
    panel.addLabel(modes[column], { useScreen: true, position: { x: 10, y: 10, z: 0 },
        fontSize: 17, fontColor: 'black', showBackground: false });
    panel.addLabel('0   .25   .5   .75   1', { useScreen: true, position: { x: 10, y: 35, z: 0 },
        fontSize: 13, fontColor: 'black', showBackground: false });
    var spheres = panel.addModel(), sticks = panel.addModel(), peptide = panel.addModel();
    var sphereAtoms = [], stickAtoms = [], peptideAtoms = [];
    values.forEach(function (opacity, index) {
        var x = (index - 2) * 4.5, first = stickAtoms.length, chain = String.fromCharCode(65 + index);
        sphereAtoms.push({ elem: 'C', x: x, y: 12, z: 0, bonds: [], bondOrder: [], targetAlpha: opacity });
        stickAtoms.push({ elem: 'C', x: x - 0.8, y: 6, z: 0, bonds: [first + 1], bondOrder: [2], targetAlpha: opacity });
        stickAtoms.push({ elem: 'O', x: x + 0.8, y: 6, z: 0, bonds: [first], bondOrder: [2], targetAlpha: 1 - opacity });
        for (var residue = 0; residue < 3; residue++) {
            var px = x - 1.2 + residue * 1.2, py = Math.sin(residue) * 0.25;
            peptideAtoms.push({ elem: 'C', atom: 'CA', resn: 'ALA', resi: residue + 1, chain: chain, ss: 'h',
                x: px, y: py, z: 0, bonds: [], bondOrder: [] });
            peptideAtoms.push({ elem: 'O', atom: 'O', resn: 'ALA', resi: residue + 1, chain: chain, ss: 'h',
                x: px, y: py + 0.8, z: 0.2, bonds: [], bondOrder: [] });
        }
        var wire = panel.addModel();
        wire.addAtoms([
            { elem: 'C', x: x - 1, y: -6, z: 0, bonds: [1], bondOrder: [1] },
            { elem: 'O', x: x + 1, y: -6, z: 0, bonds: [0], bondOrder: [1] }
        ]);
        wire.setStyle({}, { line: { color: 'orange', linewidth: 3, opacity: opacity },
            cross: { color: 'teal', radius: 0.7, linewidth: 3, opacity: opacity } });
        panel.addCustom({ vertexArr: [{ x: x - 1.3, y: -13, z: 0 }, { x: x + 1.3, y: -13, z: 0 }, { x: x, y: -10.5, z: 0 }],
            faceArr: [0, 1, 2], color: 'green', opacity: opacity });
        var surfaceModel = panel.addModel('1\nsurface\nC ' + x + ' -18 0\n', 'xyz');
        surfaceModel.setStyle({}, {});
        surfaces.push(panel.addSurface('VDW', { color: 'purple', opacity: opacity }, { model: surfaceModel.getID() }));
    });
    spheres.addAtoms(sphereAtoms); sticks.addAtoms(stickAtoms); peptide.addAtoms(peptideAtoms);
    spheres.setOpacityAnimated(true); spheres.setStyle({}, { sphere: { color: 'red', radius: 1.4, opacity: 0.99 } });
    sticks.setOpacityAnimated(true); sticks.setStyle({}, { stick: { color: 'blue', radius: 0.4, opacity: 0.99 } });
    values.forEach(function (opacity, index) {
        peptide.setStyle({ chain: String.fromCharCode(65 + index) },
            { cartoon: { color: 'royalblue', opacity: opacity, thickness: 0.4, width: 0.7 } });
    });
    animated.push(spheres, sticks);
});
Promise.all(surfaces).then(function () {
    panels[0].zoomTo(); panels[0].zoom(3.1);
    var view = panels[0].getView();
    panels.forEach(function (panel) { panel.setView(view); panel.render( ); });
    animated.forEach(function (model) { model.syncAtomOpacities(function (atom) { return atom.targetAlpha; }); });
    panels.forEach(function (panel) {
        panels.forEach(function (other) { if (panel !== other) panel.linkViewer(other); });
        panel.render( );
    });
    viewer = panels[0]; viewer.render(callback);
});
