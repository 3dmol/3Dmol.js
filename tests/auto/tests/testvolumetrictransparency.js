// Raymarch an offline scalar field: value increases linearly along x, with z
// varying fastest in the flat data array. Each viewer embeds the same regular
// 3-column, 5-row sphere grid in the volume; all spheres belong to one model.
var container = document.getElementById('gldiv');
container.style.width = '780px'; container.style.height = '440px';
var panels = $3Dmol.createViewerGrid(container, { rows: 1, cols: 3, control_all: true },
    { backgroundColor: 'white', disableFog: true })[0];
var modes = ['single', 'weighted', 'hybrid'], opacities = [0, 0.25, 0.5, 0.75, 1], models = [];
var volume = new $3Dmol.VolumeData('', 'cube');
volume.size = { x: 24, y: 40, z: 12 };
volume.unit = { x: 0.5, y: 0.5, z: 0.5 };
volume.origin = { x: -6, y: -10, z: -3 };
volume.data = new Float32Array(volume.size.x * volume.size.y * volume.size.z);
for (var x = 0; x < volume.size.x; x++) {
    for (var y = 0; y < volume.size.y; y++) {
        for (var z = 0; z < volume.size.z; z++) {
            volume.data[(x * volume.size.y + y) * volume.size.z + z] = x / (volume.size.x - 1);
        }
    }
}
panels.forEach(function (panel, column) {
    panel.setTransparencyMode(modes[column]); panel.setProjection('orthographic');
    panel.addLabel(modes[column], { useScreen: true, position: { x: 10, y: 10, z: 0 },
        fontSize: 18, fontColor: 'black', showBackground: false });
    panel.addLabel('linear field: 0 to 1', { useScreen: true, position: { x: 10, y: 36, z: 0 },
        fontSize: 13, fontColor: 'black', showBackground: false });
    panel.addVolumetricRender(volume, { subsamples: 2, transferfn: [
        { value: 0, color: '#1565c0', opacity: 0.025 },
        { value: 1, color: '#ff8f00', opacity: 0.025 }
    ] });
    var atoms = [], model = panel.addModel();
    opacities.forEach(function (opacity, row) {
        var rowY = 8 - row * 4;
        for (var col = 0; col < 3; col++) {
            atoms.push({ elem: 'C', x: (col - 1) * 3.6, y: rowY, z: 0,
                bonds: [], bondOrder: [], targetAlpha: opacity });
        }
        panel.addLabel(String(opacity), { position: { x: -7.2, y: rowY, z: 0 },
            alignment: 'center', inFront: true, fontSize: 14, fontColor: 'black', showBackground: false });
    });
    model.addAtoms(atoms);
    model.setOpacityAnimated(true);
    model.setStyle({}, { sphere: { color: '#424242', radius: 1.15, opacity: 0.99 } });
    models.push(model);
});
panels[0].zoomTo(); panels[0].zoom(2.6);
var view = panels[0].getView();
panels.forEach(function (panel) { panel.setView(view); panel.render( ); });
models.forEach(function (model) { model.syncAtomOpacities(function (atom) { return atom.targetAlpha; }); });
panels.forEach(function (panel) {
    panels.forEach(function (other) { if (panel !== other) panel.linkViewer(other); });
    panel.render( );
});
viewer = panels[0]; viewer.render(callback);
