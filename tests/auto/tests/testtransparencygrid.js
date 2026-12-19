// The same scene in every mode, with shared mouse controls and linked cameras.
// All atom data and surfaces are local, so this comparison works offline.
var container = document.getElementById('gldiv');
container.style.width = '780px';
container.style.height = '520px';
var viewers = $3Dmol.createViewerGrid(container, { rows: 1, cols: 3, control_all: true },
    { backgroundColor: 'white', antialias: true, disableFog: true });
var panels = viewers[0], modes = ['single', 'weighted', 'hybrid'];
var surfaceJobs = [];
$3Dmol.setSyncSurface(true);

function carbonyl(panel, x, y, z, color, style, opacity) {
    var model = panel.addModel();
    model.addAtoms([
        { elem: 'C', x: x - 0.7, y: y, z: z, bonds: [1], bondOrder: [2] },
        { elem: 'O', x: x + 0.7, y: y, z: z, bonds: [0], bondOrder: [2] }
    ]);
    if (style) {
        model.setOpacityAnimated(true);
        var spec = {};
        spec[style] = { color: color, opacity: opacity, radius: style === 'sphere' ? 1.5 : 0.45 };
        model.setStyle({}, spec);
    } else model.setStyle({}, {});
    return model;
}

for (var column = 0; column < panels.length; column++) {
    var panel = panels[column];
    panel.setTransparencyMode(modes[column]);
    panel.setProjection('orthographic');
    panel.addLabel(modes[column], { useScreen: true, position: { x: 12, y: 12, z: 0 },
        fontSize: 18, fontColor: 'black', showBackground: false });
    for (var layer = 0; layer < 2; layer++) {
        var color = layer === 0 ? 'red' : 'blue', z = layer === 0 ? 1.5 : -1.5;
        carbonyl(panel, -4, 7, z, color, 'sphere', 0.55);
        carbonyl(panel, 4, 7, z, color, 'stick', 0.55);

        // A short synthetic peptide supplies real cartoon geometry without a download.
        var peptide = panel.addModel(), atoms = [];
        for (var residue = 0; residue < 6; residue++) {
            var x = -7.5 + residue * 3;
            var y = Math.sin(residue * 0.8) + layer * 0.5;
            atoms.push({ elem: 'C', atom: 'CA', resn: 'ALA', resi: residue + 1, chain: 'A',
                ss: 'h', x: x, y: y, z: z, bonds: [], bondOrder: [] });
            atoms.push({ elem: 'O', atom: 'O', resn: 'ALA', resi: residue + 1, chain: 'A',
                ss: 'h', x: x, y: y + 1.1, z: z + 0.3, bonds: [], bondOrder: [] });
        }
        peptide.addAtoms(atoms);
        peptide.setStyle({}, { cartoon: { color: color, opacity: 0.55, thickness: 0.6, width: 1.2 } });

        var surfaceModel = carbonyl(panel, -4, -7, z, color, null, 1);
        surfaceJobs.push(panel.addSurface('VDW', { color: color, opacity: 0.5 },
            { model: surfaceModel.getID() }));
        panel.addSphere({ center: { x: 4 + layer * 0.6, y: -7, z: z },
            radius: 2, color: layer === 0 ? 'green' : 'purple', opacity: 0.5 });
    }
}

Promise.all(surfaceJobs).then(function () {
    panels[0].zoomTo();
    panels[0].zoom(2.3);
    var view = panels[0].getView();
    for (var i = 0; i < panels.length; i++) {
        panels[i].setView(view);
        for (var j = 0; j < panels.length; j++) if (i !== j) panels[i].linkViewer(panels[j]);
        panels[i].render( );
    }
    // One shared canvas contains all three completed views.
    viewer = panels[0];
    viewer.render(callback);
});
