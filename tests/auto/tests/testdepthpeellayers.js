// Linked hybrid views of the same eight-layer scene. Eight and sixteen peels
// should converge for these front-facing planes and sphere/stick imposters.
// The render harness owns grid disposal and restores the container afterward.
var container = document.getElementById('gldiv');
container.style.width = '780px';
container.style.height = '540px';
var panels = $3Dmol.createViewerGrid(container, { rows: 1, cols: 5, control_all: true },
    { backgroundColor: 'white', disableFog: true, antialias: true })[0];
var counts = [1, 2, 4, 8, 16];
var colors = [0xf2b84b, 0x39b9bf, 0x9257bd, 0x39a36e, 0xd34c58, 0x3178d1, 0xf09b38, 0x263b85];
var opacities = [0.18, 0.22, 0.28, 0.38, 0.18, 0.45, 0.25, 0.99];
panels.forEach(function (panel, column) {
    panel.setTransparencyMode('hybrid');
    panel.setDepthPeelLayers(counts[column]);
    panel.setProjection('orthographic');
    panel.addLabel(counts[column] + (counts[column] === 1 ? ' peel' : ' peels'), {
        useScreen: true, position: { x: 10, y: 12, z: 0 }, fontSize: 17,
        fontColor: 'black', showBackground: false
    });
    panel.addLabel('8 overlapping layers', {
        useScreen: true, position: { x: 10, y: 36, z: 0 }, fontSize: 10,
        fontColor: '#555555', showBackground: false
    });
    for (var layer = 0; layer < 8; layer++) {
        var z = 3.5 - layer, dx = Math.sin(layer * 1.2) * 0.25;
        var spheres = panel.addModel();
        spheres.addAtoms([{ elem: 'C', x: dx, y: 4, z: z, bonds: [], bondOrder: [] }]);
        spheres.setOpacityAnimated(true);
        spheres.setStyle({}, { sphere: { radius: 1.55, color: colors[layer], opacity: opacities[layer] } });

        var sticks = panel.addModel();
        sticks.addAtoms([
            { elem: 'C', x: -1.35, y: dx, z: z, bonds: [1], bondOrder: [1] },
            { elem: 'O', x: 1.35, y: -dx, z: z, bonds: [0], bondOrder: [1] }
        ]);
        sticks.setOpacityAnimated(true);
        sticks.setStyle({ elem: 'C' }, { stick: { radius: 0.55, color: colors[layer], opacity: opacities[layer] } });
        sticks.setStyle({ elem: 'O' }, { stick: { radius: 0.55, color: colors[layer], opacity: Math.min(0.99, opacities[layer] + 0.12) } });

        // Flat overlapping cards make changes in the deeper-layer blend clear.
        panel.addCustom({
            vertexArr: [{ x: -1.5 + dx, y: -5.3, z: z }, { x: 1.5 + dx, y: -5.3, z: z },
                { x: 1.5 + dx, y: -2.7, z: z }, { x: -1.5 + dx, y: -2.7, z: z }],
            faceArr: [0, 1, 2, 0, 2, 3], color: colors[layer], opacity: opacities[layer]
        });
    }
});
panels[0].zoomTo();
panels[0].zoom(3.6);
var view = panels[0].getView();
panels.forEach(function (panel) {
    panel.setView(view);
    panels.forEach(function (other) { if (panel !== other) panel.linkViewer(other); });
    panel.render( );
});
viewer = panels[0];
viewer.render(callback);
