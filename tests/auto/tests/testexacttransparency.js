// Four overlapping copies of the PR #866 fixture. In the starting view,
// exact and hybrid with 16 peels should agree below their captions.
var container = document.getElementById('gldiv');
// Keep generate_test.cgi's viewport sizing. Only snapshots need a fixed grid.
if (container.style.width !== '100vw') {
    container.style.width = '780px';
    container.style.height = '300px';
}
// The grid replaces the single viewer supplied by the browser harness.
if (viewer) viewer.destroy();
var panels = $3Dmol.createViewerGrid(container, { rows: 1, cols: 3, control_all: true },
    { backgroundColor: 0x10151c, disableFog: true })[0];
var viewer = panels[0];
var titles = ['Hybrid, 2 peels', 'Exact', 'Hybrid, 16 peels'];
var copies = [
    { x: 0, y: 0, color: 0xf2b84b, opacity: 0.3 },
    { x: 0.65, y: -0.8, color: 0x45cba5, opacity: 0.25 },
    { x: 1.25, y: 1.25, color: 0xdc5487, opacity: 0.99 },
    { x: 1.8, y: 0.7, color: 0x3b92e6, opacity: 0.99 }
];
$3Dmol.get('data/pr866-overlap.sdf', function (data) {
    panels.forEach(function (panel, column) {
        panel.setTransparencyMode(column === 1 ? 'exact' : 'hybrid');
        if (column === 2) panel.setDepthPeelLayers(16);
        panel.setProjection('orthographic');
        panel.addLabel(titles[column], { useScreen: true, position: { x: 12, y: 12, z: 0 },
            fontSize: 17, fontColor: 'white', showBackground: false });
        copies.forEach(function (copy, layer) {
            var model = panel.addModel(data, 'sdf');
            model.selectedAtoms({}).forEach(function (atom) {
                atom.x += copy.x;
                atom.y += copy.y;
                atom.z -= 2 * layer;
            });
            model.setOpacityAnimated(true);
            model.setStyle({}, { sphere: { color: copy.color, opacity: copy.opacity, scale: 0.62 } });
        });
    });
    viewer.zoomTo();
    viewer.zoom(1.95);
    panels.slice(1).forEach(function (panel) {
        panel.setView(viewer.getView());
        panel.render( );
    });
    // Link after drawing to avoid redoing the expensive peels during setup.
    viewer.render(function () {
        panels.forEach(function (panel) {
            panels.forEach(function (other) { if (panel !== other) panel.linkViewer(other); });
        });
        callback(viewer);
    });
});
