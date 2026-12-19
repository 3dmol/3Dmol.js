// Canvas pixels retain their alpha; the HTML checkerboard is only a viewing aid.
var container = document.getElementById('gldiv');
container.style.cssText = 'position:relative;width:780px;height:440px;background-color:#eee;'
    + 'background-image:linear-gradient(45deg,#ccc 25%,transparent 25%),linear-gradient(-45deg,#ccc 25%,transparent 25%),linear-gradient(45deg,transparent 75%,#ccc 75%),linear-gradient(-45deg,transparent 75%,#ccc 75%);'
    + 'background-size:24px 24px;background-position:0 0,0 12px,12px -12px,-12px 0';
var panels = $3Dmol.createViewerGrid(container, { rows: 1, cols: 3, control_all: true },
    { backgroundColor: 'black', backgroundAlpha: 0, disableFog: true, antialias: false })[0];
var modes = ['single', 'weighted', 'hybrid'], values = [0, 0.25, 0.5, 0.75, 1], animated = [];
panels.forEach(function (panel, column) {
    panel.setTransparencyMode(modes[column]); panel.setProjection('orthographic');
    panel.addLabel(modes[column], { useScreen: true, position: { x: 10, y: 10, z: 0 }, fontSize: 17,
        fontColor: 'black', backgroundColor: 'white', backgroundOpacity: 0.85, showBackground: true });
    var model = panel.addModel();
    model.addAtoms(values.map(function (value, index) {
        return { elem: 'C', x: (index - 2) * 4, y: 5, z: 0, bonds: [], bondOrder: [], targetAlpha: value };
    }));
    model.setOpacityAnimated(true); model.setStyle({}, { sphere: { color: 'red', radius: 1.4, opacity: 0.99 } });
    animated.push(model);
    panel.addSphere({ center: { x: -1, y: -2, z: 1 }, radius: 2.8, color: 'blue', opacity: 0.5 });
    panel.addSphere({ center: { x: 1, y: -2, z: -1 }, radius: 2.8, color: 'green', opacity: 0.5 });
    panel.addLabel('embedded', { position: { x: -7, y: -8, z: 0 }, inFront: false,
        fontColor: 'red', fontOpacity: 0.5, showBackground: false, fontSize: 14 });
    panel.addLabel('floating', { position: { x: 2, y: -8, z: 0 }, inFront: true,
        fontColor: 'blue', fontOpacity: 0.5, showBackground: false, fontSize: 14 });
});
panels[0].zoomTo(); panels[0].zoom(2);
var view = panels[0].getView();
panels.forEach(function (panel) { panel.setView(view); panel.render( ); });
animated.forEach(function (model) { model.syncAtomOpacities(function (atom) { return atom.targetAlpha; }); });
panels.forEach(function (panel) {
    panels.forEach(function (other) { if (panel !== other) panel.linkViewer(other); });
    panel.render( );
});
viewer = panels[0]; viewer.render(callback);
