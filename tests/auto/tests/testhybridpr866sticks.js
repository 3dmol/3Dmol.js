// PR #866: The same two models as sticks, both at opacity 0.99.
// https://github.com/3dmol/3Dmol.js/pull/866
// Molecule/palette reconstruction is documented in ../RENDER_TEST_NOTES.md.
viewer.setTransparencyMode('hybrid');
viewer.setBackgroundColor(0x10151c);
viewer.setProjection('perspective');
viewer.enableFog(false);

$3Dmol.get('data/pr866-overlap.sdf', function(data) {
    var colors = [0xf2b84b, 0x3b92e6];
    var opacities = [0.99, 0.99];
    // Add nearer orange first and farther blue second, as in the PR.
    for (var layer = 0; layer < 2; layer++) {
        var model = viewer.addModel(data, 'sdf');
        if (layer === 1) {
            model.selectedAtoms({}).forEach(function(atom) {
                atom.x += 1.8;
                atom.y += 0.7;
                atom.z -= 2.0;
            });
        }
        model.setOpacityAnimated(true);
        model.setStyle({}, { stick: { color: colors[layer], opacity: opacities[layer], radius: 0.25 } });
    }
    viewer.zoomTo();
    viewer.zoom(0.75);
    viewer.render(callback);
});
