// Independent transparent models, mixed atom opacity, and interleaved mesh shapes.
// Weighted blending should keep every layer visible.
viewer.setTransparencyMode('weighted');
viewer.setBackgroundColor('white');
viewer.setProjection('orthographic');
viewer.enableFog(false);
for (var column = 0; column < 3; column++) {
    var opacities = [[0.99, 0.99], [0.95, 0.3], [0.5, 0.5]][column];
    for (var row = 0; row < 2; row++) {
        var style = row === 0 ? 'sphere' : 'stick';
        for (var layer = 0; layer < 2; layer++) {
            var x = (column - 1) * 7, y = (0.5 - row) * 5;
            var z = layer === 0 ? 1.5 : -1.5;
            var color = layer === 0 ? 'red' : 'blue';
            var model = viewer.addModel();
            model.addAtoms([
                { elem: 'C', x: x - 0.7, y: y, z: z, bonds: [1], bondOrder: [2] },
                { elem: 'O', x: x + 0.7, y: y, z: z, bonds: [0], bondOrder: [2] }
            ]);
            model.setOpacityAnimated(true);
            for (var atom = 0; atom < 2; atom++) {
                var spec = {};
                spec[style] = { color: color, opacity: opacities[atom], radius: row === 0 ? 1.2 : 0.4 };
                model.setStyle({ index: atom }, spec);
            }
        }
    }
}
viewer.addSphere({ center: { x: -1, y: -6, z: 1 }, radius: 2, color: 'green', opacity: 0.45 });
viewer.addSphere({ center: { x: 1, y: -6, z: -1 }, radius: 2, color: 'purple', opacity: 0.45 });
viewer.addBox({ corner: { x: -1.6, y: -7.6, z: -0.3 }, dimensions: { w: 3.2, h: 3.2, d: 0.6 }, color: 'orange', opacity: 0.35 });
viewer.zoomTo();
viewer.render(callback);
