// Export should leave the live imposter model and shape visible on the next draw.
const model = viewer.addModel("3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0", "xyz");
model.setStyle({}, {stick:{radius:0.10}, sphere:{scale:0.25}});
viewer.addSphere({center:{x:1.1, y:0.95, z:0}, radius:0.25, color:"blue"});
viewer.zoomTo();
viewer.render( );
const glb = viewer.exportGLB();
if (new DataView(glb).getUint32(0, true) !== 0x46546c67) throw new Error("Invalid GLB header");
viewer.render();
