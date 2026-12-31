// The orange sphere is ray-cast by a pass added with addOwnPass; 3Dmol draws the other two. In every transparency
// mode it should cross the white opaque sphere along a clean curve and be tinted where the blue see-through one covers it.
var container = document.getElementById('gldiv');
if (container.style.width !== '100vw') {
    container.style.width = '780px';
    container.style.height = '260px';
}
// The grid replaces the single viewer supplied by the browser harness.
if (viewer) viewer.destroy();
var modes = ['single', 'weighted', 'hybrid', 'exact'];
var panels = $3Dmol.createViewerGrid(container, { rows: 1, cols: 4, control_all: true },
    { backgroundColor: 0x10151c, disableFog: true })[0];
var viewer = panels[0];

var vertexShader = `#version 300 es
out vec2 ndc;
void main() { // one triangle over the whole viewport
    ndc = vec2(gl_VertexID == 1 ? 3.0 : -1.0, gl_VertexID == 2 ? 3.0 : -1.0);
    gl_Position = vec4(ndc, 0.0, 1.0);
}`;
var fragmentShader = `#version 300 es
precision highp float;
uniform mat4 view, projection;
uniform vec3 center, color;
uniform float radius;
in vec2 ndc;
out vec4 pixel;
void main() {
    mat4 toCamera = inverse(projection);
    vec4 near = toCamera * vec4(ndc, -1.0, 1.0), far = toCamera * vec4(ndc, 1.0, 1.0);
    vec3 from = near.xyz / near.w, ray = normalize(far.xyz / far.w - from);
    vec3 middle = (view * vec4(center, 1.0)).xyz, offset = from - middle;
    float b = dot(offset, ray), inside = b * b - dot(offset, offset) + radius * radius;
    if (inside < 0.0) discard;
    vec3 hit = from + ray * (-b - sqrt(inside));
    vec4 clip = projection * vec4(hit, 1.0);
    gl_FragDepth = 0.5 * clip.z / clip.w + 0.5; // meets the depth of what 3Dmol drew
    pixel = vec4(color * max(dot((hit - middle) / radius, normalize(vec3(0.2, 0.2, 1.0))), 0.0), 1.0);
}`;

function rayCastSphere(center, radius, color) {
    var gl = null, program, vao;
    return function (info) {
        if (gl !== info.gl) { // the first call, or a new context after a lost one
            gl = info.gl;
            program = gl.createProgram();
            [[gl.VERTEX_SHADER, vertexShader], [gl.FRAGMENT_SHADER, fragmentShader]].forEach(function (part) {
                var shader = gl.createShader(part[0]);
                gl.shaderSource(shader, part[1]);
                gl.compileShader(shader);
                gl.attachShader(program, shader);
            });
            gl.linkProgram(program);
            vao = gl.createVertexArray();
        }
        gl.useProgram(program);
        gl.bindVertexArray(vao);
        gl.uniformMatrix4fv(gl.getUniformLocation(program, 'view'), false, info.view);
        gl.uniformMatrix4fv(gl.getUniformLocation(program, 'projection'), false, info.projection);
        gl.uniform3fv(gl.getUniformLocation(program, 'center'), center);
        gl.uniform3fv(gl.getUniformLocation(program, 'color'), color);
        gl.uniform1f(gl.getUniformLocation(program, 'radius'), radius);
        gl.enable(gl.DEPTH_TEST);
        gl.depthFunc(gl.LEQUAL);
        gl.depthMask(true);
        gl.disable(gl.BLEND);
        gl.disable(gl.CULL_FACE);
        gl.drawArrays(gl.TRIANGLES, 0, 3);
    };
}

panels.forEach(function (panel, column) {
    panel.setTransparencyMode(modes[column]);
    panel.addLabel(modes[column], { useScreen: true, position: { x: 10, y: 10, z: 0 }, fontSize: 17,
        fontColor: 'white', showBackground: false });
    panel.addSphere({ center: { x: -1.2, y: 0, z: 0 }, radius: 2, color: 'white' });
    panel.addSphere({ center: { x: 1.6, y: -1.6, z: 2 }, radius: 1.4, color: 'blue', opacity: 0.5 });
    panel.addOwnPass(rayCastSphere([1.2, 0, 0.4], 2, [1, 0.55, 0.1]));
    panel.zoomTo();
    panel.rotate(20, 'y');
    panel.render( );
});
viewer.render();
