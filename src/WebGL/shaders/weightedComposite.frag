uniform highp sampler2D accumulation;
uniform sampler2D revealage;
uniform sampler2D sceneColor;
#ifdef HYBRID
uniform highp sampler2D hybridFrontColor;

highp vec4 compositeFrontLayers(highp vec4 behind, highp vec2 uv) {
    highp vec4 front = texture2D(hybridFrontColor, uv);
    return front + behind * (1.0 - front.a);
}
#endif
varying highp vec2 vTexCoords;
//DEFINEFRAGCOLOR

void main() {
    highp vec4 accum = texture2D(accumulation, vTexCoords);
    vec4 scene = texture2D(sceneColor, vTexCoords);
    float reveal = texture2D(revealage, vTexCoords).r;
    float alpha = 1.0 - reveal;
    if (alpha <= 0.0) {
        gl_FragColor = scene;
#ifdef HYBRID
        gl_FragColor = compositeFrontLayers(gl_FragColor, vTexCoords);
#endif
        return;
    }
    highp vec3 color = accum.rgb / max(accum.a, 0.0000001);
    float backgroundAlpha = scene.a * reveal;
    float outputAlpha = alpha + backgroundAlpha;
    // Keep the scene premultiplied while adding geometry, labels, and volumes.
    // Presentation unpremultiplies once after filtering for the straight-alpha canvas.
    gl_FragColor = vec4(color * alpha + scene.rgb * reveal, outputAlpha);
#ifdef HYBRID
    gl_FragColor = compositeFrontLayers(gl_FragColor, vTexCoords);
#endif
}
