// Composite one selected peel underneath the accumulated front layers using
// ONE_MINUS_DST_ALPHA, ONE blending. Both colors are premultiplied.
uniform highp sampler2D hybridPeelColor;
varying highp vec2 vTexCoords;
//DEFINEFRAGCOLOR

void main() {
    gl_FragColor = texture2D(hybridPeelColor, vTexCoords);
}
