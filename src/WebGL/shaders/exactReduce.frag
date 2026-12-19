// Reduce only the active rectangle. The rest of each reusable texture can
// contain counts from a larger, earlier step of this reduction.
uniform highp sampler2D fragmentCounts;
uniform highp ivec2 sourceSize;
//DEFINEFRAGCOLOR

void main() {
    highp ivec2 origin = ivec2(gl_FragCoord.xy) * REDUCTION_SIZE;
    highp float count = 0.0;
    for (int y = 0; y < REDUCTION_SIZE; ++y) {
        for (int x = 0; x < REDUCTION_SIZE; ++x) {
            highp ivec2 pixel = min(origin + ivec2(x, y), sourceSize - 1);
            count = max(count, texelFetch(fragmentCounts, pixel, 0).r);
        }
    }
    gl_FragColor = vec4(count);
}
