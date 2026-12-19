// Weighted blended order-independent transparency (McGuire and Bavoil).
// Two passes avoid requiring independent blend functions on multiple targets.
// https://jcgt.org/published/0002/02/09/ (bounded opacity/depth weighting below).
uniform float transparencyPass;
#ifdef HYBRID
uniform highp sampler2D hybridOpaqueDepth;
uniform highp sampler2D hybridPreviousDepth;
#endif

void main() {
    transparencyMain();
    float coverage = gl_FragColor.a;
#ifndef LINEAR_OPACITY
    coverage = opacity > 0.0 ? coverage / opacity : 0.0;
#endif
    coverage = clamp(coverage, 0.0, 1.0);
    if (transparencyPass > 1.5 && transparencyPass < 2.5) {
        if (coverage < 1.0) discard;
        gl_FragColor.a = 1.0;
        return;
    }
    // Fully opaque samples were drawn with depth writes before the OIT passes.
    if (coverage >= 1.0) discard;
    if (coverage <= 0.0) discard;

#if defined(IMPOSTER)
    highp float depth = gl_FragDepthEXT;
#else
    highp float depth = gl_FragCoord.z;
#endif
#ifdef HYBRID
    ivec2 pixel = ivec2(gl_FragCoord.xy);
    if (transparencyPass >= 3.0) {
        // Passes 3/4 select a depth. Passes 5/6 count the very same fragments
        // additively, including any ties at a given depth (a safe upper bound).
        if (depth > texelFetch(hybridOpaqueDepth, pixel, 0).r) discard;
        if ((transparencyPass == 4.0 || transparencyPass == 6.0) &&
            depth <= texelFetch(hybridPreviousDepth, pixel, 0).r) discard;
        gl_FragColor = transparencyPass >= 5.0 ? vec4(1.0) : vec4(gl_FragColor.rgb * coverage, coverage);
        return;
    }
    if (depth <= texelFetch(hybridPreviousDepth, pixel, 0).r) discard;
#endif

    if (transparencyPass > 0.5) {
        // Multiplicative revealage: dst *= (1 - coverage).
        gl_FragColor = vec4(coverage);
    } else {
        // Favor opaque/near fragments. Keep weights bounded so dozens of
        // overlapping molecular surfaces cannot overflow half-float sums.
        highp float weight = clamp(pow(coverage + 0.01, 3.0) *
            pow(1.0 - clamp(depth, 0.0, 1.0) * 0.9, 3.0), 0.0001, 1.0);
        gl_FragColor = vec4(gl_FragColor.rgb * coverage, coverage) * weight;
    }
}
