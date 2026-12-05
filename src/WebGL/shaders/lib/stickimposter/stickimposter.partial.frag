    float dotProduct = dot( norm, vLight );
    vec3 light = vec3( max( dotProduct, 0.0 ) );
    color *= light;
#ifdef SHADED
    ivec2 dim = textureSize(shading,0);
    float shadowFactor = texture2D(shading,vec2(gl_FragCoord.x/float(dim.x),gl_FragCoord.y/float(dim.y))).r;
    color *= shadowFactor;
#endif    
    // Per-vertex alpha (the stick twin) applies LINEARLY, as the sphere imposter's does. The
    // material opacity keeps its historical squared response, and without an alpha buffer vAlpha
    // is 1.0, so this is the original opacity*opacity.
    gl_FragColor = vec4(color, opacity*opacity*vAlpha );
    if(fogNear != fogFar) {
        float depth = -qi.z;
        float fogFactor = smoothstep( fogNear, fogFar, depth );
        gl_FragColor = mix( gl_FragColor, vec4( fogColor, gl_FragColor.w ), fogFactor );
    }
}