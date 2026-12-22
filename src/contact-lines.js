// Draws the repeated mark of each contact line in screen space, on top of three.js's wide-line shader.
// The per-line `instanceDash` attribute holds (on, period, width) in CSS pixels.
export function patchContactShader(material, pixelRatio) {
  material.onBeforeCompile = shader => {
    shader.uniforms.pixelRatio = pixelRatio;
    shader.vertexShader = 'uniform float pixelRatio;\nattribute vec3 instanceDash;\nvarying vec3 vDash;\nvarying vec2 vStartPx;\nvarying vec2 vEndPx;\n' +
      shader.vertexShader.replace('vec3 ndcEnd = clipEnd.xyz / clipEnd.w;', `$&
        vDash = instanceDash;
        vStartPx = (ndcStart.xy * 0.5 + 0.5) * resolution * pixelRatio;
        vEndPx = (ndcEnd.xy * 0.5 + 0.5) * resolution * pixelRatio;`);
    shader.fragmentShader = 'uniform float pixelRatio;\nvarying vec3 vDash;\nvarying vec2 vStartPx;\nvarying vec2 vEndPx;\n' +
      shader.fragmentShader.replace('gl_FragColor = vec4( diffuseColor.rgb, alpha );', `
        vec2 span = vEndPx - vStartPx;
        float total = max(length(span), 0.001);
        vec2 along = span / total, offset = gl_FragCoord.xy - vStartPx;
        float on = vDash.x * pixelRatio, period = vDash.y * pixelRatio;
        // A mark is always centred on the middle of the line.
        float phase = mod(dot(offset, along) - 0.5 * total + 0.5 * period, period) - 0.5 * period;
        float away = length(vec2(max(abs(phase) - 0.5 * on, 0.0), dot(offset, vec2(-along.y, along.x))));
        float coverage = clamp(0.5 * vDash.z * pixelRatio - away + 0.5, 0.0, 1.0);
        if (coverage <= 0.0) discard;
        gl_FragColor = vec4( diffuseColor.rgb, alpha * coverage );`);
  };
}
