import { Color } from "../../../../colors";

export const uniforms = {
    opacity: { type: 'f', value: 1.0 },
    alphaCut: { type: 'f', value: 0.0 },
    alphaMax: { type: 'f', value: 2.0 },
    fogColor: { type: 'c', value: new Color(1.0, 1.0, 1.0) },
    fogNear: { type: 'f', value: 1.0 },
    fogFar: { type: 'f', value: 2000},
    directionalLightColor: { type: 'fv', value: [] as number[] },
    directionalLightDirection: { type: 'fv', value: [] as number[] }
}
