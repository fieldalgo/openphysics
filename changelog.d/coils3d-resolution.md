# Added

## English

- `simcase`: **3D coils that the mesh does not resolve now warn (`W-COIL-RESOLUTION`).** The winding's magnetic moment on the mesh is compared with its exact value, πN(c³ − b³)/(3(c − b)), and a ratio more than 2 % from 1 warns at the coil with the ratio. Before, a winding narrower than the cells silently gave a wrong moment and forces scaled with it: on a 5 mm mesh, a 2–3 mm coil gave 0.588 and a 0.5–1 mm coil 3.32. This applies to `em.induction_heating3d`, `em.magnetostatics3d`, `em.eddy_current3d`, `em.transient_eddy3d` and `em.moving_conductor3d`. The examples give 0.994 to 0.996 and do not warn. [Coils](docs/packages/simcase/em_induction_heating3d.md#coils).

## 한국어

- `simcase`: **메시가 풀지 못하는 3D 코일이 이제 경고합니다(`W-COIL-RESOLUTION`).** 메시 위 권선의 자기 모멘트를 정확값 πN(c³ − b³)/(3(c − b))와 비교해, 비가 1에서 2 % 넘게 벗어나면 코일에서 그 비와 함께 경고합니다. 전에는 셀보다 좁은 권선이 말없이 틀린 모멘트를 내고 힘도 따라 틀렸습니다. 5 mm 메시에서 2–3 mm 코일은 0.588, 0.5–1 mm 코일은 3.32였습니다. `em.induction_heating3d`, `em.magnetostatics3d`, `em.eddy_current3d`, `em.transient_eddy3d`, `em.moving_conductor3d`에 적용됩니다. 예제는 0.994–0.996으로 경고하지 않습니다. [코일](packages/simcase/em_induction_heating3d.md#코일).
