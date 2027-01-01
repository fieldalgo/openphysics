# Added

## English

- `thermal.steady3d` checks its solve against quadratic elements on the same mesh: beyond 3.5 % of the temperature span at the highest or lowest temperature, `W-HEAT-RESOLUTION` gives the place, the error and an element size for a `mesh.controls` entry. Before, a chip on a plate one or two elements thick could be 5 to 22 % low with no warning. Meshes of more than 200,000 tetrahedra, conductivities that depend on the temperature or the direction, radiation, natural convection, radiation exchange, contact conductance, motion and a held temperature that is not one value are not checked (`I-HEAT-RESOLUTION-SKIPPED`), and neither is the heat of a multiphysics chain; a quadratic solve that fails leaves `W-CHECK-FAILED`. Results are unchanged, bit for bit. See [the 3D heat page](docs/packages/simcase/thermal_steady3d.md#mesh-check).

## 한국어

- `thermal.steady3d`는 같은 메시의 2차 요소에 견주어 풀이를 검사합니다. 가장 높거나 낮은 온도가 온도 폭의 3.5 %를 넘게 움직이면 `W-HEAT-RESOLUTION`이 그 자리, 오차, `mesh.controls` 항목에 줄 요소 크기를 줍니다. 전에는 요소 한두 개 두께의 판 위 칩이 경고 없이 5–22 % 낮을 수 있었습니다. 사면체 200,000개를 넘는 메시, 온도나 방향에 따른 전도도, 복사, 자연 대류, 복사 교환, 접촉 전도, 운동, 한 값이 아닌 잡은 온도는 검사하지 않고(`I-HEAT-RESOLUTION-SKIPPED`), 다중물리 사슬의 열도 검사하지 않습니다. 2차 풀이가 실패하면 `W-CHECK-FAILED`를 남깁니다. 결과는 비트까지 같습니다. [3D 열 쪽](packages/simcase/thermal_steady3d.md#메시-검사)을 보십시오.
