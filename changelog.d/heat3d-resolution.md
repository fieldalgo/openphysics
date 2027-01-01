# Added

## English

- `thermal.steady3d` checks its solve against quadratic elements on the same mesh: beyond 3.5 % of the temperature span at the highest or lowest temperature, `W-HEAT-RESOLUTION` gives the place, the error and an element size for a `mesh.controls` entry (for `mesh.element_size` on a component that holds only a `layers` feature). Before, a chip on a plate one or two elements thick could be 5 to 22 % low with no warning. Conductivities that depend on the temperature or the direction, radiation, natural convection, radiation exchange, contact conductance, motion and a held temperature that is not one value are not checked (`I-HEAT-RESOLUTION-SKIPPED`), and neither is the 3D heat inside a multiphysics chain. A mesh of more than 90,000 tetrahedra is not checked either, and `W-CHECK-FAILED` says so (the quadratic solve would take some 1.1 GB more memory at 200,000); so does a quadratic solve that fails. The new key `physics.<name>.check_resolution: false` turns the check off with one info line. Results are unchanged, bit for bit. See [the 3D heat page](docs/packages/simcase/thermal_steady3d.md#mesh-check).

## 한국어

- `thermal.steady3d`는 같은 메시의 2차 요소에 견주어 풀이를 검사합니다. 가장 높거나 낮은 온도가 온도 폭의 3.5 %를 넘게 움직이면 `W-HEAT-RESOLUTION`이 그 자리, 오차, `mesh.controls` 항목에 줄 요소 크기(`layers` 피처 하나뿐인 구성 요소는 `mesh.element_size`에 줄 크기)를 줍니다. 전에는 요소 한두 개 두께의 판 위 칩이 경고 없이 5–22 % 낮을 수 있었습니다. 온도나 방향에 따른 전도도, 복사, 자연 대류, 복사 교환, 접촉 전도, 운동, 한 값이 아닌 잡은 온도는 검사하지 않고(`I-HEAT-RESOLUTION-SKIPPED`), 다중물리 사슬 안의 3D 열도 검사하지 않습니다. 사면체 90,000개를 넘는 메시도 검사하지 않으며 `W-CHECK-FAILED`로 알립니다(200,000개면 2차 풀이가 약 1.1 GB를 더 씁니다). 2차 풀이가 실패해도 그렇습니다. 새 키 `physics.<name>.check_resolution: false`는 정보 한 줄로 검사를 끕니다. 결과는 비트까지 같습니다. [3D 열 쪽](packages/simcase/thermal_steady3d.md#메시-검사)을 보십시오.
