# Added

## English

- `galerkin`: **`static_deformation="large"` in `galerkin.rotating_modes3d`, vibration about the shape that the spin gives the solid.** The static shape is found at large rotations with the centrifugal force at the deformed positions. For a blade bent by a fifth of its length the frequencies are within 0.5 % of a geometrically exact beam, where the default form is off by 13 %. The default form is unchanged and now warns (`LargeStaticDeformationWarning`) when the static loads turn or strain the solid by more than 0.01; `solve_rotating_modes_3d` also returns the static displacement. [Spinning 3D solids](docs/packages/galerkin/rotating_modes3d.md#when-the-spin-bends-the-solid).

## 한국어

- `galerkin`: **`galerkin.rotating_modes3d`의 `static_deformation="large"`: 회전으로 변형된 형상 둘레의 진동.** 원심력을 변형된 위치에서 계산해 큰 회전의 정적 형상을 구합니다. 길이의 5분의 1만큼 휜 날개에서 진동수가 기하학적으로 정확한 보와 0.5 % 안에서 맞으며, 기본 형식은 13 % 틀립니다. 기본 형식의 결과는 그대로이고, 정적 하중이 고체를 0.01 넘게 돌리거나 늘이면 이제 경고합니다(`LargeStaticDeformationWarning`). `solve_rotating_modes_3d`는 정적 변위도 돌려줍니다. [회전하는 3D 고체](packages/galerkin/rotating_modes3d.md#회전이-고체를-휘게-할-때).
