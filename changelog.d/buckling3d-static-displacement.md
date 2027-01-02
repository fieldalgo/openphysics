# Added

## English

- galerkin: **`solve_linear_buckling_3d` takes the prestress's static solution from the caller.** `static_displacement` (`(node, 3)`, metres) replaces the loads and the static solve: the prestress is the stress of that displacement, computed as the engine computes its own, and the engine's own static displacement gives the same factors, shapes and residuals exactly. It cannot carry a thermal prestress, and it is refused together with the loads or `prestress_displacement`. See [linear buckling of 3D solids](docs/packages/galerkin/buckling3d.md).

## 한국어

- galerkin: **`solve_linear_buckling_3d`가 초기 응력의 정적 해를 호출자에게서 받습니다.** `static_displacement`(`(node, 3)`, 미터)가 하중과 정적 해석을 대신합니다. 초기 응력은 그 변위의 응력이며 엔진이 제 것을 셈하듯 셉니다. 엔진 자신의 정적 변위를 넘기면 하중계수, 모양, 잔차가 정확히 같습니다. 열 초기 응력은 담을 수 없고, 하중이나 `prestress_displacement`와 함께 주면 거절합니다. [3D 고체의 선형 좌굴](packages/galerkin/buckling3d.md)을 보십시오.
