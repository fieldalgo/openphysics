# Added

## English

- `galerkin`: **Alternating-diagonal polar meshes.** `disk_mesh` and `layered_annulus_mesh` take `diagonals="alternating"` (even `n_theta`), which cuts each quadrilateral along its other diagonal when its ring and sector indices have an odd sum. The mesh is then mapped onto itself by the reflection about every node line. The default `"uniform"` split is unchanged byte for byte.
  - **Rotating machines.** On these meshes the Arkkio torque of `galerkin.rotating_machine` loses its mesh-orientation offset. The same cases and gates, registered before the code with their thresholds unchanged, are met: T2's error 1.2e-3 (gate 5e-3), T3 (a) 2.6e-4 on SL and 8.4e-3 on CG at N = 384, T8 (b, c) about 3e-13, and T10 −2.3e-3 (gate 1e-2). T1, T4–T7 and T9 stay met. Arkkio agrees with the co-energy derivative to 4.3e-3 of the cogging peak at N = 384. The uniform-mesh verdicts stay as recorded.

  [2D rotating machines](docs/packages/galerkin/rotating_machine.md#validation).

## 한국어

- `galerkin`: **대각선을 번갈아 둔 극좌표 메시.** `disk_mesh`와 `layered_annulus_mesh`가 `diagonals="alternating"`(짝수 `n_theta`)을 받습니다. 고리 번호와 부채꼴 번호의 합이 홀수인 사각형을 다른 대각선으로 자르며, 메시는 모든 절점선에 대한 반사로 자기 자신에 겹칩니다. 기본 `"uniform"` 분할은 바이트 그대로입니다.
  - **회전기.** 이 메시에서 `galerkin.rotating_machine`의 Arkkio 토크는 메시 방향 치우침이 없어집니다. 코드보다 먼저 등록하고 기준을 바꾸지 않은 같은 사례와 기준이 충족됩니다: T2 오차 1.2e-3(기준 5e-3), T3 (a) SL 2.6e-4와 N = 384 CG 8.4e-3, T8 (b, c) 약 3e-13, T10 −2.3e-3(기준 1e-2). T1, T4–T7, T9는 계속 충족합니다. Arkkio는 N = 384에서 코깅 최댓값의 4.3e-3 안에서 공에너지 미분과 맞습니다. 균일 메시 판정은 기록된 그대로 둡니다.

  [2D 회전기](packages/galerkin/rotating_machine.md#검증).
