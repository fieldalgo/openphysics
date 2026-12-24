# Added

## English

- `galerkin`: **`galerkin.cyclic_symmetry3d`, a wheel of equal sectors from the mesh of one.** `solve_cyclic_elasticity_3d` gives the static displacement and stress under loads that repeat, a centrifugal force, or loads that differ between sectors; `solve_cyclic_modes_3d` gives the natural frequencies per harmonic index, also of a free wheel; `solve_cyclic_steady_heat_3d` gives the steady temperature. `wheel()` returns the fields on the whole body. Matching cut-face meshes only. The physmat registry now marks `mass_normalized_displacement` as possibly complex. [Cyclic symmetry](docs/packages/galerkin/cyclic_symmetry3d.md).

## 한국어

- `galerkin`: **같은 조각으로 이루어진 바퀴를 한 조각의 메시로 푸는 `galerkin.cyclic_symmetry3d`.** `solve_cyclic_elasticity_3d`는 반복되는 하중, 원심력, 조각마다 다른 하중의 정적 변위와 응력을, `solve_cyclic_modes_3d`는 조화 지수별 고유진동수를 주며 지지 없는 바퀴도 받습니다. `solve_cyclic_steady_heat_3d`는 정상 온도를 줍니다. `wheel()`은 물체 전체의 값을 돌려줍니다. 절단면의 메시는 서로 맞아야 합니다. physmat 등록부는 이제 `mass_normalized_displacement`가 복소수일 수 있다고 표시합니다. [순환 대칭](packages/galerkin/cyclic_symmetry3d.md).
