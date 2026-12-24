# Fixed

## English

- `galerkin`: **Steady flows whose velocity conditions leave the fluid free to move as a whole are refused.** A box of fluid pushed by tractions with no velocity held anywhere, or held by symmetry planes in one or two directions only, was solved without an error and returned an arbitrary velocity, up to 1e15 m/s. `solve_stokes`, `solve_navier_stokes`, `solve_non_newtonian_flow`, `solve_stokes_3d` and `solve_navier_stokes_3d` now raise a `ValueError` that names the free motion and says what to hold. Flows with enough conditions keep the same bits, and transient flows, whose mass holds them, are not affected. [3D Stokes](docs/packages/galerkin/stokes3d.md), [2D Stokes](docs/packages/galerkin/stokes.md).

## 한국어

- `galerkin`: **유체가 통째로 움직일 수 있게 남겨 둔 정상 유동을 거부합니다.** 속도를 어디에서도 고정하지 않고 traction으로만 민 유체 상자나, 대칭면이 한두 방향에만 있는 유동을 오류 없이 풀고 임의의 속도를, 많게는 1e15 m/s까지 돌려줬습니다. 이제 `solve_stokes`, `solve_navier_stokes`, `solve_non_newtonian_flow`, `solve_stokes_3d`, `solve_navier_stokes_3d`는 남은 운동과 고정할 것을 알리는 `ValueError`를 냅니다. 조건이 충분한 유동의 비트는 그대로이고, 질량이 잡아 주는 과도 유동은 바뀌지 않습니다. [3D Stokes](packages/galerkin/stokes3d.md), [2D Stokes](packages/galerkin/stokes.md).
