# Fixed

## English

- `galerkin`: **the 2D FSI solvers refuse a third region by name.** Triangles of a region other than the fluid and the solid made the interface lookup fail with a bare `KeyError`. `solve_fsi_steady_2d` and `solve_transient_fsi_2d` now raise a ValueError that names the extra regions. [2D FSI](docs/packages/galerkin/fsi.md#inputs).

## 한국어

- `galerkin`: **2D FSI 풀이기가 셋째 영역을 이름으로 거절합니다.** 유체와 고체가 아닌 영역의 삼각형이 있으면 경계면 조회가 아무 설명 없는 `KeyError`로 실패했습니다. 이제 `solve_fsi_steady_2d`와 `solve_transient_fsi_2d`는 남는 영역의 이름을 담은 ValueError를 냅니다. [2D FSI](packages/galerkin/fsi.md#입력).
