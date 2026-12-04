# Added

## English

- `simcase`: **`mechanics.elasticity3d`, static stress under loads on a `3d` component, with no heat** (kind `mechanics3d`). Supports are `"fixed"` and `"roller"` as in `mechanics.thermoelastic3d`; the loads are `traction` (a global [x, y, z] vector in Pa) and `gauge_pressure` (on one plane face normal to x, y or z, positive into the body) on outer faces, and one uniform `body_force_density`. It solves `galerkin.solve_elasticity_3d` on linear tetrahedra and adds `solve_elasticity3d`, `elasticity3d_supports` and `check_elasticity3d`. Exact on the uniaxial and hydrostatic cases to about 1e-15, second order in displacement on a column under its own weight, and the same as scikit-fem on one mesh to 7e-15. [Reference comparison](docs/reference-comparisons.md#3d-solid-mechanics-with-loads).

## 한국어

- `simcase`: **`mechanics.elasticity3d`, 열 없이 `3d` 구성 요소에 하중을 가한 정적 응력**(종류 `mechanics3d`). 지지는 `mechanics.thermoelastic3d`와 같은 `"fixed"`, `"roller"`입니다. 하중은 바깥 면의 `traction`(Pa 단위의 전역 [x, y, z] 벡터)과 `gauge_pressure`(x, y, z 중 하나에 수직인 평면 하나, 물체 안쪽이 양), 그리고 균일한 `body_force_density` 하나입니다. 선형 사면체에서 `galerkin.solve_elasticity_3d`를 풀고, `solve_elasticity3d`, `elasticity3d_supports`, `check_elasticity3d`를 더합니다. 단축과 정수압 사례에서 약 1e-15까지 정확하고, 자중을 받는 기둥에서 변위가 2차로 수렴하며, 같은 메시의 scikit-fem과 7e-15까지 같습니다. [참조 비교](reference-comparisons.md#하중이-있는-3d-고체역학).
