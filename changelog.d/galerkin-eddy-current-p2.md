# Added

## English

- `galerkin`: **planar eddy currents on quadratic (P2) triangles with curved edges.** `impedance_matrix` and `solve_eddy_current` take `element_order=2` and `curved_edges` (isoparametric circular edges, as in `galerkin.magnetostatics`). The stiffness, the conductor mass, the conductor column and the current row are integrated with one rule through the same element map, so the current constraint uses the curved conductor area. The P1 default is unchanged. [Eddy currents](docs/packages/galerkin/eddy_current.md#quadratic-p2-elements).

## 한국어

- `galerkin`: **곡선 변을 가진 2차(P2) 삼각형의 평면 와전류.** `impedance_matrix`와 `solve_eddy_current`가 `element_order=2`와 `curved_edges`(`galerkin.magnetostatics`와 같은 등매개 원형 변)를 받습니다. 강성, 도체 질량, 도체 열, 전류 행을 같은 요소 사상을 거쳐 한 규칙으로 적분하므로 전류 구속은 곡선 도체 면적을 씁니다. P1 기본값은 바뀌지 않습니다. [와전류](packages/galerkin/eddy_current.md).
