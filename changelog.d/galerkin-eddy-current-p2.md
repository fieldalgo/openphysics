- Added: `galerkin.eddy_current.impedance_matrix` and `solve_eddy_current` take
  `element_order=2` (quadratic triangles) and `curved_edges` (isoparametric circular edges); the
  current constraint integrates over the curved conductor area. The P1 default is unchanged.
- 추가: `galerkin.eddy_current.impedance_matrix`와 `solve_eddy_current`가 `element_order=2`(2차
  삼각형)와 `curved_edges`(등매개 원형 변)를 받습니다. 전류 구속은 곡선 도체 면적으로 적분합니다.
  P1 기본값은 바뀌지 않습니다.
