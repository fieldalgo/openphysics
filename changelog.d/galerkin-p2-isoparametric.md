# Added

## English

- `galerkin`: **Curved (isoparametric) P2 edges for electrostatics.** With `element_order=2`, `solve_electrostatics` and `capacitance_matrix` take `curved_edges={tag: (center, radius)}`, the circle in metres on which a `mesh.boundary_edges` tag lies. Those edges' midpoint nodes move onto the circle and the triangles along them use their quadratic map, including the open-boundary arc. The isolated sphere in open space then converges at order 3.9 (2.24e-7 at n = 16) instead of 2.0, and the planar coax on an annulus at order 3.9 instead of 3.0. The default `None` leaves the straight-sided P2 unchanged. [P2 electrostatics](docs/packages/galerkin/electrostatics_p2.md#curved-edges).

## 한국어

- `galerkin`: **정전기의 곡선(isoparametric) P2 변.** `element_order=2`에서 `solve_electrostatics`와 `capacitance_matrix`가 `curved_edges={태그: (중심, 반지름)}`를 받습니다. 이는 `mesh.boundary_edges` 태그가 놓인 원(미터 단위)입니다. 그 변들의 중점 절점이 원 위로 옮겨지고, 개방 경계 호를 포함해 그 변을 따라 놓인 삼각형이 2차 사상을 씁니다. 그러면 개방 공간의 고립 구가 2.0차 대신 3.9차로 수렴하고(n = 16에서 2.24e-7), annulus 위의 평면 동축이 3.0차 대신 3.9차로 수렴합니다. 기본값 `None`은 직선 변 P2를 그대로 둡니다. [P2 정전기](packages/galerkin/electrostatics_p2.md#곡선-변).
