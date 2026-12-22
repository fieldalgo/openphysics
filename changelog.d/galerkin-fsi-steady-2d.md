# Added

## English

- `galerkin`: **steady 2D fluid–structure interaction and a plane-strain St. Venant–Kirchhoff solid.** `galerkin.fsi.solve_fsi_steady_2d` couples the steady Taylor–Hood flow of `galerkin.navier_stokes` on the deformed fluid region with a large-deformation solid, `solve_st_venant_kirchhoff_2d` (P2, total Lagrangian, Newton with the exact tangent), on one mesh with a fluid and a solid region. The coupling is a partitioned Dirichlet–Neumann iteration with Aitken relaxation. The fluid mesh follows the interface through a Laplace extension stiffened by 1/area, and the fluid force is the discrete momentum residual on the interface. On the Turek–Hron benchmark FSI1, the finest mesh gives the bar's end displacement within 0.6 % and the drag within 0.02 % of the authors' published values. The solid's manufactured orders are at least 2.7, a rigid rotation is stress free, and the small-load limit matches linear elasticity. Steady problems only; the oscillating cases are a later stage. [Steady 2D FSI](docs/packages/galerkin/fsi.md).

## 한국어

- `galerkin`: **정상 2D 유체–구조 연성과 평면 변형 St. Venant–Kirchhoff 고체.** `galerkin.fsi.solve_fsi_steady_2d`가 `galerkin.navier_stokes`의 정상 Taylor–Hood 유동(변형된 유체 영역)과 대변형 고체 `solve_st_venant_kirchhoff_2d`(P2, total Lagrangian, 정확한 접선의 Newton)를 유체·고체 영역을 함께 가진 하나의 격자에서 연성합니다. 연성은 Aitken 완화를 쓴 분할 Dirichlet–Neumann 반복입니다. 유체 격자는 1/면적으로 강성을 키운 Laplace 확장으로 경계면을 따르고, 유체 힘은 경계면의 이산 운동량 잔차입니다. Turek–Hron 벤치마크 FSI1에서 가장 고운 격자는 막대 끝 변위를 저자들이 발표한 값의 0.6 % 안, 항력을 0.02 % 안에서 줍니다. 고체의 제작 해 차수는 2.7 이상이고, 강체 회전은 응력이 없으며, 작은 하중 극한은 선형 탄성과 맞습니다. 정상 문제만 다루며, 진동하는 사례는 다음 단계입니다. [정상 2D FSI](packages/galerkin/fsi.md).
