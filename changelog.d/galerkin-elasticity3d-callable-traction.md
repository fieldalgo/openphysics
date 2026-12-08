# Added

## English

- `galerkin`: **callable traction on 3D elastic faces.** `solve_elasticity_3d` (P1 and straight-sided P2) takes `traction={tag: field}` with `field(points, outward_normals) -> (Q, 3)` in Pa, as in the 2D API, integrated with Dunavant's degree-6 triangle rule; constant vectors are unchanged. [3D elasticity](docs/packages/galerkin/elasticity3d.md).

## 한국어

- `galerkin`: **3D 탄성 면의 callable 표면력.** `solve_elasticity_3d`(P1과 직선 변 P2)가 2D API처럼 Pa 단위의 `traction={tag: field}`, `field(points, outward_normals) -> (Q, 3)`를 받고 Dunavant 6차 삼각형 규칙으로 적분합니다. 상수 벡터는 그대로입니다. [3D 탄성](packages/galerkin/elasticity3d.md).
