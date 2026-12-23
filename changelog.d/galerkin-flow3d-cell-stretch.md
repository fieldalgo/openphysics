# Added

## English

- `galerkin`: **the stretched-cell measure of the 3D iterative flow solvers is public.** `galerkin.navier_stokes3d.cell_stretch(mesh)` gives the largest ratio of a tetrahedron's longest edge to its shortest (the measure the GMRES stall advice uses), and `STRETCH_LIMIT` (4.0) the ratio above which the iterative solvers are not validated, so a caller can warn before the solve. Nothing else changes. [3D Navier–Stokes](docs/packages/galerkin/navier_stokes3d.md).

## 한국어

- `galerkin`: **3D 반복 유동 풀이의 늘어난 셀 측정을 공개합니다.** `galerkin.navier_stokes3d.cell_stretch(mesh)`는 사면체의 가장 긴 모서리와 가장 짧은 모서리의 비 중 가장 큰 값(GMRES 멈춤 안내가 쓰는 측정)을, `STRETCH_LIMIT`(4.0)은 반복 풀이를 검증하지 않은 비를 주므로 호출하는 쪽이 풀이 전에 경고할 수 있습니다. 다른 것은 바뀌지 않습니다. [3D Navier–Stokes](packages/galerkin/navier_stokes3d.md).
