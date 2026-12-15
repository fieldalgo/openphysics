# Added

## English

- `galerkin`: `solve_navier_stokes_3d(..., solver="gmres", schur_complement="lsc" | "pressure_mass")` solves 3D Navier–Stokes with block-preconditioned GMRES and inexact Newton, up to 1,000,000 unknowns. It needs the optional `galerkin[amg]` extra, for one PyAMG smoothed-aggregation V-cycle on the velocity block. The direct solver stays the default and its results are unchanged. GMRES matches the direct solver within 1.7e-10. It solved n = 16 (115,700 unknowns) in 3.6 min and 2.2 GiB, against 49 min and 9.2 GiB for direct, and n = 24 (373,084 unknowns) in 16.4 min and 7.2 GiB. Two registered gates are not met: the iteration counts grow with the mesh (1.84× from n = 4 to 8 against 1.5), and the least-squares commutator did not beat the pressure-mass approximation at Re 100. [Contract and validation](docs/packages/galerkin/navier_stokes3d.md#iterative-solver-gmres).

## 한국어

- `galerkin`: `solve_navier_stokes_3d(..., solver="gmres", schur_complement="lsc" | "pressure_mass")`를 더했습니다. 3D Navier–Stokes를 블록 전처리 GMRES와 부정확 Newton으로 풀며, 미지수 1,000,000까지 받습니다. 속도 블록에 PyAMG 평활 집계 V-cycle을 1회 쓰므로 선택 extra `galerkin[amg]`가 필요합니다. 기본은 그대로 direct이고 그 결과는 바뀌지 않았습니다. GMRES는 direct와 1.7e-10 안에서 맞습니다. n = 16(미지수 115,700)을 3.6분, 2.2 GiB로 풀었습니다. 같은 문제를 direct는 49분, 9.2 GiB에 풀었습니다. n = 24(미지수 373,084)는 16.4분, 7.2 GiB였습니다. 등록한 문턱 둘은 미달했습니다. 반복 수가 메시에 따라 늘었고(n = 4→8에서 1.84배, 문턱 1.5), Re 100에서 least-squares commutator가 압력 질량 근사보다 낫지 않았습니다. [계약과 검증](packages/galerkin/navier_stokes3d.md#반복-풀이gmres).
