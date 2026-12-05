# Added

## English

- Reference comparisons: **galerkin's P1 load vector and boundary mass are compared with symfem's exact integrals.** The new case `elements-p1-load-boundary-mass-triangles` gates the centroid-rule load for a source constant on each triangle, the load of an affine source against the exact load of its cell means and its total against the exact source integral, and the boundary mass with per-edge coefficients against the traces of symfem's P1 functions, all at `1e-12`; the one-point rule's quadrature error for the affine source is reported. [Element definitions](docs/reference-comparisons.md#element-definitions).

## 한국어

- 기준 비교: **galerkin의 P1 하중 벡터와 경계 질량을 symfem의 정확한 적분과 비교합니다.** 새 사례 `elements-p1-load-boundary-mass-triangles`는 삼각형마다 상수인 원천의 중심 구적 하중, 아핀 원천의 하중을 셀 평균의 정확한 하중과, 그 합을 원천의 정확한 적분과, 변별 계수를 준 경계 질량을 symfem P1 함수의 자취와 비교해 모두 `1e-12` 기준을 적용합니다. 아핀 원천에서 한 점 구적의 오차는 보고만 합니다. [요소 정의](reference-comparisons.md#요소-정의).
