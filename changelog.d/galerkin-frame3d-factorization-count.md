# Changed

## English

- galerkin: **the nonlinear frame engine counts its factorizations of the tangent.** Every LU of K (also of the Jacobi-scaled tangent of the mechanism test) and every LDLᵀ of its symmetric part adds one to a private process counter, `galerkin._frame3d_nonlinear.factorization_count()`: a deterministic cost measure of a path, used to compare path controls. Paths are unchanged. [3D frames](docs/packages/galerkin/frame3d.md).

## 한국어

- galerkin: **비선형 골조 엔진이 접선 행렬을 분해한 횟수를 셉니다.** K의 LU(기구 검사의 Jacobi 척도 접선 포함)와 대칭 부분의 LDLᵀ마다 비공개 프로세스 카운터 `galerkin._frame3d_nonlinear.factorization_count()`가 하나씩 늘어납니다. 경로 제어를 비교하는 결정적 비용 척도입니다. 경로는 그대로입니다. [3D 골조](packages/galerkin/frame3d.md).
