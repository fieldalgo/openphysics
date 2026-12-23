# Changed

## English

- `galerkin`: **adaptive 3D heat factors its matrix faster.** The matrix is symmetric positive definite and now uses a symmetric ordering, with about 2 times less factorization time. Results change by rounding: on new problems the temperatures met the bound registered against extended-precision references. The refined meshes are the same in the compared problems, and refusals are unchanged.

## 한국어

- `galerkin`: **적응 3D 열이 행렬을 더 빨리 분해합니다.** 행렬이 대칭 양의 정부호라 이제 대칭 순서로 분해하고, 분해 시간이 약 절반으로 줄었습니다. 결과는 반올림만큼 바뀝니다. 새 문제의 온도는 확장 정밀도의 참값과 견주어 미리 등록한 기준을 지켰습니다. 견준 문제에서 세분한 메시는 같고, 거부는 그대로입니다.
