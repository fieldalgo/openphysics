# Changed

## English

- `galerkin`: **the material cavity factors its shifted operators in SuperLU's symmetric mode, about 18 times faster on a 6,189-node mesh.** The complex-symmetric operators `S - sigma M` (the eigen search) and `T(k0^2)` (the impedance iteration) keep the `MMD_AT_PLUS_A` ordering and add `options={"SymmetricMode": True}` with SuperLU's default `diag_pivot_thresh=1.0`, which prefers the diagonal pivot; the gradient Gram matrix keeps the ordering alone. On one machine (Intel Xeon, Python 3.12.3, one BLAS thread) the slab-loaded cavity at h = 0.06 m (6,189 nodes) solved in 11.94 s instead of 210.41 s, with the same six frequencies to the digits printed; the material-cavity test files took 74.25 s instead of 75.71 s. Over a 432-box copper-wall scan and every material solve of the cavity test files, every case that solved before still solves, every frequency is within 7.1e-15 (relative) of the previous one, and every returned eigenpair's relative residual is at most 1.2e-11. [Material cavity](docs/packages/galerkin/material_cavity.md#numerical-method-and-failure-policy).

## 한국어

- `galerkin`: **재료 공진기가 이동된 연산자를 SuperLU의 대칭 모드로 분해하여, 절점 6,189개 메시에서 약 18배 빨라집니다.** 복소 대칭 연산자 `S - sigma M`(고유값 탐색)과 `T(k0^2)`(임피던스 반복)는 `MMD_AT_PLUS_A` 순서를 그대로 쓰고 `options={"SymmetricMode": True}`와 SuperLU 기본값 `diag_pivot_thresh=1.0`을 더합니다. 이 모드는 대각 피벗을 우선합니다. 기울기 Gram 행렬은 순서만 씁니다. 한 기계(Intel Xeon, Python 3.12.3, BLAS 스레드 하나)에서 h = 0.06 m(절점 6,189개)의 슬래브 공진기는 210.41초 대신 11.94초에 풀렸고, 여섯 진동수는 출력한 자릿수까지 같았습니다. 재료 공진기 테스트 파일은 75.71초 대신 74.25초 걸렸습니다. 구리 벽 상자 432개 검사와 공진기 테스트 파일의 모든 재료 풀이에서, 전에 풀리던 경우는 모두 그대로 풀리고, 모든 진동수는 이전 값과 상대 7.1e-15 안에서 같으며, 반환한 모든 고유쌍의 상대 잔차는 1.2e-11 이하입니다. [재료 공진기](packages/galerkin/material_cavity.md#수치-방법과-실패-정책).
