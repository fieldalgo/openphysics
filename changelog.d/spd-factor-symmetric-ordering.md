# Changed

## English

- `galerkin`: **symmetric positive definite systems are factored with a symmetric ordering and no pivoting.** The supported elastic free block (without a spring interface), the steady 3D heat direct solves (linear and ten-node) and the transient 3D heat step matrix without thermal contact call SuperLU with `permc_spec="MMD_AT_PLUS_A"`, `SymmetricMode` and `diag_pivot_thresh=0` (`galerkin.core.solve.spd_options()`) instead of SciPy's COLAMD ordering with partial pivoting. On the measured cubes the factor holds 23–42 % fewer entries, is made 1.6–2.4 times faster and the solve's peak memory is 22–40 % lower; the solutions agree with the earlier ordering to rounding (within 2.9e-14 of the largest value), not bit for bit. Thermal contact, spring interfaces, Stokes and every other factor keep their options. [Factor ordering](docs/packages/galerkin/elasticity3d.md#factor-ordering).

## 한국어

- `galerkin`: **대칭 양의 정부호 계를 대칭 순서에 피벗 없이 분해합니다.** 지지된 탄성 자유 블록(스프링 접합면 없을 때), 정상 3D 열 직접 풀이(선형·10절점), 열접촉 없는 과도 3D 열의 구간 행렬이 SciPy의 COLAMD 순서·부분 피벗 대신 `permc_spec="MMD_AT_PLUS_A"`, `SymmetricMode`, `diag_pivot_thresh=0`(`galerkin.core.solve.spd_options()`)으로 SuperLU를 부릅니다. 잰 정육면체에서 분해의 항목은 23–42 % 적고, 분해는 1.6–2.4배 빠르며, 풀이의 최대 메모리는 22–40 % 낮습니다. 해는 전 순서와 반올림 수준에서 같고(최댓값의 2.9e-14 이내) 비트까지 같지는 않습니다. 열접촉, 스프링 접합면, Stokes와 다른 모든 분해는 옵션이 그대로입니다. [분해 순서](packages/galerkin/elasticity3d.md#분해-순서).
