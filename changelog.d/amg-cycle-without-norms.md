# Changed

## English

- `galerkin`: **the AMG preconditioner applies PyAMG's hierarchy itself, giving the same vector faster.** One V-cycle from zero, with PyAMG's smoothers, transfers and coarse solve, without the two residual norms PyAMG's `solve` computes around a single cycle. Those norms decide nothing there, yet each costs a product with the finest matrix. Results are the same bit for bit; the cycle is 7 to 16 % faster on a 263,016-unknown elastic system. With `OPENPHYSICS_GALERKIN_THREADS` above 1, the residual, restriction and prolongation of levels of at least 20,000 rows are split by rows over the threads, with the same bits. `core.threads.RowSplitMatvec` now also takes BSR matrices. Both the steady 3D heat and the static 3D elastic AMG paths use it. [3D elasticity](docs/packages/galerkin/elasticity3d.md).

## 한국어

- `galerkin`: **AMG 전처리가 PyAMG의 계층을 직접 적용해 같은 벡터를 더 빨리 냅니다.** 0에서 시작하는 V-사이클 한 번에 PyAMG의 평활자·전달·가장 거친 풀이를 쓰되, PyAMG `solve`가 사이클 한 번 앞뒤로 계산하는 잔차 노름 두 개는 계산하지 않습니다. 그 노름은 거기서 아무것도 정하지 않지만 각각 가장 고운 행렬과의 곱 한 번입니다. 결과는 비트까지 같고, 미지수 263,016개 탄성 계에서 사이클이 7~16 % 빨라졌습니다. `OPENPHYSICS_GALERKIN_THREADS`가 1보다 크면 행 20,000개 이상인 단계의 잔차·제한·연장을 행으로 나눠 스레드에서 계산하며 비트는 같습니다. `core.threads.RowSplitMatvec`는 이제 BSR 행렬도 받습니다. 정상 3D 열과 정적 3D 탄성의 AMG 경로가 모두 이것을 씁니다. [3D 탄성](packages/galerkin/elasticity3d.md).
