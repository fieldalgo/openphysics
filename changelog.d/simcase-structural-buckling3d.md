# Added

## English

- simcase: **`solve_structural_buckling3d` finds the load factors of a static state simcase has solved.** Given the supports, the moduli and the static displacement of the loads on a mesh from the mesher or its ten-node `quadratic_mesh3d`, it returns galerkin's lowest positive load factors, shapes and residuals, with its version and the locking warnings worded as for `solve_structural_modes3d`. The supports are checked first; galerkin's refusals are its `ValueError`, and a factorization out of memory a `MemoryError`. On a clamped column its factors equal galerkin's own route exactly.

## 한국어

- simcase: **`solve_structural_buckling3d`가 simcase가 푼 정적 상태의 하중계수를 구합니다.** 메시 생성기의 메시나 그 10절점 `quadratic_mesh3d`에서 지지, 탄성 계수, 하중의 정적 변위를 주면 galerkin이 구한 가장 낮은 양의 하중계수, 모양, 잔차를 돌려주며, galerkin의 버전과 `solve_structural_modes3d`처럼 적은 잠김 경고도 함께 돌려줍니다. 지지를 먼저 검사합니다. galerkin의 거절은 그 `ValueError`이고, 메모리가 모자란 인수분해는 `MemoryError`입니다. 한끝이 고정된 기둥에서 그 하중계수는 galerkin 자신의 경로와 정확히 같습니다.
