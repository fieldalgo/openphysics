# Added

## English

- `galerkin`: **an opt-in algebraic multigrid preconditioner for steady 3D heat.** `solve_steady_heat_3d(..., preconditioner="amg")` preconditions the iteration used above 10,000 free unknowns with one smoothed-aggregation V-cycle from PyAMG (MIT), installed by the new extra `galerkin[amg]` (`pyamg>=5.4.1,<6`). The entry test, scaling, correction rounds, cap, gates and direct fallback are unchanged, so results are accepted on the same terms; the default `"diagonal"` gives the same bits as before and never imports PyAMG. The setup uses `weighting="local"` so that it draws no random number. On the 10,001-unknown test box the iteration takes 46 iterations instead of 413. [Optional AMG preconditioner](docs/packages/galerkin/thermal3d.md#optional-amg-preconditioner).

## 한국어

- `galerkin`: **정상 3D 열에 선택형 대수 다중격자 전처리를 더했습니다.** `solve_steady_heat_3d(..., preconditioner="amg")`는 자유 미지수 10,000개 초과에서 쓰는 반복을 PyAMG(MIT)의 평활 집합 V-사이클 한 번으로 전처리합니다. PyAMG는 새 extra `galerkin[amg]`(`pyamg>=5.4.1,<6`)로 설치합니다. 진입 검사, 크기 조정, 보정 회차, 상한, 판정 문턱, 직접 풀이 대체는 그대로이므로 결과는 같은 조건으로 받아들여집니다. 기본값 `"diagonal"`은 예전과 비트가 같고 PyAMG를 불러오지 않습니다. 설정은 난수를 뽑지 않도록 `weighting="local"`을 씁니다. 자유 미지수 10,001개의 시험 상자에서 반복 수는 413회 대신 46회입니다. [선택 AMG 전처리](packages/galerkin/thermal3d.md#선택-amg-전처리).
