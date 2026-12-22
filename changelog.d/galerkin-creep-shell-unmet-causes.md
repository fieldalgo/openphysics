# Changed

## English

- galerkin: **causes of seven criteria recorded as registered, not met in 3D creep and shells**. The cause was undocumented for each. A study registered before its experiments looked for them, and the verdicts and thresholds are unchanged.
  - Creep, the 1D reference's 200-vs-400 difference: the P2 reference itself converges at order 2, which explains the difference. The study's own exactness check missed its bound at rounding level, so this is not formally confirmed.
  - Creep, B7's energy-balance order: the residual is exactly the backward-Euler energy defect, in its pre-asymptotic range for Garofalo.
  - Shells: the pressurized sphere's error is the flat-facet error (R/h) Δθ², largest on the pole fan of its grid.
  - Shells: the laminated free expansion and the bimetal twist sit at the rounding sensitivity of the assembled system.
  - Not established, with what was ruled out: the Anand Newton order and the cross-ply cylinder's error, a discretization error that converges with refinement in both directions.
  - No engine change. The experiments are `studies/creep3d_unmet_causes.py` and `studies/shell_unmet_causes.py`. [Creep](docs/packages/galerkin/creep.md#causes-of-three-b-misses-study-after-the-results), [shells](docs/packages/galerkin/shell.md#validation-of-laminated-shells).

## 한국어

- galerkin: **3D 크리프와 쉘에서 등록, 미달로 기록된 기준 일곱 개의 원인**. 모두 원인이 적혀 있지 않았습니다. 실험 전에 등록한 조사로 원인을 찾았고, 판정과 공차는 그대로입니다.
  - 크리프, 1D 기준의 200 대 400 차이: P2 기준 자체가 2차로 수렴해 그 차이를 설명합니다. 다만 조사 자체의 정확성 점검이 반올림 수준에서 공차를 넘어 형식상 확정하지는 못했습니다.
  - 크리프, B7 에너지 균형 차수: 잔차가 후방 오일러의 에너지 결손과 정확히 같고, Garofalo에서는 점근 전 범위입니다.
  - 쉘: 가압 구의 오차는 평면 facet 오차 (R/h) Δθ²이며 격자의 극점 부채꼴에서 가장 큽니다.
  - 쉘: 적층 자유 팽창과 바이메탈 비틀림은 조립된 계의 반올림 민감도에 걸립니다.
  - 밝히지 못한 것(배제한 것과 함께): Anand Newton 차수, 그리고 직교 적층 원통의 오차. 원통의 오차는 두 방향으로 세분하면 모두 수렴하는 이산화 오차입니다.
  - 엔진 변경은 없습니다. 실험은 `studies/creep3d_unmet_causes.py`와 `studies/shell_unmet_causes.py`입니다. [크리프](packages/galerkin/creep.md#b-항목-세-개의-원인-결과-뒤의-조사), [쉘](packages/galerkin/shell.md#적층-쉘-검증).
