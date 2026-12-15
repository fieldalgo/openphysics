# Added

## English

- Tests: **stored scikit-fem values for a coax driven through caller-supplied TEM port modes.** A record in `tests/galerkin/reference_values/scikit-fem/` (with an NPZ payload) holds the 2 × 2 scattering matrix at 1 and 3 GHz of a registered coax (inner radius 0.25 mm, outer 1 mm, length 6 mm, ε_r = 4, with and without a lossy 2.2 + 0.05i slab) and the integral of E along every edge for one drive, solved by an independent scikit-fem 12.0.2 assembly with lowest-order Nédélec edges, its own P1 Laplace port mode and a direct solve. It is a same-discretization, report-only comparison, stored before the solver it will check. [Stored reference values](docs/stored-reference-values.md).

## 한국어

- 시험: **사용자가 준 TEM 포트 모드로 구동한 동축의 scikit-fem 저장값.** `tests/galerkin/reference_values/scikit-fem/`의 레코드(NPZ 페이로드)에 등록한 동축(내경 0.25 mm, 외경 1 mm, 길이 6 mm, ε_r = 4, 손실 판 2.2 + 0.05i 있음·없음)의 1·3 GHz 2 × 2 산란 행렬과 한 구동의 모든 변을 따른 E 적분을, 독립 scikit-fem 12.0.2 조립(최저차 Nédélec 변, 자체 P1 Laplace 포트 모드, 직접 풀이)으로 푼 값을 담았습니다. 같은 이산화의 보고 전용 비교이며, 이 값으로 검사할 풀이보다 먼저 저장했습니다. [저장된 기준값](stored-reference-values.md).
