# Added

## English

- Tests: **stored scikit-fem values for the 3D driven waveguide with a lossy dielectric block.** A record in `tests/galerkin/reference_values/scikit-fem/` (with an NPZ payload) holds S11, S21 and the integral of E along every edge of the m = 6 Kuhn mesh (TE10 drive at 10 GHz, ε_r = 2.0 + 0.1i block, first-order port conditions), solved by an independent scikit-fem 12.0.2 assembly with lowest-order Nédélec edges and a direct solve. It is a same-discretization, report-only comparison. [Stored reference values](docs/stored-reference-values.md).

## 한국어

- 시험: **손실 유전체 블록이 있는 3D 구동 도파관의 scikit-fem 저장값.** `tests/galerkin/reference_values/scikit-fem/`의 레코드(NPZ 페이로드)에 m = 6 Kuhn 메시(10 GHz TE10 구동, ε_r = 2.0 + 0.1i 블록, 1차 포트 조건)의 S11, S21과 모든 변을 따른 E 적분을, 독립 scikit-fem 12.0.2 조립(최저차 Nédélec 변, 직접 풀이)으로 푼 값을 담았습니다. 같은 이산화의 보고 전용 비교입니다. [저장된 기준값](stored-reference-values.md).
