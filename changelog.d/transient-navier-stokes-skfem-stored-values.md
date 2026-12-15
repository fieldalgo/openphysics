# Added

## English

- Tests: **stored scikit-fem values for the impulsively started cavity.** A record in `tests/galerkin/reference_values/scikit-fem/` holds the velocity at every P2 node and the vertex pressure (zero mean) at t = 1 for the lid-driven cavity at Re 100 started from rest (16 x 16 Taylor-Hood mesh, backward Euler then BDF2 with Δt = 0.05, Newton to a normalized residual of 1e-12), solved by an independent scikit-fem 12.0.2 assembly and direct solve. It is a same-discretization, report-only comparison. [Stored reference values](docs/stored-reference-values.md).

## 한국어

- 시험: **충격 출발 공동의 scikit-fem 저장값.** `tests/galerkin/reference_values/scikit-fem/`의 레코드에 정지 상태에서 출발한 Re 100 뚜껑 구동 공동(16 x 16 Taylor-Hood 메시, 첫 단계 후진 Euler 이후 BDF2, Δt = 0.05, 정규화 잔차 1e-12까지 Newton)의 t = 1 모든 P2 절점 속도와 꼭짓점 압력(평균 0)을, 독립 scikit-fem 12.0.2 조립과 직접 풀이로 계산한 값을 담았습니다. 같은 이산화의 보고 전용 비교입니다. [저장된 기준값](stored-reference-values.md).
