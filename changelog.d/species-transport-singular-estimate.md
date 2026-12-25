# Fixed

## English

- galerkin: **a singular step-estimate matrix in a transient species run is a named convergence error.** In `solve_species_transport`, a SuperLU `RuntimeError` from factorizing a TR-BDF2 step's error-estimate matrix M + βJ escaped the step unconverted, so an adaptive run stopped instead of retrying. It is now `SpeciesTransportConvergenceError` naming "the error estimate of the step from t = …": an adaptive run rejects the step and halves it, down to its floor, and a fixed-step run raises it. Runs without such a failure are bitwise unchanged. [Page](docs/packages/galerkin/species_transport.md).

## 한국어

- galerkin: **과도 화학종 계산에서 스텝 오차 추정 행렬이 특이하면 이름을 단 수렴 오류가 됩니다.** `solve_species_transport`에서 TR-BDF2 스텝의 오차 추정 행렬 M + βJ를 인수분해하다 생긴 SuperLU `RuntimeError`가 변환되지 않고 스텝을 빠져나가, 적응 계산이 다시 시도하지 않고 멈췄습니다. 이제 "the error estimate of the step from t = …"를 이름으로 대는 `SpeciesTransportConvergenceError`이며, 적응 계산은 그 스텝을 거부하고 하한까지 반으로 줄이고, 고정 스텝 계산은 이 오류를 일으킵니다. 그런 실패가 없는 계산은 비트 단위로 그대로입니다. [문서](packages/galerkin/species_transport.md).
