# Changed

## English

- `galerkin`: **a transient species run with a NaN or infinite value in a callable of time is refused by the probe with a `ValueError` naming the datum and the time** (it was `SpeciesTransportConvergenceError`). The time-data probe reads sources, fluxes and a velocity callback before the step's Newton solves, so it meets such a value first; a steady solve still refuses a non-finite source with `SpeciesTransportConvergenceError`. [2D species transport](docs/packages/galerkin/species_transport.md).

## 한국어

- `galerkin`: **시간의 호출 가능 객체에 NaN이나 무한대 값이 있는 과도 화학종 계산은 탐침이 자료와 시각을 대는 `ValueError`로 거부합니다**(전에는 `SpeciesTransportConvergenceError`). 시간 자료 탐침은 스텝의 Newton 풀이 전에 원천, 플럭스와 속도 콜백을 읽으므로 그런 값을 먼저 만납니다. 정상 풀이는 여전히 유한하지 않은 원천을 `SpeciesTransportConvergenceError`로 거부합니다. [2D 화학종 수송](packages/galerkin/species_transport.md).
