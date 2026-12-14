# Added

## English

- Tests: **steady Navier–Stokes against stored scikit-fem values.** The lid-driven cavity at Re 100 on a `16 × 16` mesh was solved blind by an independent scikit-fem Taylor–Hood Newton solve on the same discretization; `tests/galerkin/test_crosscheck_navier_stokes.py` compares the velocity at every P2 location and the vertex pressure with the stored record within `max(1e-10, 10 ×` the two round-off floors`)` = `1e-10`. Measured: velocity `9.24e-13`, pressure `3.62e-13`. [2D steady Navier–Stokes flow](docs/packages/galerkin/navier_stokes.md).

## 한국어

- 시험: **정상 Navier–Stokes를 저장된 scikit-fem 값과 비교합니다.** Re 100 뚜껑 구동 공동(`16 × 16` 격자)을 같은 이산화의 독립 scikit-fem Taylor–Hood Newton 풀이로 맹검 계산했고, `tests/galerkin/test_crosscheck_navier_stokes.py`가 모든 P2 자리의 속도와 꼭짓점 압력을 저장 기록과 `max(1e-10, 10 ×` 두 반올림 바닥`)` = `1e-10` 안에서 비교합니다. 측정값은 속도 `9.24e-13`, 압력 `3.62e-13`입니다. [2D 정상 Navier–Stokes 유동](packages/galerkin/navier_stokes.md).
