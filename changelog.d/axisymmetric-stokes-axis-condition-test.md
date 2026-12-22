# Added

## English

- `galerkin`: **a test detects a missing axis condition in the axisymmetric Stokes and Navier–Stokes solvers.** Two registered injections had shown that the convergence orders do not reveal it. The new test, registered before it was run, reads the radial velocity on the axis: exactly 0 at every axis point, and 6.8e-5 to 6.3e-4 m/s against a largest speed of 2 m/s with the condition turned off. No solver changes. [Axisymmetric form](docs/packages/galerkin/stokes.md#axisymmetric-form).

## 한국어

- `galerkin`: **축대칭 Stokes·Navier–Stokes 풀이에서 축 조건이 빠지면 시험이 잡습니다.** 등록했던 주입 두 번에서 수렴 차수로는 누락이 드러나지 않았습니다. 실행 전에 등록한 새 시험은 축의 반지름 속도를 직접 읽습니다. 모든 축 점에서 정확히 0이고, 조건을 끄면 최대 속력 2 m/s에 대해 6.8e-5–6.3e-4 m/s입니다. 풀이는 바뀌지 않습니다. [축대칭 형식](packages/galerkin/stokes.md#축대칭-형식).
