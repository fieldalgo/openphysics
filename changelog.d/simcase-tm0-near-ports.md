# Fixed

## English

- `simcase`, `galerkin`: **`em.tm0_axisymmetric` warns when a port is too near a discontinuity.** A port is a magnetic wall to the modes above TEM, so near a step of the line the solve converges to a wrong S: up to 0.84 off, in silence, close to the cutoff. A run now measures those modes on each port and reports `W-PORT-NEAR` with the length to add; `--strict` stops on it and `physics.<name>.accept` acknowledges it. `solve_axisymmetric_tm0` returns the estimate as `higher_mode_error` and the modes' decay as `higher_mode_attenuation_constant`. No S changes. [TM0 ports](docs/packages/simcase/em_axisymmetric.md#tm0-ports-emtm0_axisymmetric).

## 한국어

- `simcase`, `galerkin`: **포트가 불연속에 너무 가까우면 `em.tm0_axisymmetric`가 경고합니다.** 포트는 TEM 위의 모드에 자기벽이라, 선로의 계단 가까이에서는 풀이가 틀린 S로 수렴합니다. 차단 가까이에서 말없이 0.84까지 틀렸습니다. 이제 실행이 포트마다 그 모드를 재어 `W-PORT-NEAR`와 더할 길이를 알립니다. `--strict`는 그때 멈추고, `physics.<name>.accept`로 확인합니다. `solve_axisymmetric_tm0`는 이 셈을 `higher_mode_error`로, 모드의 감쇠를 `higher_mode_attenuation_constant`로 돌려줍니다. S는 바뀌지 않습니다. [TM0 포트](packages/simcase/em_axisymmetric.md#tm0-포트emtm0_axisymmetric).
