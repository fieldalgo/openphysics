# Fixed

## English

- `simcase`, `galerkin`: **`em.driven3d` warns when a port is too near a dielectric that fills a part of the guide.** Higher modes that reach a port are absorbed with the constant of TE10, so the solve converges to a wrong scattering matrix: 0.54 off, in silence, with a slab of half the width 0.2 widths from the ports. A run now measures the higher modes on each port and reports `W-PORT-NEAR` with the length to add; `--strict` stops on it and `physics.<name>.accept` acknowledges it. `scattering_matrix_3d` returns the estimate as `higher_mode_error`. No scattering matrix changes. [Is a port far enough from the dielectric?](docs/packages/simcase/em_driven3d.md#is-a-port-far-enough-from-the-dielectric).

## 한국어

- `simcase`, `galerkin`: **도파관의 일부를 채운 유전체에 포트가 너무 가까우면 `em.driven3d`가 경고합니다.** 포트에 닿은 고차 모드를 TE10의 상수로 흡수하므로 풀이가 틀린 산란 행렬로 수렴합니다. 너비의 절반을 채운 판이 포트에서 너비의 0.2배 떨어졌을 때 말없이 0.54 틀렸습니다. 이제 실행이 포트마다 고차 모드를 재어 `W-PORT-NEAR`와 더할 길이를 알립니다. `--strict`는 그때 멈추고, `physics.<name>.accept`로 확인합니다. `scattering_matrix_3d`는 이 셈을 `higher_mode_error`로 돌려줍니다. 산란 행렬은 바뀌지 않습니다. [포트가 유전체에서 충분히 먼가?](packages/simcase/em_driven3d.md#포트가-유전체에서-충분히-먼가).
