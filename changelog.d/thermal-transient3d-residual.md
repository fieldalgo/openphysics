# Fixed

## English

- `simcase`: **`thermal.transient3d`'s `relative_conservation_residual` no longer reads 1 on a balanced interval with no flow.** On an interval whose generated, reaction, prescribed and convective totals are all exactly 0 (a source window that is off, an insulated body), the imbalance is rounding and was divided by itself. It is now divided by C·Θ/Δt: the total heat capacity times the run's temperature span, over the interval. The summary reports C·Θ as `conservation_scale` (J). Every interval with flow keeps its value byte for byte. [Results](docs/packages/simcase/thermal_transient3d.md).

## 한국어

- `simcase`: **`thermal.transient3d`의 `relative_conservation_residual`이 흐름 없는 균형 구간에서 더는 1을 보이지 않습니다.** 생성, 반력, 지정, 대류 합계가 모두 정확히 0인 구간(꺼진 열원 창, 단열된 물체)에서는 불균형이 반올림인데 자기 자신으로 나뉘었습니다. 이제 C·Θ/Δt, 곧 전체 열용량에 실행의 온도 폭을 곱하고 구간으로 나눈 값으로 나눕니다. 요약은 C·Θ를 `conservation_scale`(J)로 보고합니다. 흐름이 있는 구간은 모두 값이 바이트까지 그대로입니다. [결과](packages/simcase/thermal_transient3d.md).
