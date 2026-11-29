# Fixed

## English

- `simcase`: **`thermal.transient3d`'s `relative_conservation_residual` reads small on a correct solve.** It divided each interval's imbalance by the magnitudes of that interval's net totals. So it read about 1 whenever those totals cancelled or had decayed to rounding: a body settling at an ambient, a wall between two ambients at steady state, a flux in on one face and out on another, an insulated body after its source. It now divides by the run's largest gross heat rate, the sum over nodes of the five terms' magnitudes, maximised over the intervals; the summary reports it as `largest_gross_heat_rate` (W). The reviewer's cases read at most 1e-9, and a 1 % storage error still reads at least 1e-3. With a run-level scale, an interval whose own flows are small can hide a large relative error of its own. [Results](docs/packages/simcase/thermal_transient3d.md).

## 한국어

- `simcase`: **`thermal.transient3d`의 `relative_conservation_residual`이 바르게 푼 경우 작게 읽힙니다.** 이 키는 구간의 불균형을 그 구간 알짜 합계의 크기로 나눴습니다. 그래서 그 합계들이 상쇄되거나 반올림 수준으로 줄면 1 가까이를 읽었습니다. 주위 온도로 가라앉는 물체, 정상 상태에서 두 주위 온도 사이의 벽, 한 면으로 들어와 다른 면으로 나가는 열유속, 열원이 꺼진 뒤의 단열된 물체가 그런 경우입니다. 이제는 실행의 가장 큰 총 열률로 나눕니다. 총 열률은 다섯 항 크기를 절점마다 더한 합이고, 그 최댓값을 구간들에서 취하며, 요약은 이를 `largest_gross_heat_rate`(W)로 보고합니다. 검토자의 경우들은 1e-9 이하로 읽히고, 저장 오차 1 %는 여전히 1e-3 이상으로 읽힙니다. 실행 단위의 척도를 쓰므로, 자기 흐름이 작은 구간은 그 구간의 큰 상대 오차를 숨길 수 있습니다. [결과](packages/simcase/thermal_transient3d.md).
