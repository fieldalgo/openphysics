# Changed

## English

- `simcase`: **`thermal.transient3d`, not yet released, defines `relative_conservation_residual` against the run's largest gross heat rate.** The key divided each interval's imbalance by the magnitudes of that interval's net totals. So on a correct solve it read about 1 wherever those totals cancelled or had decayed to rounding. It now divides by D, the run's largest gross heat rate: per interval, the sum over nodes of the five terms' magnitudes, maximised over the intervals. The summary reports D as `largest_gross_heat_rate` (W), and `conservation_scale` is gone. On their test grids, a settling body, a wall between two ambients, a flux in through one face and out through another, and an insulated body after its source read at most 1e-9. A 1 % storage error still reads at least 1e-3. With long steps a correct run reads larger, because D falls while the imbalance stays at rounding (2.6e-8 for two 10,000 s steps). An interval whose own flows are small can hide a large relative error of its own. [Results](docs/packages/simcase/thermal_transient3d.md).

## 한국어

- `simcase`: **아직 공개되지 않은 `thermal.transient3d`가 `relative_conservation_residual`을 실행의 가장 큰 총 열률에 견주어 정의합니다.** 이 키는 구간의 불균형을 그 구간 알짜 합계의 크기로 나눴습니다. 그래서 바르게 푼 경우에도 그 합계들이 상쇄되거나 반올림 수준으로 줄면 1 가까이를 읽었습니다. 이제는 D, 곧 실행의 가장 큰 총 열률로 나눕니다. D는 구간마다 다섯 항 크기를 절점마다 더한 합이고, 그 최댓값을 구간들에서 취합니다. 요약은 D를 `largest_gross_heat_rate`(W)로 보고하며 `conservation_scale`은 없어졌습니다. 가라앉는 물체, 두 주위 온도 사이의 벽, 한 면으로 들어와 다른 면으로 나가는 열유속, 열원이 꺼진 뒤의 단열된 물체는 시험 시각 격자에서 1e-9 이하로 읽히고, 저장 오차 1 %는 여전히 1e-3 이상으로 읽힙니다. 걸음이 길면 바르게 푼 실행도 더 크게 읽힙니다. 불균형은 반올림에 머무르는데 D가 줄기 때문입니다(10,000 s 걸음 두 개에서 2.6e-8). 자기 흐름이 작은 구간은 그 구간의 큰 상대 오차를 숨길 수 있습니다. [결과](packages/simcase/thermal_transient3d.md).
