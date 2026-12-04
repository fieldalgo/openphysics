# Fixed

## English

- `simcase`: `joule.transient3d`'s `relative_conservation_residual` is `thermal.transient3d`'s: each interval's imbalance over the run's largest gross heat rate, which the summary reports as `largest_gross_heat_rate` (W). It used to read 1.0 on a correct solve after the electric window, where the voltage is off, the body is insulated and every flow is 0. The tested documents now read at most 3.8e-15, a 1 % storage error still reads at least 1e-3, and a run that reads more than 1e-6 on an interval, or whose temperature is not finite or falls to 0 K or below, is refused at `study.time` (`E-CONTRACT`, `E-DOMAIN`, `E-TEMPERATURE-NONPOSITIVE`), naming the interval, or the time and place of the temperature. An interval whose own flows are small can hide a large relative error of its own. [Transient Joule heating in 3D](docs/packages/simcase/joule_transient3d.md#results).

## 한국어

- `simcase`: `joule.transient3d`의 `relative_conservation_residual`이 `thermal.transient3d`와 같은 정의, 곧 구간마다 불균형을 실행의 가장 큰 총 열률로 나눈 값이 되며, 요약은 이 총 열률을 `largest_gross_heat_rate`(W)로 보고합니다. 지금까지는 전기 창이 끝난 뒤, 곧 전압이 꺼지고 물체가 단열되어 모든 흐름이 0인 구간에서 올바른 풀이에도 1.0으로 읽혔습니다. 이제 시험한 문서는 3.8e-15 이하로 읽히고 저장 오차 1 %는 여전히 1e-3 이상으로 읽히며, 한 구간에서 1e-6을 넘게 읽히거나 온도가 유한하지 않거나 0 K 이하로 떨어지는 실행은 `study.time`에서 구간, 또는 그 온도의 시간과 위치를 밝혀 거부합니다(`E-CONTRACT`, `E-DOMAIN`, `E-TEMPERATURE-NONPOSITIVE`). 자기 흐름이 작은 구간은 그 구간의 큰 상대 오차를 숨길 수 있습니다. [3D 과도 Joule 가열](packages/simcase/joule_transient3d.md#결과).
