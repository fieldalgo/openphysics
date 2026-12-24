# Fixed

## English

- `simcase`: **`joule.transient3d` and `thermoelectric.transient3d` say when their time steps are too long.** Both step with backward Euler and gave no warning: in 55 of 115 random documents the temperature was more than 5 % of its range off. They now add `W-TIME-STEP` as the transient heat documents do; no result changes. The estimate is often too large with one to three steps, and the step it advises can be too long right after the start. The example `thermoelectric_pulse_cooling` was itself 4.8 % (6.9 K) off after its pulse and now takes 68 steps in place of 30 (1.7 %). [What it was judged on](docs/packages/simcase/thermoelectric3d.md#long-steps).

## 한국어

- `simcase`: **`joule.transient3d`와 `thermoelectric.transient3d`가 시간 단계가 너무 길면 알립니다.** 둘 다 후진 오일러로 풀면서 아무 경고도 내지 않았습니다. 무작위 문서 115개 가운데 55개에서 온도가 온도 폭의 5 % 넘게 틀렸습니다. 이제 과도 열 문서처럼 `W-TIME-STEP`을 더합니다. 결과는 바뀌지 않습니다. 단계가 하나에서 셋이면 어림이 지나치게 클 때가 많고, 권하는 단계가 시작 직후에는 길 수 있습니다. 예제 `thermoelectric_pulse_cooling`도 펄스 뒤에 4.8 %(6.9 K) 틀리고 있어서 단계를 30개에서 68개로 늘렸습니다(1.7 %). [무엇으로 판정했나](packages/simcase/thermoelectric3d.md#긴-단계).
