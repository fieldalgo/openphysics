# Fixed

## English

- `simcase`: **`W-PHASE-STEP` of `thermal.phase_change2d` is also given when more than 10 % of the melting material melts or freezes within one step.** It counted only nodes that crossed from solid to liquid at once, so a step in which many nodes each melted a part passed without a word, with the melted share 17 points off in one case. The page now also states how far the temperature of a heated wall lags while its first node melts. The solutions do not change. [Page](docs/packages/simcase/thermal_phase_change2d.md#results).

## 한국어

- `simcase`: **`thermal.phase_change2d`의 `W-PHASE-STEP`이 한 걸음에 녹는 재료의 10 %보다 많이 녹거나 얼 때도 붙습니다.** 고체에서 액체로 한 번에 건너간 절점만 세었으므로, 여러 절점이 조금씩 녹는 걸음은 말없이 지나갔습니다. 한 사례에서는 녹은 비율이 17 %포인트 틀렸습니다. 첫 절점이 녹는 동안 데우는 벽의 온도가 얼마나 늦는지도 문서에 적었습니다. 해는 바뀌지 않습니다. [문서](packages/simcase/thermal_phase_change2d.md#결과).
