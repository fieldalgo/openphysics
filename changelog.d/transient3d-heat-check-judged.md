# Changed

## English

- The page of `thermal.transient3d` gives the judging of its mesh check at the last time: of 57 runs more than 5 % off on 160 random documents, none is silent, nor any of 20 whose source was switched off for the last step. A warning on a run judged right (1 of 38) or within 1 % (1 of 30), and the time limit (1.57 times the run on a layer stack whose run takes 0.09 s, measured on the code as it lands) are registered, not met; on a large mesh with few steps the check can take about five times the run. A source that a multiphysics coupling brings in now leaves the one `I-HEAT-RESOLUTION-SKIPPED` line the page promises. A `mechanics.thermoelastic3d` run now computes the held faces of its heat check inside the check's guard. The pages of `thermal.steady3d` and `mechanics.thermoelastic3d` name three chips off inside the plate by 12 to 23 % of the span with no warning.

## 한국어

- `thermal.transient3d` 문서가 마지막 시각 메시 검사의 판정을 적습니다. 무작위 문서 160건에서 5 % 넘게 틀린 57건 중 침묵한 것이 없고, 마지막 단계에 열원을 끈 20건도 그렇습니다. 맞다고 판정된 실행(38건 중 1건)과 1 % 안 실행(30건 중 1건)의 경고, 시간 한계(들어갈 코드로 잰, 실행이 0.09 s인 층 쌓기에서 1.57배)는 등록했으나 미충족이며, 메시가 크고 단계가 적으면 검사가 실행의 다섯 배쯤 걸릴 수 있습니다. 다중물리 결합이 넣는 열원은 이제 문서가 말한 대로 `I-HEAT-RESOLUTION-SKIPPED` 한 줄을 남깁니다. `mechanics.thermoelastic3d` 실행은 이제 열 검사가 잡는 면을 검사의 보호 안에서 계산합니다. `thermal.steady3d`와 `mechanics.thermoelastic3d` 문서는 경고 없이 판 안에서 폭의 12–23 % 틀린 칩 셋을 적습니다.
