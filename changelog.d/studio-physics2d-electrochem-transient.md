# Changed

## English

- Studio: on the 2D physics page, an electrochemistry run in time keeps its rows, values and balance at every solved time, and its fields at the kept instants (at most 101, as many as fit 8 MB). The slider steps through every time; at one without fields the map is empty, says so, and keeps the last map's colour range, zoom and field. The first solved time shows the first step's reports: "First time step" (restarted from the steady start, with the first attempt's reason in the engine's words) and "First step checked against two half steps" (yes or no); each state shows its rounding floor rows per porous electrode. `I-FIRST-STEP-RESTARTED` and `W-STEP-HALVES-DISAGREE` are also listed at that time. A refused first step shows the engine's reason and next step at the physics entry.

## 한국어

- Studio: 2D 물리 화면에서 시간에 따른 전기화학 실행은 행, 값, 수지를 푼 모든 시각에 남기고, 장은 남긴 순간에만 남깁니다(많아야 101개, 8 MB에 드는 만큼). 슬라이더는 모든 시각을 넘기며, 장이 없는 시각에서 지도는 비어 있고 그렇다고 말하며 마지막 지도의 색 범위, 확대, 장을 그대로 둡니다. 처음 푼 시각은 첫 걸음의 보고를 보입니다: "First time step"(정상 시작에서 다시 풂, 첫 시도가 멈춘 까닭을 엔진의 말로)과 "First step checked against two half steps"(yes 또는 no). 상태마다 다공 전극별 반올림 바닥 행을 보입니다. `I-FIRST-STEP-RESTARTED`와 `W-STEP-HALVES-DISAGREE`는 그 시각에도 나옵니다. 거부된 첫 걸음은 물리 항목에서 엔진의 까닭과 다음 단계를 보입니다.
