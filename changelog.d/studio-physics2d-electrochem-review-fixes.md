# Fixed

## English

- Studio: on the 2D physics page, a record that keeps fields at some instants only (`steps.fields_at`) gives its colour range "over the N kept instants", not "over all M instants". At an instant without fields, a range held at one instant names that instant ("Colour range of instant k, t = … s, the last shown with fields"). Where a field has no value at the shown instant (a transient potential at t = 0), the line says there is no value there, not "Infinity to -Infinity", and the colour bar reads —.
- Studio: the electrochemistry page keeps the fields of the initial state, the first solved time and the last of a long run in time, the rest evenly spaced, so a field's extreme in the first step is in the colour range. Beside the first step's rows it lists the steps checked against two half steps (the summary's `halved_steps`) and states the engine's rule of which steps are checked. The refusal of a first step that its halves do not reproduce, or that reaches a negative concentration, shows the kind's next step: take smaller steps throughout the study, or refine the steps where the current changes.
- Studio: on the 2D physics page, switching the colour range to "at this instant" while standing on an instant without fields no longer gives the kept instants' numbers as this instant's: it holds the last shown map's range of one instant, else the range of the last instant with fields before this one, else says no fields are kept at or before this instant.

## 한국어

- Studio: 2D 물리 화면에서 일부 순간에만 장을 남긴 기록(`steps.fields_at`)은 색 범위를 "모든 M개 순간"이 아니라 "남긴 N개 순간 전체"로 줍니다. 장이 없는 순간에서 한 순간의 범위를 그대로 두면 그 순간을 적습니다("Colour range of instant k, t = … s, the last shown with fields"). 보이는 순간에 장의 값이 없으면(t = 0의 시간 전위) 줄은 "Infinity to -Infinity"가 아니라 그곳에 값이 없다고 적고, 색 막대는 —를 읽습니다.
- Studio: 전기화학 화면은 긴 시간 실행에서 초기 상태, 처음 푼 시각, 마지막의 장을 남기고 나머지를 고르게 남기므로, 첫 걸음에서 생긴 장의 극값이 색 범위에 들어갑니다. 첫 걸음의 행 곁에 반 걸음 둘과 견준 걸음(요약의 `halved_steps`)을 나열하고, 어느 걸음을 견주는지 엔진의 규칙을 적습니다. 반 걸음 둘이 재현하지 않거나 음의 농도에 닿은 첫 걸음의 거부는 종류의 다음 단계를 보입니다: 해석 전체에서 걸음을 줄이거나, 전류가 바뀌는 곳의 걸음을 잘게 나누라.
- Studio: 2D 물리 화면에서 장이 없는 순간에 색 범위를 "이 순간"으로 바꾸어도 남긴 순간들의 수를 이 순간의 것으로 적지 않습니다: 마지막으로 보인 한 순간의 범위를, 없으면 이 앞에서 장이 있는 마지막 순간의 범위를 두고, 그것도 없으면 이 순간까지 남긴 장이 없다고 적습니다.
