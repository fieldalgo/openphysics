# Changed

## English

- Studio: on the 2D physics page, an electrochemistry run in time no longer draws the solver's start for the potentials at t = 0 (0 V) as a result. φ and φ₁ are grey there with a note, the probe reads "no value", and their colour range over all instants leaves the first state out. Before, that start spoiled the range. The shared record format gains an optional per-field list of the instants a field has no value at (`no_value_at`). Records without it read as before.

## 한국어

- Studio: 2D 물리 화면에서 시간에 따른 전기화학 실행은 t = 0의 전위에 대한 해석기의 시작값(0 V)을 더는 결과로 그리지 않습니다. 그곳의 φ와 φ₁은 설명과 함께 회색이고, 탐침은 "no value"를 읽으며, 모든 순간에 걸친 색 범위는 첫 상태를 뺍니다. 전에는 그 시작값이 범위를 망쳤습니다. 공유 기록 형식에 장마다 값이 없는 순간의 목록(`no_value_at`)이 선택 항목으로 더해지며, 그것이 없는 기록은 예전처럼 읽힙니다.
