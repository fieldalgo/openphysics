# Fixed

## English

- `simcase.studio`: **a coupled run's `measured.phases` charges each solve to its own phase.** Inside the coupled Joule and thermo-elastic loops, the electric and elastic solves were counted under `heat`. The loops now enter `electric`, `heat` and `structure` as they switch solves, so the record's phase times show where a run spends its time; on one coupled electric, heat and structure run, 43.5 s electric, 0.5 s heat and 9.3 s structure, all of which had been shown as heat. The job route's progress (phase and interval) does not change per iterate.

## 한국어

- `simcase.studio`: **연성 실행의 `measured.phases`가 각 풀이를 제 단계에 셉니다.** 연성 Joule 반복과 열탄성 반복 안에서는 전기 풀이와 탄성 풀이 시간이 `heat`으로 잡혔습니다. 이제 반복이 풀이를 바꿀 때마다 `electric`, `heat`, `structure` 단계로 들어가므로, 기록의 단계별 시간이 실행 시간이 어디에 쓰였는지를 보여 줍니다. 전기, 열, 구조를 함께 푼 연성 실행 하나에서는 전기 43.5 s, 열 0.5 s, 구조 9.3 s였고, 이전에는 모두 열로 보였습니다. 작업 경로의 진행 표시(단계와 구간)는 반복마다 바뀌지 않습니다.
