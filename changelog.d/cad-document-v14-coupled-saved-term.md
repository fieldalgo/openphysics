# Changed

## English

- `simcase`: **The CAD version 14 contract adds terms per saved interval and per step to a coupled thermo-elastic run's advisory memory.** Such a run keeps each saved interval's structure result until it ends and appends a few arrays at every step, so the coupled sum adds 0.34 MB per 1000 structure tetrahedra for each saved interval beyond 10 and 0.02 for each step beyond 10, the counts the factor 2.49 was fitted on. The coefficients come from single measured runs and are extrapolated beyond 10; the terms only raise the advice and refuse nothing.

## 한국어

- `simcase`: **CAD 버전 14 계약이 연성 열탄성 실행의 조언 메모리에 저장 구간마다와 걸음마다의 항을 더합니다.** 그런 실행은 저장 구간마다 구조 결과를 끝날 때까지 지키고 걸음마다 배열 몇 개를 덧붙이므로, 연성 합은 인자 2.49를 맞춘 10을 넘는 저장 구간마다 구조 사면체 1000개당 0.34 MB, 10을 넘는 걸음마다 0.02 MB를 더합니다. 계수는 잰 실행 하나씩에서 나왔고 10 너머는 외삽입니다. 이 항들은 조언을 올리기만 하며 아무것도 거부하지 않습니다.
