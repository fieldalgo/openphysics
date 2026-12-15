# Changed

## English

- `simcase`: **The saved-interval term of a coupled thermo-elastic run's advisory memory is split into what each saved interval keeps and what every step appends.** It is now 0.33 MB per 1000 structure tetrahedra for each saved interval beyond 10 plus 0.02 for each time step beyond 10, from a second measurement that varied the saving interval. No estimate decreases.

## 한국어

- `simcase`: **연성 열탄성 실행의 조언 메모리에서 저장 구간 항을 저장 구간마다 지키는 것과 걸음마다 덧붙는 것으로 나눕니다.** 이제 10을 넘는 저장 구간마다 구조 사면체 1000개당 0.33 MB, 10을 넘는 시간 걸음마다 0.02 MB이며, 저장 간격을 바꾼 두 번째 측정에서 나왔습니다. 어떤 추정도 줄지 않습니다.
