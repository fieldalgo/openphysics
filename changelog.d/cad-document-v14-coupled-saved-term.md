# Changed

## English

- `simcase`: **The CAD version 14 contract adds a term per saved interval to a coupled thermo-elastic run's advisory memory.** Such a run keeps each saved interval's structure result until it ends, so the coupled sum adds 0.34 MB per 1000 structure tetrahedra for each saved interval beyond 10, the number the factor 2.49 was fitted on. The coefficient is measured on one run and extrapolated beyond 10 intervals; the term only raises the advice and refuses nothing.

## 한국어

- `simcase`: **CAD 버전 14 계약이 연성 열탄성 실행의 조언 메모리에 저장 구간마다의 항을 더합니다.** 그런 실행은 저장 구간마다 구조 결과를 끝날 때까지 지키므로, 연성 합은 인자 2.49를 맞춘 10 구간을 넘는 저장 구간마다 구조 사면체 1000개당 0.34 MB를 더합니다. 계수는 한 실행에서 잰 것이며 10 구간 너머는 외삽입니다. 이 항은 조언을 올리기만 하며 아무것도 거부하지 않습니다.
