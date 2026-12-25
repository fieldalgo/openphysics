# Added

## English

- simcase: **The CAD steady heat run can be solved with second-order elements**: the run, job and estimate routes take `element_order` 2, solve the same mesh's ten-node tetrahedra, and record the order, the edge nodes and the temperature at every node; order 1 stays the default and its records are unchanged. The estimate uses the measured memory line of 190 MB plus 6.7 MB per 1000 tetrahedra for this run.

## 한국어

- simcase: **CAD 정상 열 실행을 2차 요소로 풀 수 있습니다**: 실행, 작업, 추정 경로가 `element_order` 2를 받아 같은 메시의 10절점 사면체로 풀고, 차수와 변 절점과 모든 절점의 온도를 기록합니다. 기본은 1차이며 그 기록은 바뀌지 않습니다. 추정은 이 실행에 잰 메모리 선, 190 MB에 사면체 1000개마다 6.7 MB를 씁니다.
