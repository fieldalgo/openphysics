# Changed

## English

- `galerkin`, `simcase`: transient unsaturated flow with Newton's method takes up to a third less time: the trials of the line search no longer evaluate derivatives they do not use. Answers keep their bits.

## 한국어

- `galerkin`, `simcase`: Newton 법을 쓰는 과도 불포화 흐름이 최대 3분의 1쯤 빨라졌습니다. 선 탐색의 시도가 쓰지 않는 도함수를 더는 계산하지 않습니다. 답은 비트까지 같습니다.
