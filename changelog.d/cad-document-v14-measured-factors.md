# Changed

## English

- `simcase`: **A CAD run record's `measured` may hold the size of its factorizations.** `measured.factors` gives, for each phase that factored a matrix with galerkin's sparse LU, the number of factorizations and the largest and summed entries of their factors. Like the rest of `measured`, it is optional and not part of what a record means; it is the measurement the memory model of the direct solver paths is fitted on.

## 한국어

- `simcase`: **CAD 실행 기록의 `measured`가 분해의 크기를 담을 수 있습니다.** `measured.factors`는 galerkin의 희소 LU로 행렬을 분해한 단계마다 분해 수와 인자 항목 수의 가장 큰 값과 합을 줍니다. `measured`의 나머지처럼 선택이며 기록의 뜻에 속하지 않고, 직접 풀이 경로의 메모리 모형을 맞추는 측정입니다.
