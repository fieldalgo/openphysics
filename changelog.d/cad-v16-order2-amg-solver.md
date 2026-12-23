# Changed

## English

- `simcase`: **The CAD document version 16 contract describes the order 2 solve with PyAMG and the record's `solver`.** Where PyAMG is installed, the iteration is preconditioned with algebraic multigrid; the `unsolved` refusal says which preconditioner was used, and without PyAMG suggests installing it. An order 2 record gains `solver`: the preconditioner, the iterations and whether a factorization solved the system. Order 1 records do not change.

## 한국어

- `simcase`: **CAD 문서 버전 16 계약에 PyAMG를 쓰는 2차 풀이와 기록의 `solver`를 적었습니다.** PyAMG가 설치되어 있으면 반복은 대수 다중격자로 전처리합니다. 거부 `unsolved`는 어느 전처리를 썼는지 알리며, PyAMG가 없으면 설치를 권합니다. 2차 기록은 `solver`, 곧 전처리, 반복 수, 분해가 계를 풀었는지를 얻습니다. 1차 기록은 바뀌지 않습니다.
