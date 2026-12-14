# Changed

## English

- `simcase`: **CAD document version 14 states that a heat solution outside a table is refused during a coupled iteration.** With a relaxation below 1, a heat solution that leaves a table is refused even when the relaxed temperature stays inside, since the convergence test evaluates the table there and a converged run records it.

## 한국어

- `simcase`: **CAD 문서 버전 14가 연성 반복 중 표 밖의 열 풀이를 거부한다고 적습니다.** 완화가 1보다 작으면, 완화한 온도가 표 안에 있어도 표를 벗어난 열 풀이는 거부합니다. 수렴 검사가 그곳에서 표를 계산하고 수렴한 실행이 그것을 기록하기 때문입니다.
