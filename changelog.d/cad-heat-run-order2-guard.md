# Added

## English

- simcase: **The second-order CAD steady heat run records its solver path and refuses an unsolved system by name**: the record gains `solver` (preconditioner, iterations, whether it factored), and a system whose iteration is not accepted and whose factorization does not fit the memory limit is refused with `CAD_HEAT` `unsolved`, nothing factored.

## 한국어

- simcase: **2차 CAD 정상 열 실행이 풀이 경로를 기록하고 풀지 못한 계를 이름으로 거부합니다**: 기록에 `solver`(전처리, 반복 수, 분해 여부)가 붙고, 반복이 받아들여지지 않고 분해가 메모리 한도에 들지 않는 계는 아무것도 분해하지 않고 `CAD_HEAT` `unsolved`로 거부됩니다.
