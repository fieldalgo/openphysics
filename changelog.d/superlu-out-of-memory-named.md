# Fixed

## English

- `galerkin`, Studio: **a factorization that runs out of memory is named as that.** SuperLU reports some failed allocations as `SystemError: gstrf was called with invalid arguments`. The heat and static elastic solves in 3D, at both element orders, now raise `MemoryError` with the number of equations, as the state-space models did, and a CAD run ends with the memory limit's refusal (`CAD_RESULT_LIMIT` `memory`) and its advice instead of "The study worker did not finish". Any other `SystemError` is unchanged, and so is every result to the bit.

## 한국어

- `galerkin`, Studio: **인수분해가 메모리를 얻지 못하면 그렇다고 말합니다.** SuperLU는 메모리를 얻지 못한 일을 때로 `SystemError: gstrf was called with invalid arguments`로 알립니다. 이제 3D 열과 정적 탄성 풀이는 두 요소 차수 모두에서, 상태공간 모델이 하던 대로 방정식 수와 함께 `MemoryError`를 던집니다. CAD 실행은 "The study worker did not finish" 대신 메모리 한도의 거부(`CAD_RESULT_LIMIT` `memory`)와 그 조언으로 끝납니다. 다른 `SystemError`와 모든 결과는 비트까지 전과 같습니다.
