# Added

## English

- `simcase.studio`: **a run's `measured` gives the size of its sparse factorizations.** The solve child records every SuperLU factorization through `galerkin.factorizations.record_factorizations` and charges it to the running phase. `measured.factors` holds, per phase that factored (electric, heat or structure), the count, the largest and the total of SuperLU's stored entries; a sweep adds its points' counts and keeps the largest. The numbers are read without copying a factor, so the peak memory they help explain is not raised by measuring it.

## 한국어

- `simcase.studio`: **실행의 `measured`가 희소 분해의 크기를 알려 줍니다.** 풀이 자식 프로세스는 `galerkin.factorizations.record_factorizations`로 모든 SuperLU 분해를 기록하고 실행 중인 단계에 셉니다. `measured.factors`는 분해를 한 단계(electric, heat, structure)마다 그 횟수와 SuperLU 저장 항목 수의 최댓값, 합계를 담습니다. 스윕은 점들의 횟수와 합계를 더하고 최댓값을 유지합니다. 분해를 복사하지 않고 읽으므로, 측정 때문에 설명하려는 최대 메모리가 커지지 않습니다.
