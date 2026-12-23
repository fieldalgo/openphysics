# Changed

## English

- `galerkin`: **a solver can keep a sparse factor while the matrix it factors comes back bitwise the same.** An internal helper reuses the last SuperLU factor only when the next matrix has the same shape, dtype, index arrays and value bytes, compared in full with no hash. It releases the old factor before making a new one, so at most one is alive, and it never keeps a factor that raised. An optional size bound leaves a larger factor unkept. Answers are bit for bit those of factoring every time. The solvers that use it are listed in their own entries.

## 한국어

- `galerkin`: **분해하는 행렬이 비트까지 같게 다시 오면 풀이기가 희소 분해를 남겨 두고 다시 쓸 수 있습니다.** 내부 도우미는 다음 행렬의 모양, 자료형, 색인 배열, 값의 바이트가 모두 같을 때만 앞 SuperLU 분해를 다시 씁니다. 해시 없이 전부 비교합니다. 새 분해 전에 옛 분해를 놓으므로 살아 있는 분해는 많아야 하나이고, 실패한 분해는 남기지 않습니다. 크기 한도를 주면 그보다 큰 분해는 남기지 않습니다. 답은 매번 분해할 때와 비트까지 같습니다. 이 도우미를 쓰는 풀이기는 각자의 항목에 적습니다.
