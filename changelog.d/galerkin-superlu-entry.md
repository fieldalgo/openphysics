# Fixed

## English

- `galerkin`: **a structurally singular matrix is refused before SuperLU sees it, in galerkin's own direct solves.** A square matrix with fewer independent places for pivots than rows (a row or a column of zeros, or two rows whose only entry is in the same column; stored zeros do not count) is refused as SciPy's function refuses an exactly singular one: `splu` and `factorized` with RuntimeError "Factor is exactly singular", `spilu` with RuntimeError "matrix is singular", `spsolve` with MatrixRankWarning and NaN. SuperLU can end the process on such a matrix instead (a segmentation fault on Linux, Apple Accelerate's exit on macOS). Every other answer is SciPy's, bit for bit; the check is one matching over the entries (0.5 ms for 10,000 unknowns, 4 ms for 64,000). This corrects the earlier entry on a row of zeros, which said every SuperLU factor refused it: only those through galerkin's core solve (`factored`, `spd_factor`) did.

## 한국어

- `galerkin`: **구조적으로 특이한 행렬을 galerkin 자신의 직접 풀이에서 SuperLU가 보기 전에 거절합니다.** 피벗이 놓일 독립된 자리가 행보다 적은 정방 행렬(0만 있는 행이나 열, 또는 하나뿐인 항이 같은 열에 있는 두 행; 저장된 0은 세지 않음)을 SciPy의 함수가 정확히 특이한 행렬을 거절하는 대로 거절합니다: `splu`와 `factorized`는 RuntimeError "Factor is exactly singular", `spilu`는 RuntimeError "matrix is singular", `spsolve`는 MatrixRankWarning과 NaN. 그런 행렬에서 SuperLU는 대신 프로세스를 끝낼 수 있습니다(Linux에서 세그멘테이션 폴트, macOS에서 Apple Accelerate의 종료). 다른 답은 모두 SciPy의 것과 비트까지 같고, 검사는 항 위의 매칭 한 번입니다(미지수 10,000개에 0.5 ms, 64,000개에 4 ms). 0만 있는 행에 대한 앞 항목이 모든 SuperLU 분해가 거절한다고 한 것을 바로잡습니다: galerkin의 core 풀이(`factored`, `spd_factor`)를 거친 것만 거절했습니다.
