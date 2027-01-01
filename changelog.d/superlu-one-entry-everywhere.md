# Fixed

## English

- `galerkin`, `simcase`, `sipi`: **every use of SciPy's SuperLU goes through galerkin's one entry, which refuses a structurally singular matrix before SuperLU can end the process on it.** 131 modules called SciPy's `splu`, `spilu`, `spsolve` or `factorized` directly; they now call galerkin's (simcase and sipi through `galerkin.kernels`), with the same arguments and the same answers, bit for bit. `tools/check_superlu_entry.py`, one of the repository's rules, fails on a new direct call.

## 한국어

- `galerkin`, `simcase`, `sipi`: **SciPy의 SuperLU를 쓰는 곳은 모두 galerkin의 한 입구를 거치고, 그 입구가 구조적으로 특이한 행렬을 SuperLU가 프로세스를 끝내기 전에 거절합니다.** 131개 모듈이 SciPy의 `splu`, `spilu`, `spsolve`, `factorized`를 바로 불렀는데, 이제 galerkin의 것을 부릅니다(simcase와 sipi는 `galerkin.kernels`를 거침). 인자와 답은 비트까지 같습니다. 저장소 규칙의 하나인 `tools/check_superlu_entry.py`가 새로 바로 부르는 곳을 잡습니다.
