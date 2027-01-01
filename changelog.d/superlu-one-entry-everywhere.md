# Fixed

## English

- `galerkin`, `simcase`, `sipi`: **every use of SciPy's SuperLU goes through galerkin's one entry, which refuses a structurally singular matrix before SuperLU can end the process on it.** 131 modules called SciPy's `splu`, `spilu`, `spsolve` or `factorized` directly; they now call galerkin's (simcase and sipi through `galerkin.kernels`), with the same arguments and the same answers, bit for bit. Eight eigenvalue searches that left SciPy's `eigs` or `eigsh` to factor with SuperLU themselves (a shift without an inverse, or a mass matrix without its inverse: duct sections, the frame's mechanism check, smallest eigenvalue and buckling factors, the FSI solid's first period, the shell path's count, the porous absorber's cut-on frequency and the structural modes without a dissected factor) now pass the same operator built through the entry. `tools/check_superlu_entry.py`, one of the repository's rules, fails on a new direct call, a star import, SciPy's sparse `inv` (it solves with `spsolve` inside), or such a search.

## 한국어

- `galerkin`, `simcase`, `sipi`: **SciPy의 SuperLU를 쓰는 곳은 모두 galerkin의 한 입구를 거치고, 그 입구가 구조적으로 특이한 행렬을 SuperLU가 프로세스를 끝내기 전에 거절합니다.** 131개 모듈이 SciPy의 `splu`, `spilu`, `spsolve`, `factorized`를 바로 불렀는데, 이제 galerkin의 것을 부릅니다(simcase와 sipi는 `galerkin.kernels`를 거침). 인자와 답은 비트까지 같습니다. SciPy의 `eigs`나 `eigsh`가 SuperLU로 스스로 분해하게 두던 고유값 찾기 여덟 곳(역 없이 준 이동, 또는 역 없이 준 질량 행렬: 덕트 단면, 골조의 기구 검사·가장 작은 고유값·좌굴 계수, FSI 고체의 첫 주기, 셸 경로의 개수, 다공 흡음재의 차단 주파수, 해부 분해가 없는 구조 모드)은 이제 같은 연산자를 입구를 거쳐 만들어 넘깁니다. 저장소 규칙의 하나인 `tools/check_superlu_entry.py`가 새로 바로 부르는 곳, 별표 import, SciPy의 희소 `inv`(안에서 `spsolve`로 풂), 그런 찾기를 잡습니다.
