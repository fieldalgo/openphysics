# Fixed

## English

- `galerkin`: **a direct solve of a matrix with a row of zeros is refused as singular instead of ending the process on macOS.** SciPy's SuperLU meets such a row with BLAS calls whose arguments are illegal; OpenBLAS printed that and went on to the singular factor, but Apple's Accelerate ended the Python process without a message (a phase-field body cut off by a band of damage 1 with residual_stiffness 0). Every SuperLU factor now refuses a square matrix with a row or a column of zeros only, with SuperLU's own "exactly singular" error, before it is factored; the refusals that follow are unchanged.

## 한국어

- `galerkin`: **0만 있는 행이 있는 행렬의 직접 풀이가 macOS에서 프로세스를 끝내는 대신 특이로 거절됩니다.** SciPy의 SuperLU는 그런 행에서 인자가 잘못된 BLAS를 부르는데, OpenBLAS는 그것을 적고 특이 분해로 넘어갔지만 Apple의 Accelerate는 메시지 없이 Python 프로세스를 끝냈습니다(residual_stiffness 0에서 손상 1의 띠로 잘린 phase-field 물체). 이제 모든 SuperLU 분해가 0만 있는 행이나 열이 있는 정방 행렬을 분해하기 전에 SuperLU 자신의 "exactly singular" 오류로 거절하고, 그 뒤의 거절은 그대로입니다.
