# Fixed

## English

- `galerkin`: **`coupling_efficiency` refuses linearly dependent modes on any BLAS.** Only an exactly zero pivot of the modes' Gram matrix was refused: a mode with a scaled copy of itself returned an efficiency of about 1e-17 (or below zero), and two equal modes returned a number on macOS. The smallest eigenvalue of the Gram matrix scaled to a unit diagonal is now compared with the rounding of its sums. [Mode overlap](docs/packages/galerkin/mode_overlap.md).

## 한국어

- `galerkin`: **`coupling_efficiency`가 어느 BLAS에서나 일차 종속인 모드를 거절합니다.** 모드 Gram 행렬의 피벗이 정확히 0일 때만 거절해서, 모드와 그 배수는 약 1e-17(또는 0 아래)의 효율을 돌려주었고 macOS에서는 같은 두 모드가 수를 돌려주었습니다. 이제 대각을 1로 맞춘 Gram 행렬의 가장 작은 고윳값을 그 합의 반올림과 견줍니다. [모드 중첩](packages/galerkin/mode_overlap.md).
