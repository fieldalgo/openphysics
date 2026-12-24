# Fixed

## English

- `galerkin`: **the vector modes of a guide with loss or a PML take their eigenvalue from their vector.** The eigenvalue search leaves its rounding times the condition number of the mode, which is large for a mode that a PML absorbs: up to 1.5e-12 of the eigenvalue on `pml_leaky_slab.json`, and different from one processor to another. `x^T A x / x^T B x`, summed in twice the working precision, is within 2e-15 of the exact quotient there. Lossless guides return the same numbers as before. [Eigensolve](docs/packages/galerkin/waveguide_formulation.md).

## 한국어

- `galerkin`: **손실이나 PML이 있는 도파관의 벡터 모드는 고유값을 그 벡터에서 얻습니다.** 고유값 탐색은 반올림에 모드의 조건수를 곱한 오차를 남기며, PML이 흡수하는 모드에서는 이 수가 큽니다. `pml_leaky_slab.json`에서는 고유값의 1.5e-12까지였고 프로세서마다 달랐습니다. 두 배 정밀도로 더한 `x^T A x / x^T B x`는 그곳에서 정확한 몫과 2e-15 안에서 같습니다. 손실 없는 도파관의 값은 그대로입니다. [고유값 풀이](packages/galerkin/waveguide_formulation.md).
