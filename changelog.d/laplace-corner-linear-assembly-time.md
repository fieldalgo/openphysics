# Changed

## English

- `galerkin`: **the linear corner-panel assembly takes about a third of the time.** The potentials of both quadrature orders come from one call, and equal mixed panel pairs and their mirror images are integrated once in an assembly. The matrices are the same to the last bit. [Two-mode corner half-space assembly](docs/packages/galerkin/laplace_boundary.md#two-mode-corner-half-space-assembly).

## 한국어

- `galerkin`: **선형 모서리 패널 조립의 시간이 약 3분의 1로 줄었습니다.** 두 구적 차수의 퍼텐셜을 한 번의 호출로 구하고, 한 조립 안에서 같은 혼합 패널 쌍과 그 거울상은 한 번만 적분합니다. 행렬은 마지막 비트까지 같습니다. [두 모드 모서리 half-space 조립](packages/galerkin/laplace_boundary.md#두-모드-모서리-half-space-조립).
