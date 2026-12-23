# Changed

## English

- `galerkin`: **2D Navier–Stokes solves assemble the convection matrix once per iterate.** The residual of a step and the system of the next step used the same matrix and assembled it twice. The last matrix is now kept for the same velocity and density; results are bit-identical. Fluid-structure coupling, which repeats steady flow solves, gains most. [Navier–Stokes flow](docs/packages/galerkin/navier_stokes.md).

## 한국어

- `galerkin`: **2D Navier–Stokes 풀이가 대류 행렬을 반복마다 한 번만 조립합니다.** 한 단계의 잔차와 다음 단계의 연립식이 같은 행렬을 쓰는데 두 번 조립했습니다. 이제 속도와 밀도가 같으면 마지막 행렬을 다시 씁니다. 결과는 비트까지 같습니다. 정상 유동 풀이를 되풀이하는 유체-구조 연성에서 가장 많이 줄어듭니다. [Navier–Stokes 유동](packages/galerkin/navier_stokes.md).
