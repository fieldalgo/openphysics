# Added

## English

- `galerkin`: `preconditioner="diagonal_then_amg"` for the static 3D elastic solves: **where the diagonal's iteration does not converge, AMG is tried once before a factorization is built**. What the diagonal solves keeps its bits. [Elasticity](docs/packages/galerkin/elasticity3d.md#amg-only-where-the-diagonal-does-not-converge-diagonal_then_amg).
- Studio CAD: first-order structural and thermo-structural studies use it where PyAMG is installed, so that a large part whose iteration stalls takes less memory and time than its factorization. The rule that accepts a solution is unchanged.

## 한국어

- `galerkin`: 정적 3D 탄성 풀이에 `preconditioner="diagonal_then_amg"`를 더했습니다. **대각 전처리의 반복이 수렴하지 않으면 인수분해를 하기 전에 AMG를 한 번 시도합니다.** 대각으로 풀리는 계의 결과는 비트까지 그대로입니다. [탄성](packages/galerkin/elasticity3d.md#대각으로-수렴하지-않을-때만-amg-diagonal_then_amg).
- Studio CAD: PyAMG가 설치되어 있으면 1차 구조 스터디와 열-구조 스터디가 이 방법을 씁니다. 반복이 멈춘 큰 부품을 인수분해보다 적은 메모리와 시간으로 풉니다. 해를 받아들이는 기준은 그대로입니다.
