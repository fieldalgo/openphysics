# Fixed

## English

- `galerkin`: `solve_navier_stokes_3d(solver="gmres")` on a closed box of liquid at rest under gravity stopped with "Newton stagnated" (1 mm water box) or a GMRES stall (1 m box), where the direct solve gives rest. GMRES left a velocity error of order `eta ||b|| / |F|` with no flow to compare it with, which the continuity part of the normalized residual never accepted. Each linear solve now first computes the pressure that best balances the load and returns it after 0 iterations when it alone meets the tolerance: the box gives a velocity of exactly zero and the hydrostatic pressure at a normalized residual of 1.3e-13. Every other measured case is unchanged bit for bit. [Iterative solver](docs/packages/galerkin/navier_stokes3d.md#iterative-solver-gmres).

## 한국어

- `galerkin`: 중력 아래 정지한 닫힌 액체 상자에서 `solve_navier_stokes_3d(solver="gmres")`는 직접 풀이가 정지 상태를 주는 곳에서 "Newton stagnated"(1 mm 물 상자)나 GMRES 정체(1 m 상자)로 멈췄습니다. GMRES가 견줄 유동이 없는 `eta ||b|| / |F|` 정도의 속도 오차를 남겼고, 정규화 잔차의 연속 부분이 이를 결코 받아들이지 않았기 때문입니다. 이제 각 선형 풀이는 먼저 하중과 가장 잘 균형을 이루는 압력을 구하고, 그것만으로 허용치를 만족하면 반복 0회로 돌려줍니다: 상자는 정확히 0인 속도와 정수압을 정규화 잔차 1.3e-13으로 줍니다. 잰 다른 모든 사례는 비트 단위로 그대로입니다. [반복 풀이](packages/galerkin/navier_stokes3d.md#반복-풀이gmres).
