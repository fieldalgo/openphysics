# Added

## English

- `galerkin`: **a consistent start for the transient 2D fluid–structure coupling.** `solve_transient_fsi_2d(consistent_start=True)` solves the coupled accelerations at the first instant: the fluid's acceleration problem on the start mesh and the solid's, iterated on the interface acceleration. The solid then starts with the fluid's force and added mass, instead of the acceleration in equilibrium with its own loads, which a loaded start makes thousands of times too large at a high added-mass ratio. The default stays the earlier start, bit for bit. [2D FSI](docs/packages/galerkin/fsi.md#transient-coupling).

## 한국어

- `galerkin`: **비정상 2D 유체–구조 연성의 일관된 시작.** `solve_transient_fsi_2d(consistent_start=True)`는 첫 시각의 연성 가속도를 풉니다. 시작 격자 위 유체의 가속도 문제와 고체의 가속도를 경계면 가속도에 대해 반복합니다. 그러면 고체는 자신의 하중과만 평형인 가속도 대신 유체의 힘과 부가 질량을 지닌 채 시작합니다. 하중이 걸린 시작에서는 부가 질량비가 크면 그 가속도가 수천 배 커집니다. 기본값은 이전 시작을 비트까지 그대로 유지합니다. [2D FSI](packages/galerkin/fsi.md#비정상-연성).
