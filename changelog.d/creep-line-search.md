# Changed

## English

- `galerkin`: **a 3D creep step whose Newton iteration diverges is solved with damped corrections.** The private `galerkin._creep3d` solves such a step once more, halving each correction until it lowers the residual, before it raises `CreepConvergenceError`. The seven of 48 random blocks that diverged are now solved, with stress and dissipation within 1.9 % of those with 8 times as many steps. Steps that converged before are the same bit for bit. [Creep](docs/packages/galerkin/creep.md).

## 한국어

- `galerkin`: **Newton 반복이 발산하는 3D 크리프 걸음을 보정을 줄여 풉니다.** 비공개 `galerkin._creep3d`는 그런 걸음을 `CreepConvergenceError`를 내기 전에 한 번 더 풀며, 보정마다 잔차가 줄 때까지 절반으로 줄입니다. 무작위 블록 48개 중 발산하던 일곱 개가 이제 풀리고, 응력과 소산은 걸음을 8배로 한 것의 1.9 % 안입니다. 전에 수렴하던 걸음은 비트까지 같습니다. [크리프](packages/galerkin/creep.md).
