# Fixed

## English

- `galerkin`: **a 3D creep step that diverges is refused.** The private `galerkin._creep3d` accepted a residual below the rounding of the strains of the iterate itself. When the global Newton iteration diverged, that scale grew with it, and steps came back as converged with inelastic strains of 1e12: 7 of 48 random blocks under ordinary strains of 0.1 to 0.9 %. The scale is now at most that of the strains known at the start of the step, and those steps raise `CreepConvergenceError`. The other 41 histories are the same bit for bit. [Creep](docs/packages/galerkin/creep.md).

## 한국어

- `galerkin`: **발산하는 3D 크리프 걸음을 거부합니다.** 비공개 `galerkin._creep3d`는 잔차가 그 반복 자신의 변형률이 내는 반올림보다 작으면 받아들였습니다. 전역 Newton 반복이 발산하면 이 크기도 함께 커져, 비탄성 변형률이 1e12인 걸음을 수렴했다며 돌려주었습니다. 0.1~0.9 %의 보통 변형을 준 무작위 블록 48개 중 7개였습니다. 이제 이 크기는 걸음을 시작할 때 아는 변형률의 것을 넘지 못하고, 그런 걸음은 `CreepConvergenceError`를 냅니다. 나머지 41개의 이력은 비트까지 같습니다. [크리프](packages/galerkin/creep.md).
