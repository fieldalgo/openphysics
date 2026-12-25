# Fixed

## English

- `galerkin`: **a 3D creep history that leaves small strains says so.** The private `galerkin._creep3d` is a small-strain solver, but a load that keeps creeping a body gave strains of hundreds and more without a word. A `CreepStrainWarning` now names the largest strain and the first instant above 10 %. Results do not change. [Creep](docs/packages/galerkin/creep.md).

## 한국어

- `galerkin`: **작은 변형률을 벗어난 3D 크리프 이력을 알립니다.** 비공개 `galerkin._creep3d`는 작은 변형률 풀이인데, 물체를 계속 크리프시키는 하중에서 수백이 넘는 변형률을 말없이 답했습니다. 이제 `CreepStrainWarning`이 가장 큰 변형률과 10 %를 처음 넘는 시각을 알립니다. 결과는 바뀌지 않습니다. [크리프](packages/galerkin/creep.md).
