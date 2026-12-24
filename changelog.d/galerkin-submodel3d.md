# Added

## English

- `galerkin`: **`galerkin.submodel3d`, a fine local model driven by a coarse global solution.** `solve_submodel_elasticity_3d` and `solve_submodel_steady_heat_3d` prescribe the global displacement or temperature on the faces where the piece is cut out, compare the traction or heat flux of both models on each cut, and refuse a cut outside the global mesh, a global result with thermal strain and one of another mesh. A forgotten cut and another material behind a cut give a warning. `compare_submodel_stress_3d` compares two pieces, to see whether a cut was too near. Linear and quadratic meshes may be mixed. [Submodelling](docs/packages/galerkin/submodel3d.md).

## 한국어

- `galerkin`: **거친 전체 해로 고운 조각을 푸는 `galerkin.submodel3d`.** `solve_submodel_elasticity_3d`와 `solve_submodel_steady_heat_3d`는 조각을 잘라낸 면에 전체 모델의 변위나 온도를 주고, 절단면마다 두 모델의 면력이나 열유속을 비교하며, 전체 메시 밖의 절단면, 열변형이 든 전체 해, 다른 메시의 해는 거부합니다. 빠뜨린 절단면과 절단면 뒤의 다른 재료에는 경고합니다. `compare_submodel_stress_3d`는 두 조각을 비교해 절단면이 너무 가까웠는지 보여 줍니다. 1차와 2차 메시를 섞어도 됩니다. [부분 모델](packages/galerkin/submodel3d.md).
