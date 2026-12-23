# Added

## English

- `galerkin.thermal3d.solve_steady_heat_3d` (linear tetrahedra) and `galerkin.transient_heat3d.solve_transient_heat_3d`: **direction-dependent conductivity.** `thermal_conductivity` takes a symmetric positive definite (3, 3) tensor, alone or per region beside scalars, for circuit boards, laminates and composites. `galerkin.anisotropic_material.principal_tensor` makes one from the values along the material axes. Scalar results are unchanged, bit for bit. [Page](docs/packages/galerkin/thermal3d.md#direction-dependent-conductivity).

## 한국어

- `galerkin.thermal3d.solve_steady_heat_3d`(선형 사면체)와 `galerkin.transient_heat3d.solve_transient_heat_3d`: **방향에 따라 다른 열전도율.** `thermal_conductivity`가 대칭 양의 정부호 (3, 3) 텐서를 단독으로, 또는 영역별로 스칼라와 섞어 받습니다. 회로 기판, 적층판, 복합재에 씁니다. `galerkin.anisotropic_material.principal_tensor`가 재료 축을 따른 값에서 텐서를 만듭니다. 스칼라 결과는 비트까지 그대로입니다. [문서](packages/galerkin/thermal3d.md#방향에-따라-다른-열전도율).
