# Added

## English

- `galerkin`: **`solve_steady_heat_3d(..., element_order=2)` solves steady heat on ten-node tetrahedra.** The ten-node solve was reachable only through a private module. The new keyword (default 1, unchanged) takes conductivity and source per region or tetrahedron, prescribed temperatures by face tag or ten-node dof, inward flux, convection and the preconditioner, and refuses every other option by name. It returns a `QuadraticSteadyHeat3DResult`: the usual fields on the mesh nodes, with lumped rates, plus `full_temperature`, the `full_*` rates and the `quadratic_mesh`. Its arrays equal the internal solve's to the bit, and a temperature quadratic in z is reproduced within 1e-12. [Ten-node tetrahedra](docs/packages/galerkin/thermal3d.md#ten-node-tetrahedra-element_order2).

## 한국어

- `galerkin`: **`solve_steady_heat_3d(..., element_order=2)`가 10절점 사면체에서 정상 열을 풉니다.** 10절점 풀이는 비공개 모듈로만 닿았습니다. 새 인자(기본 1, 변화 없음)는 영역·사면체별 열전도율과 열원, 면 태그나 10절점 자유도로 준 고정 온도, 유입 열유속, 대류, 전처리를 받고, 다른 선택은 이름을 들어 거부합니다. 결과는 `QuadraticSteadyHeat3DResult`입니다. 메시 절점의 보통 필드(열류는 몰아 준 값)에 `full_temperature`, `full_*` 열류, `quadratic_mesh`가 더해집니다. 배열은 내부 풀이와 비트 단위로 같고, z에 대한 2차 온도는 1e-12 이내로 재현됩니다. [10절점 사면체](packages/galerkin/thermal3d.md#10절점-사면체element_order2).
