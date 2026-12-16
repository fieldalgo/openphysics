# Added

## English

- `galerkin`: **cohesive-zone delamination in 2D** (`galerkin.cohesive_zone2d`). Zero-thickness interface elements between two regions of a planar P1 mesh (`split_mesh_at_interface` duplicates the shared nodes) carry a bilinear mixed-mode traction–separation law with Benzeggagh–Kenane toughness and damage that never heals; `solve_cohesive_zone_2d` follows load steps under a controlled displacement (load point or crack mouth) by Newton's method on the bordered system, with adaptive substeps and a dissipation-controlled arc-length fallback for snap-backs, and returns the load–displacement curve, damage per interface element, delaminated and process-zone lengths and the dissipated energy, external work and strain energy. New physmat registry names for the law and the outputs. [Cohesive-zone delamination](docs/packages/galerkin/cohesive_zone2d.md).

## 한국어

- `galerkin`: **2D 응집 영역 박리**(`galerkin.cohesive_zone2d`). 평면 P1 메시의 두 영역 사이 두께 0 계면 요소(`split_mesh_at_interface`가 공유 절점을 둘로 나눔)가 Benzeggagh–Kenane 인성과 되돌아가지 않는 손상을 가진 쌍선형 혼합 모드 견인–분리 법칙을 가집니다. `solve_cohesive_zone_2d`는 제어 변위(하중점 또는 균열 입구) 아래 하중 단계를 경계 행렬에 대한 Newton 방법으로 따라가며, snap-back에는 적응 하위 단계와 소산 제어 호장법 대체 경로를 쓰고, 하중–변위 곡선, 계면 요소마다의 손상, 박리·과정 영역 길이, 소산 에너지·외부 일·변형 에너지를 돌려줍니다. 법칙과 출력의 physmat 등록부 이름을 더했습니다. [응집 영역 박리](packages/galerkin/cohesive_zone2d.md).
