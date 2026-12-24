# Added

## English

- `galerkin`: **cohesive-zone delamination in 3D** (`galerkin.cohesive_zone3d`). `solve_cohesive_zone_3d` separates two bodies of ten-node tetrahedra along a matching interface surface with the bilinear mixed-mode law of the 2D module, its sliding a vector in the surface, and returns the force–displacement curve, the damage of every interface element, the delaminated and process-zone areas and the energies. It warns of a load step that breaks the work balance and of an interface with too few elements across the softening zone, whose number per load step is `softening_zone_element_count`. New physmat registry names `delaminated_area`, `process_zone_area` and `softening_zone_element_count`. [3D cohesive zones](docs/packages/galerkin/cohesive_zone3d.md).

## 한국어

- `galerkin`: **3D 응집 영역 박리**(`galerkin.cohesive_zone3d`). `solve_cohesive_zone_3d`는 10절점 사면체로 된 두 물체를 맞닿은 계면을 따라 떼어 놓습니다. 2D 모듈의 쌍선형 혼합 모드 법칙을 쓰되 미끄럼은 계면 안의 벡터이며, 힘–변위 곡선, 계면 요소마다의 손상, 박리·과정 영역 넓이, 에너지를 돌려줍니다. 일 수지를 깨는 하중 단계와, 연화 영역을 가로지르는 요소가 모자란 계면에는 경고하며, 하중 단계마다의 요소 수는 `softening_zone_element_count`입니다. physmat 등록부에 `delaminated_area`, `process_zone_area`, `softening_zone_element_count`를 더했습니다. [3D 응집 영역](packages/galerkin/cohesive_zone3d.md).
