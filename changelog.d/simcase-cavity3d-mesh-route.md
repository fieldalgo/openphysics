# Added

## English

- `simcase`: **`em.cavity3d` runs on a version 1 `3d` component meshed by `mesh.element_size`.** Boxes are meshed by meshloom and a stack of slab layers by `meshine.extrude`; the cavity is solved by `galerkin.solve_cavity` (empty, every wall PEC) or `galerkin.solve_material_cavity` (materials or conducting walls). Walls are named by the route's boundary names, a wall on a selection is carved out of the tags it covers, and the new `magnetic_walls` key gives perfect magnetic walls in an empty perfect-walled cavity. Before any solve the free edges are bounded at 85,000 (empty, PEC) and 45,000 (materials or lossy walls), measured under 4 GB on a four-core machine. Documents with `mesh.subdivision_count` run as before. The kind equals the engine bit for bit on the same mesh, and scikit-fem's Nédélec element on that mesh gives the same wavenumbers to 1e-13. [Reference comparison](docs/reference-comparisons.md#cavity-modes-on-a-meshed-3d-component).

## 한국어

- `simcase`: **`em.cavity3d`가 `mesh.element_size`로 메시한 버전 1 `3d` 구성 요소에서 실행됩니다.** 상자는 meshloom으로, 슬랩 층 하나의 묶음은 `meshine.extrude`로 메시하고, 공동은 `galerkin.solve_cavity`(빈 공동, 모든 벽 PEC) 또는 `galerkin.solve_material_cavity`(재료나 전도 벽)로 풉니다. 벽은 경로의 경계 이름으로 부르고, 선택 영역의 벽은 그 영역이 덮는 태그에서 잘라 내며, 새 키 `magnetic_walls`는 완전 도체 벽의 빈 공동에 완전 자기 벽을 줍니다. 풀이 전에 자유 변을 85,000(빈 공동, PEC)과 45,000(재료나 손실 벽)으로 제한하며, 4코어 기계에서 4 GB 아래로 측정한 값입니다. `mesh.subdivision_count` 문서는 전과 같이 실행됩니다. 같은 메시에서 이 종류는 엔진과 비트 단위로 같고, 같은 메시 위 scikit-fem Nédélec 요소는 같은 파수를 1e-13까지 냅니다. [참조 비교](reference-comparisons.md#메시한-3d-구성-요소의-공동-모드).
