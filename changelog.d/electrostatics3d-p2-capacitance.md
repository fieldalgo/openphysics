# Added

## English

- `galerkin`: **3D capacitance matrices with quadratic tetrahedra.** `capacitance_matrix_3d(..., element_order=2)` computes the Maxwell capacitance matrix with 10-node tetrahedra on the same straight-sided mesh, by the direct solve or `solver="amg-pcg"`. Conductors stay node sets: the midpoint of an edge whose two endpoints the same conductor holds takes its potential, so order 2 is never above order 1 on the same mesh. It matches the layered plate exactly and an independent scikit-fem `ElementTetP2` matrix to 4.2e-16, and on concentric spheres it converges at order 2.36 where order 1 shows 1.12. The default `element_order=1` is unchanged bit for bit; `solve_electrostatics_3d` stays linear and `shared_factor` is not taken with order 2. [3D electrostatics](docs/packages/galerkin/electrostatics_3d.md#quadratic-tetrahedra-element_order2).

## 한국어

- `galerkin`: **2차 사면체로 3D 정전용량 행렬을 계산합니다.** `capacitance_matrix_3d(..., element_order=2)`가 같은 직선 메시의 10절점 사면체로 맥스웰 정전용량 행렬을 직접 풀이나 `solver="amg-pcg"`로 계산합니다. 도체는 여전히 노드 집합이며, 두 끝점을 같은 도체가 잡은 변의 중점이 그 전위를 가지므로 같은 메시에서 2차가 1차보다 크지 않습니다. 층판과 정확히 맞고, 독립 scikit-fem `ElementTetP2` 행렬과 4.2e-16로 맞으며, 동심구에서 1차가 1.12 차수일 때 2.36 차수로 수렴합니다. 기본 `element_order=1`은 비트 단위로 그대로이고, `solve_electrostatics_3d`는 1차이며 2차에서는 `shared_factor`를 받지 않습니다. [3D 정전기](packages/galerkin/electrostatics_3d.md#2차-사면체-element_order2).
