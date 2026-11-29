# Added

## English

- `galerkin`: **Quadratic (P2) electrostatics.** `solve_electrostatics` and `capacitance_matrix` take `element_order=2` (default 1, unchanged bit for bit), planar, axisymmetric and with the open boundary. The unknowns are the nodes and edge midpoints of straight-sided triangles, with exact element integrals including the `2 pi r` measure. Results keep their shape: node potentials, centroid fields, and nodal charges with each edge's charge split between its endpoints, so the conductor charges and the energy are exact sums. On the axisymmetric coax the capacitance error falls at order 3.98 (1.89e-8 at n = 32) against P1's 2.00, and is 115 times smaller at the same number of unknowns. Curved polygonal boundaries keep their `O(h^2)` geometric error. [P2 electrostatics](docs/packages/galerkin/electrostatics_p2.md).

## 한국어

- `galerkin`: **2차(P2) 정전기.** `solve_electrostatics`와 `capacitance_matrix`가 평면, 축대칭, 개방 경계 모두에서 `element_order=2`를 받습니다(기본값 1은 비트 단위로 그대로). 미지수는 직선 변 삼각형의 절점과 변 중점이며, `2 pi r` 측도를 포함한 요소 적분이 정확합니다. 결과의 모양은 그대로입니다: 절점 전위, 무게중심의 장, 그리고 변의 전하를 양 끝점에 나눈 절점 전하이므로 도체 전하와 에너지의 합이 정확합니다. 축대칭 동축에서 정전용량 오차가 P1의 2.00차 대신 3.98차로 줄고(n = 32에서 1.89e-8), 같은 미지수 개수에서 115배 작습니다. 곡선 다각형 경계는 `O(h^2)` 기하 오차를 그대로 지닙니다. [P2 정전기](packages/galerkin/electrostatics_p2.md).
