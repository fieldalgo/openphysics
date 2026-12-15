# Added

## English

- `simcase`: **`mechanics.thermoelastic3d` takes `element_order: 2`, ten-node tetrahedra for both the heat and the thermal stress.** Absent or `1`, the run is unchanged to the bit (checked against main on six documents). At `2` the fixed temperatures and the supports hold every vertex and edge node of their faces, the solid takes the quadratic temperature, and the per-support forces and per-name heat rates use the six-node boundary rule; the fields hold every ten-node dof (layout `thermoelastic3d-p2-node-tet-regions-v1`). Checked before implementation against closed forms of laterally constrained layer stacks (temperature exact, stress error at most a fifth of linear elements', registered gates not met listed with their numbers), scikit-fem's ten-node tetrahedra on the same meshes (within 2.3e-11), and the strip curvature (1.23 % against 20.07 % for linear elements). [Element order](docs/packages/simcase/mechanics_thermoelastic3d.md#element-order).

## 한국어

- `simcase`: **`mechanics.thermoelastic3d`가 `element_order: 2`, 곧 열과 열응력 모두에 10절점 사면체를 받습니다.** 없거나 `1`이면 실행은 비트 단위로 같습니다(문서 여섯 개에서 main과 비교). `2`에서는 고정 온도와 지지가 그 면들의 꼭짓점과 변 절점을 모두 잡고, 고체가 2차 온도를 받으며, 지지별 힘과 이름별 열률은 6절점 경계 규칙을 씁니다. 필드는 모든 10절점 자유도를 담습니다(layout `thermoelastic3d-p2-node-tet-regions-v1`). 구현 전에 정한 기준으로, 가로로 구속한 층 쌓기의 닫힌 해(온도 정확, 응력 오차는 선형 요소의 1/5 이하, 충족하지 못한 등록 기준은 숫자와 함께 적음), 같은 메시의 scikit-fem 10절점 사면체(2.3e-11 이내), 띠 곡률(1.23 %, 선형 요소는 20.07 %)과 비교했습니다. [요소 차수](packages/simcase/mechanics_thermoelastic3d.md#요소-차수).
