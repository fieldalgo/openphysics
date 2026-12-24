# Changed

## English

- meshloom, Studio CAD: **a model of many bodies is meshed in less time.** To name the regions, the mesher tested each body's inner point against every tetrahedron; it now tests a point only against the tetrahedra whose box holds it. On a board with 400 packages (396,000 tetrahedra) this step takes 1.3 s instead of 35 s, and the whole volume mesh 81 s instead of 107 s. Meshes are the same bit for bit.

## 한국어

- meshloom, Studio CAD: **바디가 많은 모델의 메시가 빨라집니다.** 메시 생성기는 영역의 이름을 정할 때 바디마다 안쪽 점 하나를 모든 사면체와 비교했습니다. 이제 상자 안에 그 점이 있는 사면체와만 비교합니다. 부품 400개가 놓인 기판(사면체 39만 6천 개)에서 이 단계가 35초에서 1.3초로, 부피 메시 전체가 107초에서 81초로 줄었습니다. 메시는 비트까지 같습니다.
