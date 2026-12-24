# Changed

## English

- `galerkin`: **explicit dynamics names bodies passing through each other between their nodes by depth.** `EdgeCrossingWarning` counted a crossing only far from all three sides of a face, about 2 % of a triangle's area, so two plates crossing in an X were silent in 10 of 12 placements. It now cuts each unpaired edge by the other body's faces with no margin, pairs the crossings as entry and exit, and counts the edge when a point of its chord lies deeper than a quarter of the faces' reference length below the surface; a contact penetration stays shallow however long its chord. For pairs and for self-contact. 18 of the 24 X-plate runs now warn; the 6 at offset 0, where nodes pair, do not (registered, not met), and the review's correct runs stay silent. Registered, not met as well: two deliberately deep self-contact tests warn, and the check cost 2.7 times the old one on a large pair run as registered (0.8 % of the run; 1.35 times after the review's faster search); on self-contact over a whole skin it takes 30 % of a small run. [Explicit dynamics](docs/packages/galerkin/explicit_dynamics3d.md#use-and-refusals).

## 한국어

- `galerkin`: **양해법 동역학이 절점 사이로 서로를 지나가는 물체를 깊이로 밝힙니다.** `EdgeCrossingWarning`은 면의 세 변 모두에서 먼 교차만, 삼각형 넓이의 약 2 %만 셌으므로, X로 교차하는 두 판은 12 배치 가운데 10에서 조용했습니다. 이제 짝 없는 각 모서리를 상대 물체의 면으로 여유 없이 자르고, 교차를 들어감과 나감으로 짝지어, 현의 한 점이 면의 기준 길이의 4분의 1보다 표면 아래 깊이 있으면 그 모서리를 셉니다. 접촉 침투는 현이 아무리 길어도 얕게 남습니다. 짝과 자기 접촉 모두. X 판 실행 24개 가운데 18개가 이제 경고하고, 절점이 짝을 이루는 오프셋 0의 6개는 경고하지 않으며(등록, 미충족), 검토의 올바른 실행은 조용합니다. 역시 등록, 미충족: 일부러 깊은 자기 접촉 시험 둘이 경고하고, 등록대로 잰 점검 비용이 큰 짝 실행에서 예전 점검의 2.7배(실행의 0.8 %; 검토의 더 빠른 탐색 뒤 1.35배)이고, 바깥 면 전체의 자기 접촉에서는 작은 실행의 30 %입니다. [양해법 동역학](packages/galerkin/explicit_dynamics3d.md#사용과-거부).
