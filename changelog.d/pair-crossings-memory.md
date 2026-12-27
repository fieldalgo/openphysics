# Fixed

## English

- `galerkin`: explicit 3D contact between bodies (`SurfacePair3D`, self-contact) no longer jumps to several GB at every output on a mesh much finer in one place. The check for edges that pass through the other body (`EdgeCrossingWarning`) works out its millions of nearby pairs a part at a time and keeps only those that cross; the closest points at the start and the depths of undeclared overlaps are cut into parts too. Two balls of 73,416, 103,200 and 127,506 tetrahedra peak at 0.48, 0.71 and 0.93 GB instead of 1.65, 3.84 and 6.43 GB, and the measured runs, with a check at each of nine outputs, take 17 to 35 % less time. Results, counts and warnings are the same bits.

## 한국어

- `galerkin`: 물체 사이의 명시적 3D 접촉(`SurfacePair3D`, 자기 접촉)이 한곳만 아주 촘촘한 메시에서 결과 시각마다 메모리를 몇 GB씩 쓰지 않습니다. 다른 물체를 꿰뚫는 모서리를 찾는 검사(`EdgeCrossingWarning`)가 가까운 쌍 수백만 개를 나누어 계산하고 꿰뚫는 것만 남깁니다. 시작할 때의 가장 가까운 점과, 선언하지 않은 겹침의 깊이도 나누어 계산합니다. 사면체 73,416, 103,200, 127,506개인 두 공에서 최대 메모리가 1.65, 3.84, 6.43 GB에서 0.48, 0.71, 0.93 GB로 줄었고, 결과 시각 아홉 번마다 검사하는 측정 실행의 시간은 17–35 % 줄었습니다. 답과 센 수, 경고는 비트까지 같습니다.
