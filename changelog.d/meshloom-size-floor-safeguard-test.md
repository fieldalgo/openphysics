# Added

## English

- Tests: **the size floor is tested on its own, behind the protecting balls.** `test_the_size_floor_stops_the_corner_cascade_without_the_protecting_balls` meshes the 0.574° corner defect case with meshloom's protecting balls at sharp apexes turned off. The cascade then runs down to the size floor (41 splits stopped), and the input still meshes valid with the input's smallest dihedral angle. The balls are turned off through `protect_apexes`, a keyword of the compiled kernel's `mesh_plc` (default on); meshloom's public functions never pass it. [meshloom overview](docs/packages/meshloom/overview.md).

## 한국어

- 시험: **크기 하한을 보호 공과 따로 시험합니다.** `test_the_size_floor_stops_the_corner_cascade_without_the_protecting_balls`는 0.574° corner 결함 경우를 meshloom의 날카로운 꼭짓점 보호 공을 끈 채 메시합니다. 그러면 폭주가 크기 하한까지 가고(분할 41개 멈춤), 입력은 여전히 유효한 메시가 되며 최소 이면각은 입력 각입니다. 보호 공은 컴파일된 커널 `mesh_plc`의 키워드 `protect_apexes`(기본 켜짐)로 끕니다. meshloom의 공개 함수는 이 키워드를 넘기지 않습니다. [meshloom 개요](packages/meshloom/overview.md).
