# Changed

## English

- Tests: **the corner defect case now asserts that its cascade ends above the size floor.** `test_a_cascade_at_a_small_corner_stops_at_the_size_floor` becomes `test_a_cascade_at_a_small_corner_ends_above_the_size_floor`. It asserted `floor_skips >= 1` and now asserts `floor_skips == 0`; meshloom's protecting balls at sharp apexes end the cascade before the floor (41 splits stopped there before). The other assertions are unchanged: a valid mesh, and a smallest dihedral angle equal to the input's 0.574°. [meshloom overview](docs/packages/meshloom/overview.md).

## 한국어

- 시험: **corner 결함 경우가 폭주가 크기 하한 위에서 끝난다고 단언합니다.** `test_a_cascade_at_a_small_corner_stops_at_the_size_floor`의 이름이 `test_a_cascade_at_a_small_corner_ends_above_the_size_floor`로 바뀝니다. `floor_skips >= 1`을 단언하던 것을 이제 `floor_skips == 0`으로 단언합니다. meshloom의 날카로운 꼭짓점 보호 공이 하한 전에 폭주를 끝냅니다(전에는 하한에서 분할 41개를 멈췄습니다). 다른 단언은 그대로입니다: 유효한 메시, 그리고 입력의 0.574°와 같은 최소 이면각. [meshloom 개요](packages/meshloom/overview.md).
