# Removed

## English

- `simcase` tests: **the fuzz seed 4 reproducer file** (`tests/simcase/meshloom_reproducers/fuzz_seed4.json`). No test read it, and the same mesher input is meshloom's own `seed4` case in `tests/meshloom/test_geometry_defects.py`, which meshes since meshloom's fix for a facet point within rounding of a vertex.

## 한국어

- `simcase` 시험: **퍼즈 시드 4 재현 파일**(`tests/simcase/meshloom_reproducers/fuzz_seed4.json`). 이를 읽는 시험이 없었고, 같은 메셔 입력이 `tests/meshloom/test_geometry_defects.py`의 meshloom 자체 `seed4` 사례이며, 꼭짓점에서 반올림 범위 안의 facet 점에 대한 meshloom 수정 이후 메시됩니다.
