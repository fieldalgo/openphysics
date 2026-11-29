# Changed

## English

- Tests: **the explicit linear corner field's unequal-pair tests have their own file, `tests/galerkin/test_laplace_corner_linear_field_pair.py`.** `test_laplace_corner_linear_field.py` was the largest test file (23.4 minutes on the slowest runner seen), and CI assigns files whole, so it was the floor of a test part. Its recorded-values and reflection tests for the unequal pair (geometry 1) share no cached solve with the single rectangle's (geometry 0), so they move without repeating any solve. The test bodies are unchanged; the only edit is each file's parametrize list (`[0]` here, `[1]` there, instead of `range(2)`), an explicit exception to keeping decorators unchanged in these splits. The same 12650 tests are collected; two IDs change file. The shard table divides the old time by the per-test shares of main run 46211872583 (323 and 1079 s), so the floor becomes `test_laplace_corner_harmonic_field.py` (21.7 minutes); with sixteen parts of about 25 minutes by the table, no part changes yet. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- 시험: **명시적 선형 코너 장의 unequal-pair 시험이 자기 파일 `tests/galerkin/test_laplace_corner_linear_field_pair.py`를 갖습니다.** `test_laplace_corner_linear_field.py`는 가장 큰 시험 파일(지금까지 본 가장 느린 러너에서 23.4분)이었고 CI는 파일을 통째로 배정하므로 한 시험 부분의 바닥이었습니다. unequal pair(형상 1)의 기록값·반사 시험은 단일 사각형(형상 0)과 캐시된 풀이를 함께 쓰지 않으므로, 어떤 풀이도 반복하지 않고 옮겨집니다. 시험 본문은 그대로이고, 바뀐 것은 각 파일의 parametrize 목록(`range(2)` 대신 여기 `[0]`, 저기 `[1]`)뿐이며, 이 분할들에서 데코레이터를 그대로 두는 규칙의 명시적 예외입니다. 수집되는 시험은 같은 12650개이고 ID 두 개의 파일만 바뀝니다. 분할 표는 예전 시간을 main 실행 46211872583의 시험별 비율로 나누므로(323 s, 1079 s) 바닥은 `test_laplace_corner_harmonic_field.py`(21.7분)가 됩니다. 표 기준 약 25분짜리 열여섯 부분에서는 아직 어느 부분도 바뀌지 않습니다. [개발 안내](development.md#ci가-돌리는-것).
