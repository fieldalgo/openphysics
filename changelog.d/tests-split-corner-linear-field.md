# Changed

## English

- Tests: **the linear corner-field checks of geometry 1 have their own file.** `tests/galerkin/test_laplace_corner_linear_field.py` took 23.3 minutes on a CI runner, more than a sixteenth of the suite, and a test part cannot run less than its largest file. The recorded-value and reflection checks of the unequal-pair geometry, which share its two cached 64-panel solves and no solve with the rest of the module, moved unchanged to `tests/galerkin/test_laplace_corner_linear_field_unequal_pair.py`. No test, assertion, tolerance or recorded value changes. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- 시험: **형상 1의 선형 corner-field 검사가 자기 파일을 가집니다.** `tests/galerkin/test_laplace_corner_linear_field.py`는 CI 러너에서 시험 전체의 16분의 1보다 긴 23.3분이 걸렸고, 시험 부분은 가장 큰 파일보다 짧게 끝날 수 없습니다. unequal-pair 형상의 기록값 검사와 반사 검사는 그 형상의 캐시된 64-panel 풀이 두 개를 함께 쓰고 모듈의 나머지와는 풀이를 함께 쓰지 않으므로, 그대로 `tests/galerkin/test_laplace_corner_linear_field_unequal_pair.py`로 옮겼습니다. 바뀐 시험, 단언, 허용 오차, 기록값은 없습니다. [개발 안내](development.md#ci가-돌리는-것).
