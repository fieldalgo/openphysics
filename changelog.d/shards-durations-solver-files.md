# Changed

## English

- CI: **the source-test table lists the 3D solver series' files.** Thirteen test files of the iterative-solve and factorization changes were missing from `tools/shards/durations.json` and counted as the median (about 3 s); `tests/galerkin/test_transient_heat3d_factorizations.py` ran 485.6 s and its part took 30.7 minutes on main, over the 25-minute bound. The table now keeps each file's slowest time over four main runs and one pull request run that contain those files: 586 files, 357.4 minutes, 22.4 minutes per part by the table. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **소스 시험 표가 3D 풀이 계열의 파일을 적습니다.** 반복 풀이와 분해 변경의 시험 파일 13개가 `tools/shards/durations.json`에 없어 중앙값(약 3초)으로 계산되었고, `tests/galerkin/test_transient_heat3d_factorizations.py`가 485.6초 걸려 그 부분이 main에서 25분 한도를 넘는 30.7분이 걸렸습니다. 이제 표는 그 파일들이 들어 있는 main 실행 네 번과 pull request 실행 한 번에서 파일마다 가장 느린 시간을 남깁니다. 파일 586개, 357.4분, 표 기준 부분마다 22.4분입니다. [개발 안내](development.md#ci가-돌리는-것).
