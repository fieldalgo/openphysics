# Changed

## English

- CI: **the source-test parts are balanced by a table of every collected file.** `tools/shards/durations.json` missed 100 of the test files the suite collects, which then counted as the median, and the longest of the sixteen parts ran 25.4 to 26.1 minutes while others ran 5 to 11. The table now keeps each file's slowest time over three complete main runs (Validate packages 46693095386, 46757876247 and 46766697406, source and installed parts), with the tests moved out of `tests/galerkin/test_laplace_corner_linear_field.py` mapped to their new file: 573 files, 332.1 minutes, 20.8 minutes per part by the table. The corner-harmonic files ran about five times faster than in the earlier table with their tests unchanged; the cause is not determined. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **소스 시험 부분이 수집되는 모든 파일의 표로 균형을 잡습니다.** `tools/shards/durations.json`에는 시험이 수집하는 파일 중 100개가 없어 그 파일들은 중앙값으로 계산되었고, 열여섯 부분 중 가장 긴 부분은 25.4~26.1분, 다른 부분은 5~11분 걸렸습니다. 이제 표는 main의 완전한 실행 세 번(Validate packages 46693095386, 46757876247, 46766697406, 소스와 설치 부분)에서 파일마다 가장 느린 시간을 남기며, `tests/galerkin/test_laplace_corner_linear_field.py`에서 옮긴 시험은 새 파일에 대응합니다. 파일 573개, 332.1분, 표 기준 부분마다 20.8분입니다. 코너 조화 파일들은 시험이 그대로인데 이전 표보다 약 다섯 배 빨리 돌았으며, 원인은 밝혀지지 않았습니다. [개발 안내](development.md#ci가-돌리는-것).
