# Changed

## English

- CI: **the source-test table lists the curved, footprint, ring and surface-estimate files.** Eighteen test files were missing from `tools/shards/durations.json` and counted as the median; a source part took 26.6 minutes on main (`tests/simcase/test_geometry_curved3d_region_points.py`, 282.1 s). The table now keeps each file's slowest time over five main runs and two pull request runs: 604 files, 390.4 minutes, 24.4 minutes per part by the table. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **소스 시험 표가 곡면, footprint, 고리, 표면 추정 파일을 적습니다.** 시험 파일 18개가 `tools/shards/durations.json`에 없어 중앙값으로 계산되었고, main에서 한 소스 부분이 26.6분 걸렸습니다(`tests/simcase/test_geometry_curved3d_region_points.py`, 282.1초). 이제 표는 main 실행 다섯 번과 pull request 실행 두 번에서 파일마다 가장 느린 시간을 남깁니다. 파일 604개, 390.4분, 표 기준 부분마다 24.4분입니다. [개발 안내](development.md#ci가-돌리는-것).
