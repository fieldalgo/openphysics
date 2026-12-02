# Changed

## English

- CI: **the source-test table covers every file of the engine batch.** `tools/shards/durations.json` now keeps each file's slowest time over six complete main runs of 2026-12-01/02 (Validate packages 46693095386, 46757876247, 46766697406, 46798663616, 46813007938 and 46846945009) and the pull request runs 46794676582, 46809218939 and 46840921990 for the files the last three main runs first contain: 611 files, 413.2 minutes, 25.8 minutes per sixteenth by the table, over the 25-minute aim. `tests/galerkin/test_transient_heat3d_factorizations.py` took 1464.8 s in the last two source runs, about twice its earlier 727.7 s; the cause is not determined. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **소스 시험 표가 엔진 묶음의 모든 파일을 담습니다.** `tools/shards/durations.json`은 이제 2026-12-01/02의 main 완전 실행 여섯 번(Validate packages 46693095386, 46757876247, 46766697406, 46798663616, 46813007938, 46846945009)과, 마지막 세 main 실행에 처음 들어온 파일을 위한 pull request 실행 46794676582, 46809218939, 46840921990에서 파일마다 가장 느린 시간을 남깁니다. 파일 611개, 413.2분, 표 기준 16분의 1마다 25.8분으로 목표인 25분을 넘습니다. `tests/galerkin/test_transient_heat3d_factorizations.py`는 마지막 두 소스 실행에서 1464.8초로 이전 727.7초의 약 두 배였으며, 원인은 밝혀지지 않았습니다. [개발 안내](development.md#ci가-돌리는-것).
