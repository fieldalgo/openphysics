# Changed

## English

- CI: **the source-test table covers every file of the engine batch.** `tools/shards/durations.json` now keeps each file's slowest time over seven complete main runs of 2026-12-01/02 (Validate packages 46693095386, 46757876247, 46766697406, 46798663616, 46813007938, 46846945009 and 46870154103) and the pull request runs 46794676582, 46809218939, 46840921990 and 46864951092 for the files the last four main runs first contain or change: 611 files, 391.2 minutes, 24.5 minutes per sixteenth by the table. `tests/galerkin/test_transient_heat3d_factorizations.py` is taken only from the two runs after its fixture stopped collecting garbage after every factorization: 29.1 s, against 1464.8 s in the two runs before. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **소스 시험 표가 엔진 묶음의 모든 파일을 담습니다.** `tools/shards/durations.json`은 이제 2026-12-01/02의 main 완전 실행 일곱 번(Validate packages 46693095386, 46757876247, 46766697406, 46798663616, 46813007938, 46846945009, 46870154103)과, 마지막 네 main 실행에 처음 들어오거나 바뀐 파일을 위한 pull request 실행 46794676582, 46809218939, 46840921990, 46864951092에서 파일마다 가장 느린 시간을 남깁니다. 파일 611개, 391.2분, 표 기준 16분의 1마다 24.5분입니다. `tests/galerkin/test_transient_heat3d_factorizations.py`는 픽스처가 분해마다 쓰레기 수집을 하지 않게 된 뒤의 두 실행에서만 가져옵니다. 29.1초로, 그 전 두 실행의 1464.8초와 대비됩니다. [개발 안내](development.md#ci가-돌리는-것).
