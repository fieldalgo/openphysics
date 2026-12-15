# Changed

## English

- CI: **the shard table lists the three axisymmetric TM0 sweep test files from local one-thread times** (27.3, 46.9 and 79.8 s; 1011 files, 856.7 minutes), so the shard assignment no longer counts the two stored-value checks as the median, 3 s, until a CI run measures them. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **조각 시간표가 축대칭 TM0 스윕 시험 파일 세 개를 로컬 한 스레드 시간으로 싣습니다**(27.3, 46.9, 79.8초; 1011개, 856.7분). CI run이 잴 때까지 조각 배정이 저장값 검사 두 파일을 중앙값 3초로 세지 않습니다. [개발 안내](development.md#ci가-돌리는-것).
