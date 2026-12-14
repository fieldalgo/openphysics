# Changed

## English

- CI: **the test-part table lists the test files of PR #715's batch.** `tools/shards/durations.json` had none of the 45 test files the batch adds, so each counted as the median however long it ran (for example `tests/galerkin/test_eddy_current_axisymmetric_solver.py` 1339.5 s, `test_buckling3d_plates_hard.py` 681.6 s); that run's eighteen source and installed parts took 21.7 to 61.3 minutes. The 58 files the batch adds or changes now carry their longest time of the table and of the source and installed parts of Validate packages run 49256841755 (on 4debaf282); the other files keep theirs (849 files, 743.8 minutes, 41.3 per part by the table). [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **시험 분할 표에 PR #715 배치의 시험 파일이 들어갑니다.** `tools/shards/durations.json`에 배치가 더한 시험 파일 45개가 하나도 없어 얼마나 오래 걸리든 중앙값으로 셌습니다(예: `tests/galerkin/test_eddy_current_axisymmetric_solver.py` 1339.5 s, `test_buckling3d_plates_hard.py` 681.6 s). 그 run의 소스·설치 부분 열여덟 개씩은 21.7분에서 61.3분 걸렸습니다. 배치가 더하거나 바꾼 파일 58개는 이제 표와 Validate packages run 49256841755(4debaf282)의 소스·설치 부분 중 가장 긴 시간을 갖고, 다른 파일은 그대로입니다(파일 849개, 743.8분, 표 기준 부분마다 41.3분). [개발 안내](development.md#ci가-돌리는-것).
