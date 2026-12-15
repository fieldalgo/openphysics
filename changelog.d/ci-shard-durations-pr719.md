# Changed

## English

- CI: **the shard table lists the test files that PR #719 adds or changes and the other files it lacked.** `tools/shards/durations.json` did not list `tests/simcase/test_em_tm0_axisymmetric_document.py`, so the shard assignment counted it as the median (3 s); in PR #719's run it took 1,248.6 s and its source part took 79.8 minutes. The table now takes, from that run (49319240089), every test file it measured that the table did not list and the files PR #719 changes, each at its longest of the table, the source parts and the installed parts (849 → 932 files, 743.8 → 815.2 minutes). Replaying that run's per-file times, the eighteen source parts would take 19.5 to 78.7 minutes with the old table and 30.3 to 59.9 with the new one. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **조각 시간표가 PR #719가 더하거나 바꾼 시험 파일과 표에 없던 다른 파일을 싣습니다.** `tools/shards/durations.json`에 `tests/simcase/test_em_tm0_axisymmetric_document.py`가 없어 조각 배정이 그 파일을 중앙값(3초)으로 셌고, PR #719의 run에서 그 파일은 1,248.6초, 그 소스 부분은 79.8분 걸렸습니다. 이제 표는 그 run(49319240089)이 잰 시험 파일 중 표에 없던 것 모두와 PR #719가 바꾼 파일을 표·소스 부분·설치 부분 중 가장 긴 시간으로 싣습니다(849 → 932개, 743.8 → 815.2분). 그 run의 파일별 시간으로 다시 계산하면 열여덟 소스 부분은 옛 표로 19.5분에서 78.7분, 새 표로 30.3분에서 59.9분입니다. [개발 안내](development.md#ci가-돌리는-것).
