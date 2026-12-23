# Changed

## English

- CI: **a pull request that changes `test_stokes3d.py` no longer waits for one part to run all of it**; its slow cases go to several parts, and only the two that share a solve stay together. `split_files.json` can now name single cases of a test. [What CI runs](docs/development.md#what-ci-runs).

## 한국어

- CI: **`test_stokes3d.py`를 바꾼 pull request가 한 부분이 그 파일을 다 돌릴 때까지 기다리지 않습니다.** 느린 사례를 여러 부분에 나누고, 풀이를 함께 쓰는 둘만 묶습니다. `split_files.json`에 시험의 사례 하나씩을 적을 수 있습니다. [CI가 돌리는 것](development.md#ci가-돌리는-것).
