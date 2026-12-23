# Added

## English

- CI: **a new test that would repeat a slow shared solve on every pull request is found within minutes.** Tests that share a fixture or a cache with a test pull requests leave out are recorded with their times, a missing one fails the repository's rules, and `python tools/shards/refresh_from_runs.py` records or lists it. [What CI runs](docs/development.md#what-ci-runs).

## 한국어

- CI: **함께 쓰는 느린 풀이를 pull request마다 되풀이할 새 시험을 몇 분 안에 찾습니다.** pull request가 빼는 시험과 fixture나 캐시를 함께 쓰는 시험을 시간과 함께 기록하고, 빠진 것이 있으면 저장소 규칙 검사가 실패합니다. `python tools/shards/refresh_from_runs.py`가 그 시험을 기록하거나 목록에 넣습니다. [CI가 돌리는 것](development.md#ci가-돌리는-것).
