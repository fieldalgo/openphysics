# Changed

## English

- CI: **a change writes its test times to a file of its own**, `tools/shards/added/<topic>.json`, and no longer to the shared tables, where such changes conflicted with each other. `tools/shards/refresh_from_runs.py --piece <topic>` writes it. [What CI runs](docs/development.md#what-ci-runs).

## 한국어

- CI: **변경은 시험 시간을 자기 파일에 씁니다.** 서로 충돌하던 공용 표 대신 `tools/shards/added/<topic>.json`이고, `tools/shards/refresh_from_runs.py --piece <topic>`이 써 줍니다. [CI가 돌리는 것](development.md#ci가-돌리는-것).
