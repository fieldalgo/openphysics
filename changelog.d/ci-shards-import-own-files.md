# Changed

## English

- CI: **each source test part imports only its own test files.** It used to read all of them, about a minute, before keeping its share; now that takes two seconds, and the parts together still run every test once. [What CI runs](docs/development.md#what-ci-runs).

## 한국어

- CI: **소스 시험의 각 부분이 자기 시험 파일만 읽습니다.** 전에는 모든 파일을 1분쯤 읽은 뒤 자기 몫만 남겼습니다. 이제 2초 걸리고, 부분을 합치면 전처럼 모든 시험을 한 번씩 돕니다. [CI가 돌리는 것](development.md#ci가-돌리는-것).
