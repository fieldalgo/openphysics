# Changed

## English

- CI: **slow tests that came with recent features no longer run on every pull request**, 14 of them, 31 minutes together; `main` runs them. The check of result names and units over every example runs each example in its own test, so it stays on pull requests, and the examples themselves run in several parts. [What CI runs](docs/development.md#what-ci-runs).

## 한국어

- CI: **최근 기능과 함께 들어온 느린 시험이 이제 모든 pull request에서 돌지 않습니다.** 14개, 합쳐서 31분이며 `main`에서 돕니다. 모든 예제의 결과 이름과 단위를 보는 시험은 예제마다 자기 시험에서 풀게 해, pull request에서 계속 돌고, 예제 실행 시험은 여러 부분으로 나뉩니다. [CI가 돌리는 것](development.md#ci가-돌리는-것).
