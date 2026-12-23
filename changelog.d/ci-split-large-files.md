# Changed

## English

- CI: **a large test file no longer runs in one part.** The slow tests of a file that takes more than five minutes are assigned to the parts one by one, so a pull request that changes such a file waits less for it; every test still runs once. Files whose tests share a solve stay whole, and the log names those nobody has reviewed. [What CI runs](docs/development.md#what-ci-runs).

## 한국어

- CI: **큰 시험 파일을 한 부분에서 다 돌리지 않습니다.** 5분이 넘는 파일의 느린 시험을 부분들에 하나씩 배정하므로, 그런 파일을 바꾼 pull request가 덜 기다립니다. 모든 시험은 전처럼 한 번씩 돕니다. 풀이를 함께 쓰는 파일은 통째로 두고, 아무도 살펴보지 않은 파일은 로그에 이름이 나옵니다. [CI가 돌리는 것](development.md#ci가-돌리는-것).
