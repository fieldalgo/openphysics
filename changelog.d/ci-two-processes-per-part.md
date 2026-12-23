# Changed

## English

- CI: **pull request checks take about nine minutes instead of thirteen.** Each source part runs two pytest processes at once; the tests, their limits and the number of jobs are the same, and `main` keeps one process per part. [What CI runs](docs/development.md#what-ci-runs).

## 한국어

- CI: **pull request 검사가 13분쯤에서 9분쯤으로 줄었습니다.** 소스 부분마다 pytest 프로세스 둘을 함께 돌립니다. 시험과 그 한도, job 수는 같고, `main`은 부분마다 프로세스 하나를 유지합니다. [CI가 돌리는 것](development.md#ci가-돌리는-것).
