# Changed

## English

- CI: **`main` runs two pytest processes per part too**. Files that need much memory never run beside each other, as on pull requests. The tests and their limits are the same. [What CI runs](docs/development.md#what-ci-runs).

## 한국어

- CI: **`main`도 부분마다 pytest 프로세스 둘을 함께 돌립니다.** 메모리를 많이 쓰는 파일은 pull request에서처럼 서로 나란히 돌지 않습니다. 시험과 그 한도는 같습니다. [CI가 돌리는 것](development.md#ci가-돌리는-것).
