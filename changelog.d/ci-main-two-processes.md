# Changed

## English

- CI: **`main` runs two pytest processes per part too**, and files that need much memory never run beside each other, on `main` or on pull requests. `tools/shards/memory_files.json` lists them with the peak measured; the largest run alone. The tests and their limits are the same. [What CI runs](docs/development.md#what-ci-runs).

## 한국어

- CI: **`main`도 부분마다 pytest 프로세스 둘을 함께 돌립니다.** 메모리를 많이 쓰는 파일은 `main`에서도 pull request에서도 서로 나란히 돌지 않습니다. `tools/shards/memory_files.json`에 그 파일과 잰 최댓값이 있고, 가장 큰 것은 혼자 돕니다. 시험과 그 한도는 같습니다. [CI가 돌리는 것](development.md#ci가-돌리는-것).
