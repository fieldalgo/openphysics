# Fixed

## English

- CI: **test files that need much memory no longer run beside each other on a pull request** that changes several of them. `tools/shards/memory_files.json` lists them with the peak measured; the largest run alone on their runner. [What CI runs](docs/development.md#what-ci-runs).

## 한국어

- CI: **메모리를 많이 쓰는 시험 파일은 여러 개를 함께 바꾼 pull request에서도 나란히 돌지 않습니다.** `tools/shards/memory_files.json`에 그 파일과 잰 최댓값이 있고, 가장 큰 것은 러너에서 혼자 돕니다. [CI가 돌리는 것](development.md#ci가-돌리는-것).
