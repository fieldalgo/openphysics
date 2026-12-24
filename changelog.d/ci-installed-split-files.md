# Changed

## English

- CI: **the installed parts split large test files by test, as the source parts do.** The longest file took 29 minutes where a part has 24, so the whole run waited for it. Every test still runs once, and a part fails unless exactly its own tests of a split file gave results. [What CI runs](docs/development.md#what-ci-runs).

## 한국어

- CI: **설치 부분도 소스 부분처럼 큰 시험 파일을 시험별로 나눕니다.** 부분마다 24분인데 가장 긴 파일이 29분이어서 실행 전체가 그 파일을 기다렸습니다. 모든 시험은 전처럼 한 번씩 돌고, 나눈 파일에서 자기 몫의 시험만 정확히 결과를 내지 않으면 그 부분이 실패합니다. [CI가 돌리는 것](development.md#ci가-돌리는-것).
