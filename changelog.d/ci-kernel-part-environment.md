# Fixed

## English

- CI: **the tests nearest to a change run with the Haswell kernel in the environment of the source parts**. Without jax and torch they were skipped there, and one failed. [What CI runs](docs/development.md#what-ci-runs).
- CI: These tests stop after seven minutes: on two pull requests with many new test files they took 9.6 and 11.1 minutes instead of four, and the job 13.8 of its 15. The source parts run every one of them. [What CI runs](docs/development.md#what-ci-runs).

## 한국어

- CI: **변경과 가까운 시험을 Haswell 커널로 돌릴 때도 소스 부분과 같은 환경을 씁니다.** jax와 torch가 없어 그 시험들을 건너뛰었고 하나는 실패했습니다. [CI가 돌리는 것](development.md#ci가-돌리는-것).
- CI: 이 시험들은 7분이 지나면 멈춥니다. 새 시험 파일이 많은 PR 두 곳에서 4분 대신 9.6분과 11.1분이 걸려 작업이 한도 15분 중 13.8분을 썼습니다. 소스 조각들은 이 시험을 모두 돌립니다. [CI가 돌리는 것](development.md#ci가-돌리는-것).
