# Added

## English

- CI: **a pull request runs the fast tests nearest to its change with the Haswell BLAS kernel too.** A runner's CPU decides the kernel, and about one test job in four gets Haswell, so a test could pass on the pull request and fail on `main`. [What CI runs](docs/development.md#what-ci-runs).

## 한국어

- CI: **pull request가 바뀐 곳에 가장 가까운 빠른 시험을 Haswell BLAS 커널로도 돌립니다.** 러너의 CPU가 커널을 정하고 시험 job 넷 중 하나쯤이 Haswell을 받으므로, pull request에서 통과한 시험이 `main`에서 실패할 수 있었습니다. [CI가 돌리는 것](development.md#ci가-돌리는-것).
