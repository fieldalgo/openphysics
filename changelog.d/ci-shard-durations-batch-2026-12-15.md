# Changed

## English

- CI: **the shard table lists the ten test files of this batch that it lacked, from local one-thread times** (942 files, 832.7 minutes), so the shard assignment no longer counts `tests/galerkin/test_magnetostatics3d_derivatives.py` (720 s, about 12 minutes with JAX and PyTorch) or the transient Navier–Stokes solver tests (281.3 s) as the median, 3 s. Two files that skipped locally (one needs JAX and PyTorch, one the built meshloom kernel) stay at the median until a CI run measures them. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **조각 시간표가 이 배치의 시험 파일 중 없던 열 개를 로컬 한 스레드 시간으로 싣습니다**(942개, 832.7분). 이제 조각 배정이 `tests/galerkin/test_magnetostatics3d_derivatives.py`(720초, JAX와 PyTorch가 있으면 약 12분)나 과도 Navier–Stokes 풀이 시험(281.3초)을 중앙값 3초로 세지 않습니다. 로컬에서 건너뛴 두 파일(하나는 JAX와 PyTorch, 하나는 빌드된 meshloom 커널이 필요)은 CI run이 잴 때까지 중앙값으로 둡니다. [개발 안내](development.md#ci가-돌리는-것).
