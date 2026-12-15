# Changed

## English

- CI: **the spatial-order test of 2D transient Navier–Stokes runs on main only.** It takes about an hour on one core (almost all of it at `n = 64` with 181 steps), which no pull request test part can hold, so it is defined only with `OPENPHYSICS_NAVIER_STOKES_ORDER_GATES=1` and the new main-only job `galerkin-order-gates` runs it on every main push and on manual dispatch, inside the required `tests` check (150-minute limit). The test and its criteria are unchanged; pull requests run the file's other tests. [Development guide](docs/development.md).

## 한국어

- CI: **2D 과도 Navier–Stokes의 공간 차수 시험은 main에서만 돕니다.** 한 코어에서 약 한 시간 걸려(거의 전부가 181단계인 `n = 64`) pull request 시험 부분에 들어가지 않으므로, `OPENPHYSICS_NAVIER_STOKES_ORDER_GATES=1`일 때만 정의하고 새 main 전용 job `galerkin-order-gates`가 main push마다와 수동 dispatch에서 필수 검사 `tests` 안에서 실행합니다(한도 150분). 시험과 기준은 그대로이며, pull request는 파일의 다른 시험을 돌립니다. [개발 안내](development.md).
