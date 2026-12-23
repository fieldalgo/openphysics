# Changed

## English

- CI: **only the tests that run the CAD worker wait for its build.** They have their own jobs, `linux-py312-cad-tests`; the other source test parts start at once instead of waiting up to 15 minutes when the worker has to be built. A stand-in makes a part without the worker fail, not skip, when one of its tests calls it. [What CI runs](docs/development.md#what-ci-runs).

## 한국어

- CI: **CAD 작업기를 돌리는 시험만 그 빌드를 기다립니다.** 그 시험은 `linux-py312-cad-tests` job에서 따로 돌고, 나머지 소스 시험은 작업기를 빌드해야 할 때도 최대 15분을 기다리지 않고 바로 시작합니다. 작업기가 없는 부분의 시험이 작업기를 부르면 건너뛰지 않고 실패하도록 대역을 둡니다. [CI가 돌리는 것](development.md#ci가-돌리는-것).
