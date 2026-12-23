# Fixed

## English

- CI: **the installed test run has Wavebit.** `tests/simcase/test_geometry_wavebit.py` skips without `wavebit`, which no package declares, and a skip fails the run against installed wheels. `tools/run_installed_tests.py` now installs the pinned distributions that only tests need, and a tool test names any other optional module that run would miss. [What CI runs](docs/development.md#what-ci-runs).

## 한국어

- CI: **설치 시험 환경에 Wavebit이 들어갑니다.** `tests/simcase/test_geometry_wavebit.py`는 `wavebit`이 없으면 건너뛰는데, 이것을 선언한 패키지가 없고, 설치한 wheel로 도는 실행은 건너뛴 시험이 있으면 실패합니다. 이제 `tools/run_installed_tests.py`가 시험에만 필요한 고정 배포판을 설치하고, 그 실행에 빠질 다른 선택 모듈이 있으면 도구 시험이 이름을 알려 줍니다. [CI가 돌리는 것](development.md#ci가-돌리는-것).
