# Changed

## English

- CI: **pull requests run the fast tests only.** The source parts of `Validate packages` leave out, on pull requests, the 293 tests that took 30 seconds or longer on average in three main runs (`tools/shards/slow_tests.json`, about 70% of the suite's time), and the installed-package jobs (`installed-tests`, `installed-platforms`) no longer run there; the source parts are thirty-six there instead of eighteen. Main pushes and manual dispatch run everything as before, no test, threshold or mesh changes, and the required check is still `tests`. New tests and every test of a test file the pull request changes always run. [What CI runs](docs/development.md#what-ci-runs).

## 한국어

- CI: **pull request에서는 빠른 시험만 돌립니다.** `Validate packages`의 소스 부분은 pull request에서 main 실행 세 번의 평균이 30초 이상인 시험 293개(`tools/shards/slow_tests.json`, 전체 시험 시간의 약 70%)를 빼고, 설치 패키지 job(`installed-tests`, `installed-platforms`)도 거기서는 돌지 않습니다. 소스 부분은 거기서 열여덟이 아니라 서른여섯입니다. main push와 수동 실행은 전과 같이 모두 돌립니다. 시험, 문턱, 메시는 바뀌지 않았고 필수 검사는 그대로 `tests`입니다. 새 시험과 pull request가 바꾼 시험 파일의 시험은 언제나 돕니다. [CI가 돌리는 것](development.md#ci가-돌리는-것).
