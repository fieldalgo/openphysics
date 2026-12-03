# Fixed

## English

- CI: **the Gmsh system-library step is bounded.** In `validate.yml` and `latest-deps.yml` the step `Install Gmsh system libraries` now has a 5-minute limit, and both `apt-get update` and `apt-get install` retry three times with a 30-second HTTP and HTTPS timeout. On 2026-12-03 an `apt-get update` hung without output in two test parts until the 60-minute job limit cancelled them before any test ran; the step took 7 to 25 s in 76 green jobs. Job limits, test selection and parts are unchanged. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **Gmsh 시스템 라이브러리 단계에 한도가 생겼습니다.** `validate.yml`과 `latest-deps.yml`의 `Install Gmsh system libraries` 단계는 이제 5분 제한이 있고, `apt-get update`와 `apt-get install` 모두 HTTP·HTTPS 30초 시간 제한으로 세 번까지 다시 시도합니다. 2026-12-03에 `apt-get update`가 시험 부분 두 개에서 출력 없이 멈춰, 시험이 하나도 돌기 전에 60분 job 제한으로 취소되었습니다. 이 단계는 녹색 job 76개에서 7~25초 걸렸습니다. job 제한, 시험 선택, 부분은 그대로입니다. [개발 안내](development.md#ci가-돌리는-것).
