# Changed

## English

- CI: **the source and installed tests run in eighteen parts.** `linux-py312-tests` and `installed-tests` in `validate.yml` now run `--shard K/18` on eighteen runners, with the artifacts `source-tests-<k>-of-18` and `installed-test-results-<k>-of-18`. By the table of 2026-12-02 a sixteenth of the suite was 24.5 minutes against the 25-minute aim, and the longest installed part took 25.4 and 25.6 minutes in the two runs after the factorization fix; an eighteenth is 21.7 minutes, for about 12 more runner-minutes per run. The required `tests` check keeps its name and its needs. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **소스 시험과 설치 시험이 열여덟 부분으로 돕니다.** `validate.yml`의 `linux-py312-tests`와 `installed-tests`가 이제 러너 열여덟 개에서 `--shard K/18`로 돌며, artifact는 `source-tests-<k>-of-18`과 `installed-test-results-<k>-of-18`입니다. 2026-12-02의 표 기준으로 시험 전체의 16분의 1은 목표 25분에 가까운 24.5분이었고, 분해 수정 뒤 두 실행에서 가장 긴 설치 부분이 25.4분과 25.6분 걸렸습니다. 18분의 1은 21.7분이며, 실행마다 러너 시간이 약 12분 늘어납니다. 필수 검사 `tests`의 이름과 needs는 그대로입니다. [개발 안내](development.md#ci가-돌리는-것).
