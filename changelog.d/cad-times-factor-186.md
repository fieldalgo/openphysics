# Changed

## English

- Tests: **the kept-structure-time checks follow the factor 1.86, and compare with the recorded times at the same factor.** `test_studio_cad_kept_time.py` and the coupled-run table of `test_studio_cad_estimate_registered.py` held times computed with `ESTIMATE_FACTOR` 1.85. At 1.86 (maintainer decision 2026-12-19) the estimate route's times rise by up to 0.54 %:
  - six literals in the kept-time checks: 29.9 → 30.0, 47.8 → 48.1, 367.0 → 369.0, 1330.4 → 1337.6, 2920.3 → 2936.1 and 29.3 → 29.5 s, with version 14's comparison values 7.9 / 49.7 → 8.0 / 50.0 and 29.1 / 225.6 → 29.2 / 226.8 s;
  - 11 of the 12 coupled runs' after times.

  The table's before times were recorded at 1.85 and are kept. The check that the kept structure time never raises a run's time now compares after with before scaled to the current factor (`RECORDED_FACTOR` 1.85 and `cad_limits.ESTIMATE_FACTOR`), rounded up to the tenth as the route rounds, because "it does not raise the time" holds only at one factor. Four runs keep version 14's time and were equal before; they would otherwise read as raised by 0.4 to 0.6 %. Changed after the factor, for that reason only.

## 한국어

- 시험: **구조 시간 유지 검사가 배율 1.86을 따르고, 기록된 시간과 같은 배율에서 비교합니다.** `test_studio_cad_kept_time.py`와 `test_studio_cad_estimate_registered.py`의 결합 실행 표는 `ESTIMATE_FACTOR` 1.85로 계산한 시간을 담고 있었습니다. 1.86에서(유지 관리자 결정 2026-12-19) 추정 경로의 시간이 많아야 0.54 % 오릅니다:
  - 구조 시간 유지 검사의 리터럴 여섯: 29.9 → 30.0, 47.8 → 48.1, 367.0 → 369.0, 1330.4 → 1337.6, 2920.3 → 2936.1, 29.3 → 29.5 s. 버전 14 비교값은 7.9 / 49.7 → 8.0 / 50.0, 29.1 / 225.6 → 29.2 / 226.8 s;
  - 결합 실행 12개 중 11개의 after 시간.

  표의 before 시간은 1.85에서 기록한 것이라 그대로 둡니다. 구조 시간 유지가 실행 시간을 올리지 않는다는 검사는 이제 after를, 현재 배율로 환산한 before(`RECORDED_FACTOR` 1.85와 `cad_limits.ESTIMATE_FACTOR`, 경로처럼 십분의 일로 올림)와 비교합니다. "시간을 올리지 않는다"는 같은 배율에서만 성립하기 때문입니다. 버전 14의 시간을 유지하는 네 실행은 전에는 같았는데, 그렇지 않으면 0.4–0.6 % 오른 것으로 읽힙니다. 배율이 바뀐 뒤, 그 이유만으로 바꾼 기대값입니다.
