# Changed

## English

- CI: **the source and installed suites run in twenty-two parts, and the platform tests in ten, balanced by measured times.**
  - `tools/shards/durations.json` was rebuilt from two complete Validate runs (51037771451 on main and 51018727206). Per file it holds the longest of their source and installed sums. Files those runs did not have keep their earlier times.
  - In those runs the eighteen parts balanced by the earlier table took 28.8 to 80.3 minutes. Replayed with the new table, twenty-two parts take at most about 60 minutes, against the 90-minute limit.
  - `platform-tests.yml` balances its non-slow parts by a table of their own, `tools/shards/durations-platform.json`, from Platform tests run 51031508137. It selects that table with the new plugin option `--shard-durations`. Its longest part, 83.5 minutes on Windows in eight parts, is estimated at about 60 minutes in ten.
  - The manual full suite on newer Pythons uses twenty-two parts too.
  - The required check is still `tests`. No test is skipped, selected by name or changed, and no limit changes.
  - Artifacts are now named `-of-22` (platform: `-of-10`).

  [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **소스 시험과 설치 시험을 스물두 부분으로, 플랫폼 시험을 열 부분으로, 실측 시간에 맞춰 나눠 돌립니다.**
  - `tools/shards/durations.json`은 완전한 Validate 실행 두 번(main의 51037771451과 51018727206)에서 다시 만들었습니다. 파일마다 두 실행의 소스·설치 합 가운데 가장 긴 값을 둡니다. 그 실행들에 없던 파일은 이전 시간을 그대로 둡니다.
  - 그 실행들에서 이전 표로 나눈 열여덟 부분은 28.8~80.3분 걸렸습니다. 새 표로 다시 계산하면 스물두 부분은 90분 한도에 대해 길어야 약 60분입니다.
  - `platform-tests.yml`은 slow가 아닌 부분을 자기 표 `tools/shards/durations-platform.json`(Platform tests 실행 51031508137)으로 나눕니다. 그 표는 새 플러그인 선택지 `--shard-durations`로 고릅니다. 여덟 부분에서 Windows 83.5분이던 가장 긴 부분은 열 부분에서 약 60분으로 추정됩니다.
  - 새 Python 수동 전체 시험도 스물두 부분을 씁니다.
  - 필수 검사는 그대로 `tests`입니다. 건너뛰거나 이름으로 고르거나 바꾼 시험은 없고, 한도도 그대로입니다.
  - 아티팩트 이름은 이제 `-of-22`(플랫폼은 `-of-10`)입니다.

  [개발 안내](development.md#ci가-돌리는-것).
