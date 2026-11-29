# Changed

## English

- CI: **each OS's installed-platforms validation runs as two jobs at once, so it no longer sets the length of a validation run.** On main run 46211872583 (2026-11-29) the single job took 33 (Ubuntu), 43 (macOS) and 44 minutes (Windows), while no source or installed test part took more than 28, and the Studio workspace browser check alone took 18, 27 and 23 minutes of it. `tools/check_platform_install.py --part workspace` now builds, installs and audits the packages and runs only that check, and `--part core` runs everything else; without `--part` the script runs both as before. No check is removed or changed; the artifacts are named `installed-packages-<os>-<part>-<run_id>`. Expected from those timings: about 31 minutes for the longest part (macOS workspace) and a validation run about 13 minutes shorter, at the cost of one more build and install per OS (3 to 9 runner minutes each). Not yet measured on CI. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **OS별 설치 플랫폼 검증을 작업 두 개로 동시에 돌려, 더는 검증 실행 전체 길이를 정하지 않습니다.** main 실행 46211872583(2026-11-29)에서 단일 작업이 33분(Ubuntu), 43분(macOS), 44분(Windows) 걸렸고, source·설치 시험 분할은 어느 것도 28분을 넘지 않았으며, 그중 Studio workspace 브라우저 검사만 18, 27, 23분이었습니다. 이제 `tools/check_platform_install.py --part workspace`가 패키지를 빌드·설치·감사하고 그 검사만 돌리며, `--part core`가 나머지를 돌립니다. `--part` 없이 부르면 예전처럼 둘 다 돌립니다. 빠지거나 바뀐 검사는 없고, 아티팩트 이름은 `installed-packages-<os>-<part>-<run_id>`입니다. 그 시간으로 예상하면 가장 긴 부분(macOS workspace)이 약 31분, 검증 실행이 약 13분 짧아지며, 대가는 OS마다 빌드·설치 한 번 더(러너 시간 3–9분)입니다. CI에서는 아직 측정하지 않았습니다. [개발 안내](development.md#ci가-돌리는-것).
