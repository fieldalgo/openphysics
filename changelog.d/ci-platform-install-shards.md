# Changed

## English

- CI: **each platform's installed-package check runs as two jobs at the same time.** On Ubuntu, macOS and Windows, one job runs the installed Studio workspace browser check and the other every other check (the installed consumers, save/I-O robustness, target protection and the multiphysics, multiphysics session and project browser checks); both first build, install and audit the same wheels. In main run 46216361047 the single Windows job took 47.9 minutes, 26.0 of them in the workspace check, against the 60-minute limit. `tools/check_platform_install.py --shard workspace|consumers|all` selects the checks; the default `all` runs every check in one process as before. A test checks that the two shards together run every check once with unchanged commands. No check, tolerance or time limit changes. Artifacts are now named `installed-packages-<os>-<shard>-<run_id>`. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **플랫폼마다 설치 패키지 검사를 job 두 개로 동시에 돌립니다.** Ubuntu, macOS, Windows에서 한 job은 설치된 Studio 작업 공간 브라우저 점검을, 다른 job은 나머지 검사 모두(설치 소비자, 저장/I-O 견고성, 대상 보호, 다중물리·다중물리 세션·프로젝트 브라우저 점검)를 돌리며, 둘 다 먼저 같은 wheel을 빌드·설치·감사합니다. main run 46216361047에서 Windows job 하나가 60분 한도에 대해 47.9분이 걸렸고 그중 26.0분이 작업 공간 점검이었습니다. `tools/check_platform_install.py --shard workspace|consumers|all`이 검사를 고르며, 기본값 `all`은 예전처럼 모든 검사를 한 프로세스에서 돌립니다. 두 shard가 합쳐 모든 검사를 바뀌지 않은 명령으로 한 번씩 돌리는지 시험이 확인합니다. 검사, 허용 오차, 시간 한도는 바뀌지 않습니다. 산출물 이름은 이제 `installed-packages-<os>-<shard>-<run_id>`입니다. [개발 안내](development.md#ci가-돌리는-것).
