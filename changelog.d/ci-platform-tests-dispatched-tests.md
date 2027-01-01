# Changed

## English

- CI: **a manual dispatch of the macOS and Windows report run can name the tests to run.** Its `tests` input (pytest arguments) runs only those, in one job per platform, so a fix of a platform failure can be checked without the whole non-slow suite. The weekly run is unchanged. [Development](docs/development.md).

## 한국어

- CI: **macOS·Windows 보고 실행의 수동 실행이 돌릴 시험을 정할 수 있습니다.** `tests` 입력(pytest 인자)을 주면 플랫폼마다 job 하나에서 그 시험만 돌아서, 플랫폼 실패의 고침을 non-slow 전체 없이 확인할 수 있습니다. 주간 실행은 그대로입니다. [개발](development.md).
