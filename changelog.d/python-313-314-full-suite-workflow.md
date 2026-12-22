# Added

## English

- CI: **a manual workflow for the whole source suite on Python 3.13 and 3.14.** The `Full suite on newer Pythons (manual)` workflow runs every test, slow studies included, on CPython 3.13.18 and 3.14.6. It uses the required job's eighteen parts, one part per standard `ubuntu-24.04` runner, with the same pins. By default it also runs Python 3.12.14 as the control. It runs only on manual dispatch and is not part of the required `tests` check. [Development guide](docs/development.md#full-suite-on-newer-pythons-manual).

## 한국어

- CI: **Python 3.13과 3.14에서 소스 시험 전체를 돌리는 수동 워크플로를 추가했습니다.** `Full suite on newer Pythons (manual)` 워크플로는 slow 연구를 포함한 모든 시험을 CPython 3.13.18과 3.14.6에서 돌립니다. 필수 job과 같은 18개 부분을 표준 `ubuntu-24.04` 러너마다 한 부분씩, 같은 고정 버전으로 돌리고, 기본값으로 Python 3.12.14도 대조군으로 함께 돌립니다. 수동 실행에서만 돌아가며 필수 `tests` 검사에는 들지 않습니다. [개발 안내](development.md#새-python에서-전체-시험수동).
