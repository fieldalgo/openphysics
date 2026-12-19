# Added

## English

- CI: **a weekly report-only run of the non-slow source suite on Python 3.13 and 3.14.** The `Newer Python versions (report only)` workflow installs the same pins as the Linux source parts on CPython 3.13.18 and 3.14.6 and runs the non-slow suite in eight parts per version, once a week and on manual dispatch. A failed run opens or updates one issue and a passing run closes it. It is not part of the required `tests` check. [Development guide](docs/development.md#newer-python-versions-report-only).

## 한국어

- CI: **Python 3.13과 3.14에서 slow가 아닌 소스 시험을 매주 보고용으로 실행합니다.** `Newer Python versions (report only)` 워크플로가 Linux 소스 파트와 같은 고정 버전을 CPython 3.13.18과 3.14.6에 설치하고, 버전마다 여덟 파트로 slow가 아닌 시험을 주 1회와 수동 dispatch 때 실행합니다. 실패한 실행은 이슈 하나를 열거나 갱신하고, 통과한 실행은 그 이슈를 닫습니다. 필수 `tests` 검사에는 들지 않습니다. [개발 안내](development.md#새-python-버전보고-전용).
