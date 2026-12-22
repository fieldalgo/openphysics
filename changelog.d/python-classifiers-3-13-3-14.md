# Changed

## English

- Packaging: **the nine distributions list the Python 3.13 and 3.14 classifiers.** The whole source suite, slow studies included, passed on CPython 3.13.18 and 3.14.6 with a 3.12.14 control in one manual run (29,004 passed, 0 failed, 814 skipped on each version; the skips are the same tests for the same reasons on all three). What was checked is the full test suite on Linux x86_64; 3.13 and 3.14 on macOS and Windows are not tested. `requires-python` stays `>=3.12`, and the required CI still tests 3.12. [Development guide](docs/development.md#full-suite-on-newer-pythons-manual).

## 한국어

- 패키징: **아홉 배포판이 Python 3.13과 3.14 분류자를 적습니다.** slow 연구를 포함한 소스 시험 전체가 수동 실행 한 번에서 CPython 3.13.18과 3.14.6, 그리고 3.12.14 대조로 통과했습니다(버전마다 29,004 통과, 0 실패, 814 건너뜀; 건너뜀은 세 버전에서 같은 시험, 같은 이유). 확인한 것은 Linux x86_64의 시험 전체이며, macOS와 Windows의 3.13과 3.14는 시험하지 않았습니다. `requires-python`은 `>=3.12` 그대로이고 필수 CI는 여전히 3.12를 시험합니다. [개발 안내](development.md#새-python에서-전체-시험수동).
