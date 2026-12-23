# Changed

## English

- CI: **a package server's errors no longer fail a run at once.** pip repeats a failed download for about four minutes instead of eight seconds in all jobs of a validation run (`PIP_RETRIES`); versions stay pinned, and a package that cannot be fetched in the end still fails its job. [What CI runs](docs/development.md#what-ci-runs).

## 한국어

- CI: **패키지 서버의 오류로 실행이 바로 실패하지 않습니다.** 검증 실행의 모든 job에서 pip가 실패한 내려받기를 8초가 아니라 약 4분 동안 다시 시도합니다(`PIP_RETRIES`). 버전 고정은 그대로이고, 끝내 받지 못하면 그 job은 전처럼 실패합니다. [CI가 돌리는 것](development.md#ci가-돌리는-것).
