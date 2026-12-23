# Changed

## English

- CI: **full validation of `main` runs back to back on its newest commit.** A push still never cancels the run in progress, but it replaces the one waiting, so validation no longer falls behind when `main` moves often; a failure may come from any commit since the last complete run. [What CI runs](docs/development.md#what-ci-runs).

## 한국어

- CI: **`main`의 전체 검증이 가장 새 커밋으로 이어서 돕니다.** push는 전처럼 돌고 있는 실행을 취소하지 않지만 기다리던 실행은 대체하므로, `main`이 자주 움직여도 검증이 밀리지 않습니다. 실패의 원인은 마지막 완전한 실행 뒤의 어느 커밋일 수도 있습니다. [CI가 돌리는 것](development.md#ci가-돌리는-것).
