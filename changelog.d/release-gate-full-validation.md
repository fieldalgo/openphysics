# Changed

## English

- CI: **the `Release` workflow counts only a full validation run.** Its gate accepted any passed `validate.yml` run on the release commit; it now needs one from a main push or a manual dispatch, since pull request runs leave out the slow tests and the installed-package jobs. [Publishing](docs/development.md#publishing).

## 한국어

- CI: **`Release` 워크플로가 전체 검증 실행만 인정합니다.** 관문은 릴리스 커밋에서 통과한 `validate.yml` 실행이면 무엇이든 받아들였습니다. pull request 실행은 느린 시험과 설치 패키지 job을 빼므로, 이제 main push나 수동 실행의 통과가 필요합니다. [개발 안내](development.md).
