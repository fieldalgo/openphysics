# Added

## English

- CI: **the repository's own rules are checked first, in a minute or two**, by the job `repository-rules`; before, a broken layer rule or a private name showed at the end of a source part. `python tools/check_rules.py` runs the same checks locally in about half a minute. [What CI runs](docs/development.md#what-ci-runs).

## 한국어

- CI: **저장소의 규칙을 1~2분 안에 가장 먼저 확인합니다**(`repository-rules` job). 전에는 어긴 계층 규칙이나 비공개 이름이 소스 부분의 끝에서야 드러났습니다. `python tools/check_rules.py`로 같은 검사를 로컬에서 30초쯤에 돌릴 수 있습니다. [CI가 돌리는 것](development.md#ci가-돌리는-것).
