# Added

## English

- CI: **a test below the limit can be kept off pull requests with a reason**, `listed_below_the_limit` in `slow_tests.json`, and rebuilding the list keeps it. A source part's second process writes its log into the part's artifact, so a cancelled job leaves it. [What CI runs](docs/development.md#what-ci-runs).

## 한국어

- CI: **기준보다 짧은 시험도 까닭을 적어 pull request에서 뺄 수 있습니다.** `slow_tests.json`의 `listed_below_the_limit`이며, 목록을 다시 만들어도 남습니다. 소스 부분의 둘째 프로세스는 로그를 그 부분의 artifact에 남기므로, 취소된 job에서도 볼 수 있습니다. [CI가 돌리는 것](development.md#ci가-돌리는-것).
