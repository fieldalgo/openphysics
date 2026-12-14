# Added

## English

- CI: **`tools/preflight_tests.py BASE..HEAD` checks the test files a range adds before a push.** For each added, copied or renamed `test_*.py`: a unique basename, at least one test collected with no `OPENPHYSICS_*` variable, no `skipif` on an environment variable, and no read of package files through `packages/<name>/src`; then a collection of `tests` and `tools/tests` with no error and `tests/galerkin/test_layers.py` and `test_conventions.py`, in about a minute, in a temporary worktree when the range does not end at the clean `HEAD`. On the head of PR #714 it reports the five problems its CI found (six failed checks); on PR #715's head every check passes. It does not replace the installed run or CI. [Development guide](docs/development.md#running-the-checks).

## 한국어

- CI: **`tools/preflight_tests.py BASE..HEAD`가 push 전에 범위가 더한 시험 파일을 검사합니다.** 더하거나 복사하거나 이름을 바꾼 `test_*.py`마다 유일한 basename, `OPENPHYSICS_*` 변수 없이 수집되는 시험 하나 이상, 환경 변수에 기대는 `skipif` 없음, `packages/<이름>/src`를 통한 패키지 파일 읽기 없음을 보고, 이어 `tests`와 `tools/tests`를 오류 없이 수집하고 `tests/galerkin/test_layers.py`와 `test_conventions.py`를 돌립니다. 1분 남짓 걸리며, 범위가 깨끗한 `HEAD`에서 끝나지 않으면 임시 worktree에서 검사합니다. PR #714의 머리에서는 그 CI가 찾은 다섯 문제를 보고하고(실패한 검사 여섯), PR #715의 머리에서는 모든 검사가 통과합니다. 설치 시험이나 CI를 대신하지 않습니다. [개발 안내](development.md#검사-실행).
