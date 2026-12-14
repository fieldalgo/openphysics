# Fixed

## English

- Tests: acceptance case PK1, which checks the notices of the CAD worker built from the source tree against the pinned SolidCraft checkout, runs in `tools/tests/test_cad_worker_linked_notices.py` instead of the stage 6c runner under `tests/`. The installed-package run copies only `tests/` and fails on any skip, and PK1 needs the source tree and the SolidCraft checkout. The case's expectations are unchanged, and CI's PK1 step runs it at its new place.

## 한국어

- 시험: 소스 트리로 만든 CAD 작업기의 고지를 고정 SolidCraft 체크아웃과 대조하는 수용 사례 PK1이 `tests/`의 6c 실행기 대신 `tools/tests/test_cad_worker_linked_notices.py`에서 돕니다. 설치본 실행은 `tests/`만 복사하고 건너뜀이 하나라도 있으면 실패하는데, PK1에는 소스 트리와 SolidCraft 체크아웃이 필요합니다. 사례 기대값은 그대로이고, CI의 PK1 단계가 새 위치에서 이를 돌립니다.
