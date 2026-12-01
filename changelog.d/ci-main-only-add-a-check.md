# Changed

## English

- Docs: **how to add a check to a main-only family.** The development guide now lists the steps: which family the check goes in, where its pytest line goes and why it runs outside the checkout, the counts line and the assertion that names the new tests, what the prepare step copies, how to start a new family and the 20-minute limit per family, the lists to update in `tools/tests/test_main_only_split.py`, and the `Validate main-only` dispatch before merge. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- 문서: **main 전용 묶음에 검사를 더하는 법.** 개발 안내가 이제 그 단계를 적습니다. 검사를 넣을 묶음, pytest 줄을 넣을 곳과 체크아웃 밖에서 도는 이유, 수 줄과 새 시험의 이름을 적는 단언, 준비 단계가 복사하는 것, 새 묶음을 만드는 법과 묶음당 20분 한도, `tools/tests/test_main_only_split.py`에서 고칠 목록, 병합 전 `Validate main-only` 수동 실행. [개발 안내](development.md#ci가-돌리는-것).
