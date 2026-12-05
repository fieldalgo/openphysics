# Added

## English

- Stored references: **an edited generator can be re-pinned without trusting the edit.** `tools/repin_reference.py` re-runs a record's recorded generator command into a temporary directory and compares every array bit for bit, the inputs and the reference tool versions with the stored record. Only when all are equal does it update `generator.sha256`, `product_commit` and `clean` and append one `restamp` entry; on any difference it prints each one and leaves the record untouched. The audit's `generator hash mismatch` now names the record, the generator, both hashes and this procedure. [Re-pinning an edited generator](docs/stored-reference-values.md#re-pinning-an-edited-generator).

## 한국어

- 저장된 기준값: **수정한 생성기를, 수정을 믿지 않고 다시 고정할 수 있습니다.** `tools/repin_reference.py`가 기록에 적힌 생성기 명령을 임시 디렉터리로 다시 실행하고, 모든 배열을 비트 단위로, 입력과 기준 도구 버전을 저장된 기록과 비교합니다. 모두 같을 때만 `generator.sha256`, `product_commit`, `clean`을 갱신하고 `restamp` 이력 하나를 덧붙이며, 차이가 있으면 하나하나 출력하고 기록을 건드리지 않습니다. 감사의 `generator hash mismatch`는 이제 기록, 생성기, 두 해시와 이 절차를 알려 줍니다. [생성기 수정 후 다시 고정하기](stored-reference-values.md#생성기-수정-후-다시-고정하기).
