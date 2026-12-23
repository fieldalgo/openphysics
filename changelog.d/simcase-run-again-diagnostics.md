# Fixed

## English

- `simcase`: **running a document again no longer keeps the notes of the run before.** A changed document, or a `result.doc`, that was run a second time still listed warnings of the first run, such as a mesh too coarse, or listed them twice. For every physics type, a second `simcase.run` now works on a copy with a new list from the current data, and the earlier result keeps its own. [Diagnostics](docs/packages/simcase/document_format.md#diagnostics).

## 한국어

- `simcase`: **문서를 다시 실행해도 지난 실행의 진단이 남지 않습니다.** 고친 문서나 `result.doc`를 두 번째로 실행하면 메시가 너무 거칠다는 것 같은 첫 실행의 경고가 그대로 남거나 두 번 나왔습니다. 이제 두 번째 `simcase.run`은 모든 물리 종류에서 현재 데이터로 새 목록을 시작하는 사본에서 돌고, 앞선 결과는 자기 진단을 지킵니다. [진단](packages/simcase/document_format.md#진단).
