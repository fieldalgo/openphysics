# Changed

## English

- `simcase`: **each CAD edit is one labelled Undo step, recorded only after the worker rebuilt it.** In the CAD view, one user action is one step: drawing the rectangle, extruding, one Apply of several dimensions, a face drag (recorded on release; Esc records nothing), a temperature, a split or merge with its temperature transfer, or a reselection. Undo and Redo name the step in English and Korean, for example *Undo: Split side*. A refused edit leaves the document, the history and the selected face unchanged, and its stable refusal code is shown. Undo and Redo restore byte-identical document JSON. Every worker reply carries the document revision it was asked for, and Studio ignores a reply for an older revision. Opening a file starts a new history. The new `workspace-cad-history.mjs` is the entry point that later version 4 operations use (`apply(next, cadLabel(en, ko))`). [CAD Undo and Redo](docs/packages/simcase/workspace.md#undo-and-redo-of-cad-edits).

## 한국어

- `simcase`: **CAD 편집 하나가 이름 있는 실행 취소 한 단계이며, 작업기가 다시 만든 뒤에만 기록됩니다.** CAD 화면에서 사용자 동작 하나가 한 단계입니다. 직사각형 그리기, 돌출, 치수 여러 개의 적용 한 번, 면 드래그(마우스를 놓을 때 기록하며 Esc는 기록하지 않음), 온도, 나누기나 합치기와 그 온도 이전, 재선택이 각각 한 단계입니다. 실행 취소와 다시 실행 버튼은 단계 이름을 영어와 한국어로 보여 줍니다(예: *실행 취소: 옆면 나누기*). 거부된 편집은 문서, 이력, 선택한 면을 바꾸지 않으며 고정된 거부 코드가 표시됩니다. 실행 취소와 다시 실행은 바이트까지 같은 문서 JSON을 되살립니다. 작업기 응답마다 요청할 때의 문서 리비전이 붙고, Studio는 이전 리비전의 응답을 무시합니다. 파일을 열면 새 이력이 시작됩니다. 새 `workspace-cad-history.mjs`는 이후 버전 4 작업이 쓰는 진입점입니다(`apply(next, cadLabel(en, ko))`). [CAD 실행 취소와 다시 실행](packages/simcase/workspace.md#cad-편집의-실행-취소와-다시-실행).
