# Changed

## English

- `simcase` tests: **acceptance case U4 now runs: a refused CAD edit keeps the document, the Undo history and the face selection.** The runner mounts the condition editor of the CAD view on a minimal fake DOM with the real worker reply and clicks the editor's own buttons. On the version 4 document with a split side and an unresolved 300 K condition, three edits are refused, and each leaves the document text, the history length and the selected faces as they were, also after the editor is drawn again. The start cap is offered no split, and the split operation refuses it. Width 0 is refused by the worker with its code. Using `top`, which holds 320 K, for the unresolved 300 K is refused as an overlap. U4's `next_id` half runs in U1. [CAD face tracking acceptance](docs/packages/simcase/cad_face_tracking_acceptance.md).

## 한국어

- `simcase` 시험: **인수 사례 U4가 실행됩니다. 거부된 CAD 편집은 문서, 실행 취소 이력, 면 선택을 바꾸지 않습니다.** 실행기가 CAD 뷰의 조건 편집기를 최소한의 가짜 DOM에 실제 worker 응답과 함께 띄우고 편집기 자체의 버튼을 누릅니다. 옆면이 나뉘고 300 K 조건이 미해결인 버전 4 문서에서 편집 세 가지가 거부되며, 각각 편집기를 다시 그린 뒤에도 문서 텍스트, 이력 길이, 선택한 면을 그대로 둡니다. 시작면에는 분할 버튼이 나오지 않으며 분할 작업도 거부합니다. 너비 0은 worker가 코드와 함께 거부합니다. 320 K가 있는 `top`을 미해결 300 K에 쓰면 겹침으로 거부됩니다. U4의 `next_id` 부분은 U1에서 실행합니다. [CAD 면 추적 인수 시험](packages/simcase/cad_face_tracking_acceptance.md).
