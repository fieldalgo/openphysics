# Fixed

## English

- `simcase`: **`accept` in the physics entry of a 3D flow document is heard again.** The look at the cells across a passage started a new list of diagnostics without what the entry accepts, so that its warnings stayed open and `run --strict` could not end with 0. The second `simcase.run` of one document object lost it the same way. [Document format](docs/packages/simcase/document_format.md).
- `simcase`: **An `accept` that does not reach the warning it names is reported as `I-ACCEPT-UNUSED`**, with the place to write it. Before, a `W-PIECE-DROPPED` or `W-SHAPE-DROPPED` accepted on the geometry stayed open without a word. [Diagnostics](docs/packages/simcase/document_format.md#diagnostics).
- `simcase`: The example `conjugate_block_duct3d` accepts the two warnings of its mesh and gives their size, so it passes `--strict`. [Conjugate heat](docs/packages/simcase/conjugate_heat.md).

## 한국어

- `simcase`: **3D 유동 문서의 물리 항목에 적은 `accept`가 다시 듣습니다.** 통로를 가로지르는 셀을 살피는 단계가 항목의 `accept`를 잃은 새 진단 목록을 시작해, 그 경고가 인정되지 않은 채 남고 `run --strict`가 0으로 끝날 수 없었습니다. 문서 객체 하나를 `simcase.run`으로 두 번째 돌릴 때도 같은 식으로 잃었습니다. [문서 형식](packages/simcase/document_format.md).
- `simcase`: **가리키는 경고에 닿지 않는 `accept`를 `I-ACCEPT-UNUSED`로 알리고**, 적을 자리를 알려 줍니다. 전에는 형상에 적은 `W-PIECE-DROPPED`나 `W-SHAPE-DROPPED`의 `accept`가 아무 말 없이 듣지 않았습니다. [진단](packages/simcase/document_format.md#진단).
- `simcase`: 예제 `conjugate_block_duct3d`가 메시에서 나는 두 경고를 크기와 함께 인정해 `--strict`를 통과합니다. [공액 열전달](packages/simcase/conjugate_heat.md).
