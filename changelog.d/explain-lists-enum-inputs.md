# Changed

## English

- `simcase`: **`simcase explain` also lists the enum inputs.** After the quantity rows, every input whose value is one of a fixed set of names or numbers gets one row: a physics `type`, a support, `model.type`, `element_order` and the like, with its value as written and `"kind": "enum"` (printed `path: value`). Before, `explain` listed quantity inputs and defaults only, so `model.type` was missing. The quantity and default rows are unchanged. The output of `simcase explain` and of the MCP server's explain tool gains these rows for every kind. [Command line](docs/packages/simcase/document_format.md#command-line).

## 한국어

- `simcase`: **`simcase explain`이 열거형 입력도 나열합니다.** 양 입력 줄 다음에, 값이 정해진 이름이나 숫자 중 하나인 입력마다 한 줄이 붙습니다: 물리 `type`, 지지, `model.type`, `element_order` 등이며, 적힌 값과 `"kind": "enum"`을 담고 `path: value`로 출력합니다. 전에는 양 입력과 기본값만 나열해 `model.type`이 빠졌습니다. 양 입력과 기본값 줄은 그대로입니다. 모든 종류에서 `simcase explain`과 MCP 서버의 explain 도구 출력에 이 줄들이 더해집니다. [명령줄](packages/simcase/document_format.md#명령줄).
