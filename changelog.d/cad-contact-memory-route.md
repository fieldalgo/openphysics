# Changed

## English

- simcase: **An order 2 `contact_memory` refusal tells in its params why the run was refused.** It carries `direct_mb`, the factor's count, and `iterative: "unavailable"` only where PyAMG is missing, so that a screen can tell a missing PyAMG from a run too large either way without reading the message. See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md).

## 한국어

- simcase: **2차의 `contact_memory` 거절이 왜 거절했는지 params로 말합니다.** 분해의 셈 `direct_mb`를 담고, PyAMG가 없을 때만 `iterative: "unavailable"`을 담아, 화면이 메시지를 읽지 않고도 PyAMG가 없는 경우와 어느 쪽으로도 너무 큰 실행을 나눌 수 있습니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md)을 보십시오.
