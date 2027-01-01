# Fixed

## English

- simcase: **An order 2 contact run stopped at the memory limit is not solved a second time.** Such a run ends with `CAD_RESULT_LIMIT` `memory` at once; before, it was solved again with a direct factor that stopped the same way, as if it had an iteration to fall back on. See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md).

## 한국어

- simcase: **메모리 한도에서 멈춘 2차 접촉 실행을 두 번 풀지 않습니다.** 그런 실행은 곧바로 `CAD_RESULT_LIMIT` `memory`로 끝납니다. 전에는 기댈 반복 풀이가 있는 것처럼 같은 식으로 멈출 직접 분해로 다시 풀었습니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md)을 보십시오.
