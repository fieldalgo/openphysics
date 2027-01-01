# Changed

## English

- simcase: **An order 2 contact run stopped at the memory limit is solved once more without a factor.** Where PyAMG is installed, the same mesh is solved again by the iteration with its two-level cycle, never factored again, and the record's `solver` carries `memory_stop`, as for an order 2 structure without contact; at order 1 or without PyAMG the stop stands. See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md).

## 한국어

- simcase: **메모리 한도에서 멈춘 2차 접촉 실행을 분해 없이 한 번 더 풉니다.** PyAMG가 설치되어 있으면 같은 메시를 2단계 사이클의 반복으로 다시 풀며 다시 분해하지 않고, 접촉 없는 2차 구조처럼 기록의 `solver`가 `memory_stop`을 지닙니다. 1차이거나 PyAMG가 없으면 멈춤이 그대로 남습니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md)을 보십시오.
