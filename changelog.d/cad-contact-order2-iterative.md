# Added

## English

- simcase: **An order 2 contact run whose factor does not fit the memory limit is solved without a factor, and a contact solve out of time says so.** The memory count takes two steps at order 2: the factor where it fits, else the iteration with PyAMG's two-level cycle where that fits, else `contact_memory` (which names PyAMG where it is missing). The record's `solver` tells the route the engine took and its iterations. The contact solve is given the run's time left and, stopping there, is refused with `contact_time` and the time, the active sets and the unknowns. See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md).

## 한국어

- simcase: **분해가 메모리 한도에 들지 않는 2차 접촉 실행을 분해 없이 풀고, 시간이 다한 접촉 풀이는 그렇다고 말합니다.** 메모리 셈이 2차에서 두 단계입니다: 들면 분해, 아니면 PyAMG의 2단계 전처리로 반복해 그것이 들면 그렇게, 둘 다 아니면 `contact_memory`(PyAMG가 없으면 그것을 말함). 기록의 `solver`는 엔진이 간 경로와 그 반복 수를 말합니다. 접촉 풀이는 실행에 남은 시간을 받아 거기서 멈추면 시간, 활성 집합 수, 미지수와 함께 `contact_time`으로 거절됩니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md)을 보십시오.
