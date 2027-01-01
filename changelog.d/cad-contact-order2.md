# Added

## English

- simcase: **A structural study solves its pairs in `contact` at element order 2 too, with straight or curved elements.** Each body is solved on its ten-node mesh with every node of the pair's faces paired and the pressure on the slave's vertices; the record carries what an order 2 structural record carries, with the contact's values, fields, surface and `contact_faces`. Two blocks pressed uniformly carry the pressure at every vertex to rounding at both orders, and a core in a tube with curved elements carries the outside pressure at every contact vertex within 2e-5. The memory count takes the same direct factor's entries at order 2. See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md).

## 한국어

- simcase: **구조 스터디가 `contact` 짝을 요소 차수 2에서도, 곧은 요소로든 휜 요소로든 풉니다.** 바디마다 그 10절점 메시에서 풀고, 짝의 면의 모든 절점을 짝지으며, 압력은 슬레이브의 꼭짓점에 둡니다. 기록은 2차 구조 기록이 지니는 것에 접촉의 값, 장, 표면, `contact_faces`를 더해 지닙니다. 고르게 눌린 두 블록은 두 차수에서 모든 꼭짓점에 반올림까지 그 압력을 지니고, 휜 요소의 관 속 심은 모든 접촉 꼭짓점에서 바깥 압력을 2e-5 안에서 지닙니다. 메모리 셈은 2차에서도 같은 직접 분해의 항목 수를 씁니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md)을 보십시오.
