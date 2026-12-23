# Added

## English

- `simcase`: **Studio and the CAD worker read a structural study's `element_order` alike.** In a version 16 document a `structural` or `thermo_structural` study may carry `element_order`, 1 or 2, after its other keys and before its mesh settings and coupling; absent it is 1. Both readers refuse the key on another study kind, in a version 15 file, as a value that is not a whole number or out of order with `CAD_SCHEMA` at `/studies/<i>/element_order`, and a whole number other than 1 or 2 with `CAD_RANGE` there. Studio's `addStudy` and `editStudy` take it, and setting it to 1 removes it. The shared fixture `tests/simcase/cad_v16_element_order.json` holds the reader cases and the run cases of the refusal `CAD_ELEMENT_ORDER`; the second-order solve is not built yet. [Element order of a structural study](docs/packages/simcase/workspace.md#element-order-of-a-structural-study-version-16).

## 한국어

- `simcase`: **Studio와 CAD 작업기가 구조 스터디의 `element_order`를 똑같이 읽습니다.** 버전 16 문서의 `structural` 또는 `thermo_structural` 스터디는 다른 키 뒤, 메시 설정과 연성 앞에 1 또는 2인 `element_order`를 둘 수 있고, 없으면 1입니다. 두 읽기는 다른 종류의 스터디, 버전 15 파일, 정수가 아닌 값, 순서가 틀린 자리의 키를 `/studies/<i>/element_order`에서 `CAD_SCHEMA`로, 1과 2가 아닌 정수를 그 자리에서 `CAD_RANGE`로 거부합니다. Studio의 `addStudy`와 `editStudy`가 이 키를 받고, 1로 정하면 키를 지웁니다. 공유 고정 자료 `tests/simcase/cad_v16_element_order.json`에는 읽기 사례와 거부 `CAD_ELEMENT_ORDER`의 실행 사례가 있습니다. 2차 풀이는 아직 만들지 않았습니다. [구조 스터디의 요소 차수](packages/simcase/workspace.md#구조-스터디의-요소-차수버전-16).
