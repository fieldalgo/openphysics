# Added

## English

- `simcase` tests: **a line check holds what may not grow while coupled solves move into one shared layer.**
  `tests/simcase/test_execution_line.py` holds at today's numbers the built-in kinds and document types (86
  and 125), the 33 types that solve two physics in one type, Studio's pages, the names of run-record formats,
  the CAD document's study kinds and coupling keys, and the 15 functions outside `galerkin.coupling` that
  relax an iterate themselves. Its lists only shrink, and a change that must add an entry says why
  ([the execution line](docs/architecture.md#the-execution-line)).

## 한국어

- `simcase` 시험: **연성 풀이를 한 공유 층으로 옮기는 동안 늘면 안 되는 것을 붙잡는 선 검사를 더했습니다.**
  `tests/simcase/test_execution_line.py`가 내장 종류와 문서 유형(86과 125), 한 유형이 두 물리를 함께 푸는
  유형 33개, Studio의 페이지, 실행 기록 형식의 이름, CAD 문서의 연구 종류와 coupling 키, 그리고
  `galerkin.coupling` 밖에서 반복값을 스스로 완화하는 함수 15개를 지금 수로 붙잡습니다. 목록은 줄어들기만
  하고, 항목을 꼭 더해야 하는 변경은 이유를 적습니다([실행 선](architecture.md#실행-선)).
