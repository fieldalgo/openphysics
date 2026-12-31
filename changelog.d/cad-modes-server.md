# Added

## English

- `simcase` Studio server: the study kind `modes` of [CAD document version 17](docs/packages/simcase/cad_document_v17.md)
  finds the natural frequencies and mode shapes of a CAD part or assembly with galerkin's
  `solve_structural_modes_3d`, at element order 1 or 2, on the study's bodies and with its supports and contacts as a
  structural study has them. The record `cad-modes-v1` gives each mode's frequency, residual, rounding and effective
  mass along x, y and z, the mass of the solved bodies and of each body, the loads the study does not use, the
  engine's warnings, and each mode's shape at the nodes and at the surface, scaled to 1 with a fixed sign. A record
  whose frequencies are not finite, positive and rising, whose residual is above 10⁻⁶ or whose effective masses add
  up to more than the mass is refused. The checks of section 5 (`modes_count`, `modes`) and the record's size limit
  (`CAD_RESULT_LIMIT` `record`) refuse before the run or after meshing. A sweep's summary gives `mode_<n>_hz` and
  `mass_kg`. New simcase functions: `solve_structural_modes3d` and `modes_factor_counts`, which counts the factor of
  the largest uncoupled part before the engine factors. A run through Studio's job route answers the same
  record and can be cancelled. Studio's panel and the reader of version 17 are not part of this change.

## 한국어

- `simcase` Studio 서버: [CAD 문서 버전 17](packages/simcase/cad_document_v17.md)의 연구 종류 `modes`는 galerkin의
  `solve_structural_modes_3d`로 CAD 부품이나 조립체의 고유 진동수와 모드 형상을 구합니다. 요소 차수는 1 또는 2이고,
  연구의 바디와 지지, 접촉은 구조 연구와 같게 다룹니다. 기록 `cad-modes-v1`은 모드마다 진동수, 잔차, 반올림 오차,
  x, y, z 방향의 유효 질량을 주고, 푼 바디 전체와 바디마다의 질량, 연구가 쓰지 않는 하중, 엔진의 경고, 그리고 모드마다
  노드와 표면에서의 형상을 크기 1과 정해진 부호로 줍니다. 진동수가 유한하고 양수이며 오름차순이 아니거나, 잔차가
  10⁻⁶을 넘거나, 유효 질량의 합이 질량을 넘는 기록은 거부합니다. 5절의 검사(`modes_count`, `modes`)와 기록 크기
  한도(`CAD_RESULT_LIMIT` `record`)는 실행 전이나 메시 생성 뒤에 거부합니다. 훑기의 요약은 `mode_<n>_hz`와
  `mass_kg`를 줍니다. 새 simcase 함수는 `solve_structural_modes3d`와, 엔진이 분해하기 전에 가장 큰 분리된 부분의
  인수를 세는 `modes_factor_counts`입니다. Studio의 작업 경로로 실행해도 같은 기록을
  답하며 취소할 수 있습니다. Studio의 패널과 버전 17 판독기는 이 변경에 들어 있지 않습니다.
