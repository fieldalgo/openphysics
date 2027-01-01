# Fixed

## English

- `galerkin`, `simcase`: **`CellsAcrossWarning` and `W-CELLS-ACROSS` no longer report the corner of a prescribed
  inlet as a narrow passage.** Where an inlet with a prescribed velocity meets two walls, a few corner cells fed by one
  inlet face can lie behind faces with one free velocity node; the check took them for a section that the whole flow
  crosses, so a straight 12 mm square duct with four to eight cells across warned (`flow.stokes3d`,
  `flow.navier_stokes3d`, `thermal.conjugate3d`). A one-node section whose far side is such a pocket (among the cells
  around its node, joined to the rest only through an opening the rest also reaches) is now left out. Blocked
  passages, passages with fewer than 4 free nodes and loops blocked at one section, also beside a duct's corner, are
  reported with the same text as before, and no array or summary value of any run changes.
  [Stokes limits](docs/packages/galerkin/stokes3d.md#limits).

## 한국어

- `galerkin`, `simcase`: **`CellsAcrossWarning`과 `W-CELLS-ACROSS`가 지정 입구의 모서리를 좁은 통로로 알리지 않습니다.**
  속도를 지정한 입구가 두 벽과 만나는 곳에서는 입구 면 하나로 채워지는 몇 개의 모서리 셀이 자유 속도 절점이 하나인 면
  뒤에 놓일 수 있는데, 검사가 이를 흐름 전체가 지나는 단면으로 여겨 가로지르는 셀이 4~8개인 곧은 12 mm 정사각 덕트가
  경고했습니다(`flow.stokes3d`, `flow.navier_stokes3d`, `thermal.conjugate3d`). 건너편이 그런 주머니(절점 둘레의 셀 안에
  있고, 나머지와는 나머지도 닿는 열린 면으로만 이어짐)인 절점 하나짜리 단면은 이제 빠집니다. 막힌 통로, 자유 절점이 4개보다
  적은 통로, 덕트 모서리 옆을 포함해 한 단면에서 막힌 고리는 전과 같은 글로 알리며, 어느 실행의 배열이나 요약 값도 바뀌지
  않습니다. [Stokes의 한계](packages/galerkin/stokes3d.md#한계).
