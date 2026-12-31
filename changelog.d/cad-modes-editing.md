# Added

## English

- simcase: **Studio's study editing handles a `modes` study.** `addStudy` writes `count` after `kind` and before `element_order`, `bodies` and `mesh`; `editStudy` sets and clears its optional keys, and undo and redo restore it. A kind change between `structural` and `modes` keeps `element_order`, `bodies` and `mesh` and drops `element_shape` and `acceleration_m_s2`; a change to `modes` must give `count`. See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md).

## 한국어

- simcase: **Studio의 연구 편집이 `modes` 연구를 다룹니다.** `addStudy`는 `count`를 `kind` 뒤, `element_order`, `bodies`, `mesh` 앞에 씁니다. `editStudy`는 그 선택 키를 정하고 지우며, 되돌리기와 다시 하기가 그것을 되살립니다. `structural`과 `modes` 사이의 종류 바꾸기는 `element_order`, `bodies`, `mesh`를 지키고 `element_shape`와 `acceleration_m_s2`를 버립니다. `modes`로 바꿀 때는 `count`를 주어야 합니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md)을 보십시오.
