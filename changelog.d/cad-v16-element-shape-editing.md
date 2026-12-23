# Added

## English

- `simcase`: **editing a study keeps `element_shape` with its `element_order`.** Studio's `addStudy` and `editStudy` take a study's `element_shape` and write it right after `element_order`. Setting `element_order` to 1, or clearing it, also clears `element_shape` unless the same edit gives it a value; an edit that leaves it beside an order other than 2 is refused with the reader's `CAD_SCHEMA` at `/studies/<i>/element_shape`. Changing the kind between `structural` and `thermo_structural` keeps both keys; another kind drops them. [CAD document version 16](docs/packages/simcase/cad_document_v16.md).

## 한국어

- `simcase`: **연구를 편집해도 `element_shape`가 `element_order`와 함께 갑니다.** Studio의 `addStudy`와 `editStudy`는 연구의 `element_shape`를 받아 `element_order` 바로 뒤에 씁니다. `element_order`를 1로 정하거나 지우면 같은 편집이 값을 주지 않는 한 `element_shape`도 지워지고, 2가 아닌 차수 옆에 그것을 남기는 편집은 읽기와 같은 `CAD_SCHEMA`로 `/studies/<i>/element_shape`에서 거절됩니다. 종류를 `structural`과 `thermo_structural` 사이에서 바꾸면 두 키가 남고, 다른 종류로 바꾸면 둘 다 빠집니다. [CAD 문서 버전 16](packages/simcase/cad_document_v16.md).
