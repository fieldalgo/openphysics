# Added

## English

- `simcase`: **Studio and the CAD worker read a study's `element_shape` alike.** A structural or thermo-structural study of a version 16 document may carry `"element_shape": "curved"` right after `"element_order": 2`; both readers take it and write it back in that place. The key without `element_order` 2, out of that place, or with any other value is refused with `CAD_SCHEMA` at `/studies/<i>/element_shape`, and a version 15 document does not know it. Each reader takes the key's version from one constant. [CAD document version 16](docs/packages/simcase/cad_document_v16.md).

## 한국어

- `simcase`: **Studio와 CAD 작업기가 스터디의 `element_shape`를 똑같이 읽습니다.** 버전 16 문서의 구조 또는 열-구조 스터디는 `"element_order": 2` 바로 뒤에 `"element_shape": "curved"`를 가질 수 있으며, 두 읽기 모두 이를 받아 그 자리에 다시 씁니다. `element_order` 2 없이, 그 자리가 아닌 곳에, 또는 다른 값으로 쓴 키는 `/studies/<i>/element_shape`에서 `CAD_SCHEMA`로 거절되고, 버전 15 문서는 이 키를 모릅니다. 각 읽기는 키의 버전을 상수 하나에서 가져옵니다. [CAD 문서 버전 16](packages/simcase/cad_document_v16.md).
