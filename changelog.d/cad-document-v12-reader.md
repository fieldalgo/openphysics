# Added

## English

- `simcase`: **Studio and the CAD worker read, validate and save CAD document version 12.** Versions 1–11 are upgraded in memory; from version 11 only the version changes. The readers check, with the same code, pointer and parameters in Studio and the worker, the study kind `sweep`: its study (not a sweep), its parameter (a sketch dimension, a feature field, a material property, a condition value or a body's heat source density, named by IDs; not a mesh size, which would change the mesh key) and its 2 to 16 increasing values, each checked by the range of the field it is written to. `cadSweepPoint` gives a point's document. Studio's editing operations take sweeps; deleting a study, feature, sketch, dimension, material, condition or body entry that a sweep names is refused with `CAD_FEATURE_IN_USE`; a unit change scales length values; the run history compares a sweep by what its study reads. Records accept an embedded version 12 document and the optional `measured` block. The sweep runs follow in later changes. [CAD document version 12](docs/packages/simcase/cad_document_v12.md).

## 한국어

- `simcase`: **Studio와 CAD 작업기가 CAD 문서 버전 12를 읽고 검사하고 저장합니다.** 버전 1–11은 메모리에서 올리며, 버전 11에서는 버전만 바뀝니다. 읽기는 Studio와 작업기에서 같은 코드, 포인터, 매개변수로 스터디 종류 `sweep`을 검사합니다: 그 스터디(훑기가 아님), ID로 가리키는 매개변수(스케치 치수, 피처 필드, 재료 속성, 조건 값, 바디의 열원 밀도. 메시 키를 바꾸는 메시 크기는 아님), 그리고 값마다 그 값을 쓸 필드의 범위로 검사하는 오름차순 값 2개에서 16개. `cadSweepPoint`가 점의 문서를 줍니다. Studio의 편집 연산이 훑기를 받고, 훑기가 가리키는 스터디·피처·스케치·치수·재료·조건·바디 항목을 지우면 `CAD_FEATURE_IN_USE`로 거부하며, 단위를 바꾸면 길이 값이 함께 바뀌고, 실행 이력은 훑기를 그 스터디가 읽는 것으로 비교합니다. 기록은 버전 12 문서와 선택 항목 `measured`를 받습니다. 훑기 실행은 이후 변경에서 들어옵니다. [CAD 문서 버전 12](packages/simcase/cad_document_v12.md).
