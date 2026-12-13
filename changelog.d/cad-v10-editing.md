# Added

## English

- `simcase`: **Studio's CAD editing operations for version 10.** A material's density, specific heat and electrical conductivity are set and cleared one at a time; potentials are applied, replaced and removed on faces as their own electric category, beside a face's thermal and mesh size conditions; studies are added (IDs from `next_id`), renamed, edited (a new kind keeps the ID and name and drops what it does not take) and deleted. Whether a saved run is current is decided on the part of the document its study reads, so editing a study, a potential or a property that a run does not read leaves its result current. [CAD document version 10](docs/packages/simcase/cad_document_v10.md#15-implementation-notes).

## 한국어

- `simcase`: **버전 10을 위한 Studio CAD 편집 연산.** 재료의 밀도, 비열, 전기전도율을 하나씩 정하고 지웁니다. 전위는 면의 열 조건, 메시 크기 조건 곁에 자기 전기 범주로 적용, 교체, 제거합니다. 스터디는 더하고(`next_id`의 ID), 이름을 바꾸고, 고치고(새 종류는 ID와 이름을 남기고 받지 않는 것을 뺌), 지웁니다. 저장된 실행이 현재인지는 그 스터디가 읽는 문서 부분으로 정하므로, 실행이 읽지 않는 스터디, 전위, 속성을 고쳐도 그 결과는 현재로 남습니다. [CAD 문서 버전 10](packages/simcase/cad_document_v10.md#15-구현-노트).
