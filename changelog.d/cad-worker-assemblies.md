# Added

## English

- Studio CAD: the CAD worker answers version 13 assembly documents with protocol 9. It replays each part definition once and places each instance's bodies with the kernel's rigid transform; turns of 90° and 180° about x, y or z are exact. Bodies, face references and contact tags carry the instance (`inst4:body3`). Face tables give plane and axis geometry in part and placed coordinates. Before meshing, the worker checks each `mate` and `concentric` constraint against the stored placements: `CAD_ASSEMBLY_FACE`, and `CAD_ASSEMBLY_PLACEMENT` with reason `residual` or `contact`. It also refuses overlapping instances, naming both, before a `mate` whose faces are not found touching, and counts the time estimate F per instance. [Docs](docs/packages/simcase/cad_document_v13.md#15-implementation-notes).

## 한국어

- Studio CAD: CAD 작업기가 버전 13 조립체 문서에 프로토콜 9로 답합니다. 부품 정의마다 한 번 재생하고, 인스턴스의 바디를 커널의 강체 변환으로 놓습니다. x·y·z축에 대한 90°·180° 회전은 정확합니다. 바디, 면 참조, 접촉 태그에는 인스턴스가 붙습니다(`inst4:body3`). 면 표는 평면과 축의 기하를 부품 좌표와 배치 좌표로 줍니다. 작업기는 메시 전에 `mate`·`concentric` 구속을 저장된 배치로 확인합니다(`CAD_ASSEMBLY_FACE`, `CAD_ASSEMBLY_PLACEMENT`의 `residual`·`contact`). 겹치는 인스턴스는 면이 닿지 않는 `mate`보다 먼저, 두 인스턴스를 밝혀 거부합니다. 시간 추정 F는 인스턴스마다 셉니다. [문서](packages/simcase/cad_document_v13.md#15-구현-노트).
