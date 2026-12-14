# Fixed

## English

- Studio CAD: the CAD worker's cavity search before meshing no longer asks every body about every point it tries. A body whose box does not hold the point is passed over, and each body's facets are listed once. An assembly of 256 bodies, none touching, now builds its PLC in about 1.7 s instead of 22 s, which had passed the worker's 20 s limit. The PLC is the same byte for byte. [Docs](docs/packages/simcase/cad_document_v13.md#15-implementation-notes).

## 한국어

- Studio CAD: CAD 작업기가 메시 전 공동을 찾을 때, 시도하는 점마다 모든 바디에 묻지 않습니다. 상자에 그 점이 없는 바디는 건너뛰고, 바디마다 facet 목록을 한 번만 만듭니다. 서로 닿지 않는 바디 256개의 조립체가 PLC를 22 s 대신 약 1.7 s에 만듭니다. 22 s는 작업기 시간 한도 20 s를 넘던 값입니다. PLC는 바이트까지 같습니다. [문서](packages/simcase/cad_document_v13.md#15-구현-노트).
