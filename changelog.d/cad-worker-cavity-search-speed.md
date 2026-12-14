# Fixed

## English

- Studio CAD: the CAD worker's cavity search and its search for a point inside each body before meshing no longer ask every body about every point they try. A body whose box does not hold the point is passed over, and each body's facets are listed once in a single pass. An assembly of 256 bodies, none touching, now builds its PLC in about 1.7 s instead of 22 s, which had passed the worker's 20 s limit. With all 256 bodies turned about a tilted axis, it takes about 11 s instead of more than 300 s. The PLC is the same byte for byte. [Docs](docs/packages/simcase/cad_document_v13.md#15-implementation-notes).

## 한국어

- Studio CAD: CAD 작업기가 메시 전에 공동과 각 바디 안의 점을 찾을 때, 시도하는 점마다 모든 바디에 묻지 않습니다. 상자에 그 점이 없는 바디는 건너뛰고, 바디마다 facet 목록을 한 번에 한 번만 만듭니다. 서로 닿지 않는 바디 256개의 조립체가 PLC를 22 s 대신 약 1.7 s에 만듭니다. 22 s는 작업기 시간 한도 20 s를 넘던 값입니다. 256 바디를 모두 기운 축으로 돌리면 300 s 넘게 걸리던 것이 약 11 s입니다. PLC는 바이트까지 같습니다. [문서](packages/simcase/cad_document_v13.md#15-구현-노트).
