# Added

## English

- Studio CAD: **the CAD worker hands the mesher several bodies and faces with holes**. Its meshing reply is a boundary description of version 2: a planar face with holes is one facet with all its loops, the area where two bodies touch is one facet shared by both, coincident corners of different bodies are one vertex, and each body carries a point inside it for its region. Models with curved faces are refused by the face that cannot be sampled yet (`CAD_MESH_UNSUPPORTED`, reason `surface`). [CAD document version 6](docs/packages/simcase/cad_document_v6.md).

## 한국어

- Studio CAD: **CAD 작업기가 여러 바디와 구멍 난 면을 메시 생성기에 넘깁니다**. 메시 생성 응답은 버전 2 경계 기술입니다. 구멍 난 평면은 모든 고리를 가진 facet 하나이고, 두 바디가 맞닿은 영역은 둘이 함께 쓰는 facet 하나이며, 서로 다른 바디의 겹치는 꼭짓점은 꼭짓점 하나이고, 바디마다 영역을 정하는 안쪽 점이 있습니다. 곡면이 있는 모델은 아직 표본을 뽑을 수 없는 면을 들어 거부합니다(`CAD_MESH_UNSUPPORTED`, 이유 `surface`). [CAD 문서 버전 6](packages/simcase/cad_document_v6.md).
