# Added

## English

- Studio CAD: **the CAD worker hands the mesher several bodies, faces with holes and curved faces**. Its meshing reply is a boundary description of version 2: a planar face with holes is one facet with all its loops, the area where two bodies touch is one facet shared by both, coincident corners of different bodies are one vertex, each body carries a point inside it for its region, and curved edges and faces are sampled on their exact geometry, no coarser than the run's size or its curve tolerance, as triangles the mesher keeps. A face the worker cannot sample is refused by name (`CAD_MESH_UNSUPPORTED`, reason `surface`). [CAD document version 6](docs/packages/simcase/cad_document_v6.md).

## 한국어

- Studio CAD: **CAD 작업기가 여러 바디, 구멍 난 면, 곡면을 메시 생성기에 넘깁니다**. 메시 생성 응답은 버전 2 경계 기술입니다. 구멍 난 평면은 모든 고리를 가진 facet 하나이고, 두 바디가 맞닿은 영역은 둘이 함께 쓰는 facet 하나이며, 서로 다른 바디의 겹치는 꼭짓점은 꼭짓점 하나이고, 바디마다 영역을 정하는 안쪽 점이 있으며, 곡선 모서리와 곡면은 실행의 크기나 곡선 허용 오차보다 거칠지 않게 정확한 기하 위에서 표본을 뽑아 메시 생성기가 그대로 두는 삼각형으로 넘깁니다. 표본을 뽑을 수 없는 면은 이름과 함께 거부합니다(`CAD_MESH_UNSUPPORTED`, 이유 `surface`). [CAD 문서 버전 6](packages/simcase/cad_document_v6.md).
