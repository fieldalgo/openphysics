# Changed

## English

- `simcase`: **the CAD document version 16 draft of curved elements says how nodes are placed and what the record holds.** Section 17.3: inner vertices near the round faces move with the edge nodes (the skin never moves), a face's rim going straight also straightens its neighbours along it, and `straight_faces` lists every face with an edge off its exact point, with the reasons `fold`, `no_point`, `eased` and `rim` and the count of its `triangles`; a listed face with a condition is refused (`CAD_ELEMENT_SHAPE`, provisional). Section 17.4: the record's moved `nodes_m`, `edge_nodes_m` for every edge, and `mesh.moved`. Section 17.2 also gives the points of curved edges that only planar faces use. [CAD document version 16](docs/packages/simcase/cad_document_v16.md).

## 한국어

- `simcase`: **CAD 문서 버전 16의 곡선 요소 초안이 절점을 어떻게 두는지와 기록에 무엇이 드는지 말합니다.** 17.3절: 둥근 면 가까이의 안쪽 꼭짓점이 모서리 절점과 함께 움직이고(겉면은 움직이지 않음), 한 면의 테두리가 곧아지면 그것을 함께 쓰는 이웃도 거기서 곧아지며, `straight_faces`는 정확한 자리를 벗어난 모서리를 가진 모든 면을 까닭 `fold`, `no_point`, `eased`, `rim`과 `triangles` 수와 함께 적습니다. 목록에 든 면이 조건을 가지면 거부합니다(`CAD_ELEMENT_SHAPE`, 잠정). 17.4절: 기록의 옮긴 `nodes_m`, 모든 모서리의 `edge_nodes_m`, `mesh.moved`. 17.2절은 평면만 쓰는 굽은 모서리의 점도 줍니다. [CAD 문서 버전 16](packages/simcase/cad_document_v16.md).
