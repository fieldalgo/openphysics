# Changed

## English

- `simcase`: **the CAD document version 16 draft of curved second-order elements says how the mesher treats them.** Section 17.1: a curved study does not share its mesh with a straight one; given a PLC with `edge_points`, the mesher splits the elements that would have two faces on one round surface, keeping the skin triangles, the given points and the PLC's point numbering, and reports `curved_split` `{"nodes", "left"}` in the mesh's `stats`. Without `edge_points` the mesh is unchanged. [CAD document version 16](docs/packages/simcase/cad_document_v16.md).

## 한국어

- `simcase`: **CAD 문서 버전 16의 곡선 2차 요소 초안이 메셔가 그것을 어떻게 다루는지 말합니다.** 17.1절: 곡선 스터디는 곧은 스터디와 메시를 함께 쓰지 않습니다. 메셔는 `edge_points`가 있는 PLC를 받으면 한 둥근 곡면 위에 두 면을 갖게 될 요소를 나누되 겉면 삼각형, 주어진 점, PLC 점의 번호는 지키며, 메시의 `stats`에 `curved_split` `{"nodes", "left"}`를 알립니다. `edge_points`가 없으면 메시는 바뀌지 않습니다. [CAD 문서 버전 16](packages/simcase/cad_document_v16.md).
