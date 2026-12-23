# Changed

## English

- `simcase`: **the CAD document version 16 draft of curved elements follows the built node placement.** Section 17.3: `straight_faces` sits in the record's `mesh`; a face with a condition is refused whatever its reason, with `params` `{"faces", "curve_tolerance_mm"}` (a curve tolerance to run with, a quarter of the largest chord gap); `"eased"` is reserved. Section 17.4: `field.edge_nodes_m`, and `mesh.moved`'s least Jacobian is a proven lower bound; the mesh's own JSON gains `edge_points`. [CAD document version 16](docs/packages/simcase/cad_document_v16.md).

## 한국어

- `simcase`: **CAD 문서 버전 16의 곡선 요소 초안이 만들어진 절점 두기를 따릅니다.** 17.3절: `straight_faces`는 기록의 `mesh`에 있고, 조건이 있는 면은 까닭이 무엇이든 `params` `{"faces", "curve_tolerance_mm"}`(다시 돌릴 곡선 허용오차, 가장 큰 현의 틈의 4분의 1)와 함께 거부하며, `"eased"`는 남겨 둡니다. 17.4절: `field.edge_nodes_m`, 그리고 `mesh.moved`의 가장 작은 야코비안은 증명된 하한입니다. 메시 자체의 JSON에 `edge_points`가 생깁니다. [CAD 문서 버전 16](packages/simcase/cad_document_v16.md).
