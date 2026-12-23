# Added

## English

- Studio CAD worker: **`--edge-points` beside `--plc` gives each edge of a curved face's triangles its point on the exact geometry.** The PLC gains `edge_points`: `[a, b, [x, y, z]]` for every edge of a locked facet and every other segment of a curved model edge between PLC vertices (a circle bounding or splitting a planar face), once, `a < b`, sorted. The point is the chord midpoint projected onto the model edge's curve where the edge is a segment of one, else onto the surface of the facet's face. It is `null` where the projection fails or the point does not project onto itself within 1e-9 mm. Without the option the reply is byte for byte the same. On the hole plate the points lie on the cylinders to 6e-15 mm. On seven meshed corpus parts no edge has `null`, the replay takes 0 to 4 s longer, and the reply grows about 2.2 times. [CAD document version 16](docs/packages/simcase/cad_document_v16.md).

## 한국어

- Studio CAD 작업기: **`--plc` 옆의 `--edge-points`가 곡면 삼각형의 각 변에 정확한 기하 위의 점을 줍니다.** PLC에 `edge_points`가 붙습니다. 잠긴 facet의 모든 변과, PLC 꼭짓점 사이에 있는 곡선 모델 모서리의 나머지 토막(평면 면을 두르거나 나누는 원)을 한 번씩 `[a, b, [x, y, z]]`(`a < b`, 정렬)로 적습니다. 점은 변이 모델 모서리의 한 토막이면 그 곡선 위로, 아니면 facet이 속한 면의 곡면 위로 현의 중점을 투영한 것입니다. 투영이 실패하거나 점이 1e-9 mm 안에서 제자리로 투영되지 않으면 `null`입니다. 옵션이 없으면 응답은 바이트 단위로 같습니다. 구멍 판에서 점은 원기둥 위에 6e-15 mm 안으로 놓입니다. 메시되는 말뭉치 부품 일곱에서 `null`인 변이 없고, 재생은 0–4초 늘며, 응답은 약 2.2배 커집니다. [CAD 문서 버전 16](packages/simcase/cad_document_v16.md).
