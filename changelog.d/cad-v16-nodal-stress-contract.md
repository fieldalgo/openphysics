# Added

## English

- `simcase`: **the CAD document version 16 contract places the largest stress read at the nodes in curved records.** Section 17.4 gives each body `max_von_mises_nodal_pa` and its node's position `max_von_mises_nodal_at_mm`, right after `max_von_mises_pa`, only in records of a run with curved edges: each element's stress at its ten nodes, averaged per node over the body's elements, then von Mises. It states the measured accuracy, why records with straight edges do not get it, and its limits at sharp inner corners and at the default 8 pieces a circle. [CAD document version 16](docs/packages/simcase/cad_document_v16.md).

## 한국어

- `simcase`: **CAD 문서 버전 16 계약이 휘어진 변의 기록에 절점에서 읽은 최대 응력을 둡니다.** 17.4절은 휘어진 변으로 푼 실행의 기록에만, 바디마다 `max_von_mises_pa` 바로 뒤에 `max_von_mises_nodal_pa`와 그 절점의 위치 `max_von_mises_nodal_at_mm`를 둡니다. 요소마다 10개 절점에서 응력을 구해 바디의 요소끼리 절점마다 평균한 뒤 폰 미제스를 구합니다. 잰 정확도, 곧은 변의 기록에 넣지 않는 까닭, 날카로운 안쪽 모서리와 기본값인 원 8조각에서의 한계를 적습니다. [CAD 문서 버전 16](packages/simcase/cad_document_v16.md).
