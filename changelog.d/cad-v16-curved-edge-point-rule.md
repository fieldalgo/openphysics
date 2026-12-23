# Changed

## English

- `simcase`: **the CAD document version 16 draft of curved elements says which edge goes to a curve and how close a point must be.** Section 17.2: an edge that is a segment of a model edge's samples is projected onto that edge's curve, any other onto the surface of its facet's face; a point lies within 1e-9 times the body's bounding-box diagonal of that geometry, as the kernel measures it; `null` arises on faces the kernel describes only by its own triangles. [CAD document version 16](docs/packages/simcase/cad_document_v16.md).

## 한국어

- `simcase`: **CAD 문서 버전 16의 곡선 요소 초안이 어느 모서리를 곡선에 두는지와 점이 얼마나 가까워야 하는지 말합니다.** 17.2절: 모델 모서리 표본의 한 토막인 모서리는 그 모서리의 곡선에, 다른 모서리는 면조각이 속한 면의 곡면에 투영합니다. 점은 커널이 재어 그 형상에서 바디 경계 상자 대각선의 1e-9배 안에 있으며, `null`은 커널이 자신의 삼각형으로만 나타내는 면에서 생깁니다. [CAD 문서 버전 16](packages/simcase/cad_document_v16.md).
