# Fixed

## English

- `simcase`: **an `element_size` on a segment, or on a void that no meshed region touches, gives the warning `W-MESH-INPUT-UNUSED`.** It did nothing and nothing said so. A size on a void beside a meshed region acts on the void's edge and gives no warning; in 3D no size on a void acts, and each is said. The document runs as before; `--strict` refuses it until the size is removed or acknowledged on its value. The area of a void no longer counts in the mesh estimate. [Document format](docs/packages/simcase/document_format.md).

## 한국어

- `simcase`: **선분이나, 메시하는 영역과 닿지 않는 빈 곳에 준 `element_size`에 경고 `W-MESH-INPUT-UNUSED`를 냅니다.** 아무 일도 하지 않았는데 알리지 않았습니다. 메시하는 영역 옆의 빈 곳에 준 크기는 그 가장자리에 걸리므로 경고하지 않습니다. 3D에서는 빈 곳의 크기가 걸리지 않으며 모두 알립니다. 문서는 전처럼 실행됩니다. `--strict`는 크기를 지우거나 그 값에서 인정할 때까지 거부합니다. 빈 곳의 넓이는 이제 메시 추정에 세지 않습니다. [문서 형식](packages/simcase/document_format.md).
