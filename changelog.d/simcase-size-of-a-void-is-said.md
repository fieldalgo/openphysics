# Fixed

## English

- `simcase`: **an `element_size` on a void feature, a void background or a segment gives the warning `W-MESH-INPUT-UNUSED`.** They are not meshed, so the size did nothing and nothing said so. The document runs as before; `--strict` refuses it until the size is removed or acknowledged on its value. The size of a void no longer counts in the mesh estimate. [Document format](docs/packages/simcase/document_format.md).

## 한국어

- `simcase`: **빈 피처, 빈 배경, 선분에 준 `element_size`에 경고 `W-MESH-INPUT-UNUSED`를 냅니다.** 메시하지 않는 것들이라 크기가 아무 일도 하지 않았는데 알리지 않았습니다. 문서는 전처럼 실행됩니다. `--strict`는 크기를 지우거나 그 값에서 인정할 때까지 거부합니다. 빈 곳의 크기는 이제 메시 추정에 세지 않습니다. [문서 형식](packages/simcase/document_format.md).
