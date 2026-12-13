# Changed

## English

- Studio CAD: **a sphere face on its lattice with a triangle flatter than 15 degrees is refused** as `CAD_MESH_QUALITY` reason `angle`, as a cone face on its lattice already was. No model meshed today is refused: the only such face, the ball cup's contact, has 24.8 to 25.9 degrees at every size and tolerance measured, and no corpus fixture has one. [CAD document version 9](docs/packages/simcase/cad_document_v9.md).

## 한국어

- Studio CAD: **격자로 표본한 구 면에 15도보다 납작한 삼각형이 있으면 거부합니다.** 이미 격자 원뿔 면에 하던 것과 같이 `CAD_MESH_QUALITY` 이유 `angle`로 거부합니다. 오늘 메시가 되는 모델 가운데 거부로 바뀌는 것은 없습니다. 그런 면은 컵 속 공의 접촉 면 하나뿐이고, 잰 모든 크기·허용오차에서 24.8–25.9도이며, 코퍼스 fixture에는 없습니다. [CAD 문서 버전 9](packages/simcase/cad_document_v9.md).
