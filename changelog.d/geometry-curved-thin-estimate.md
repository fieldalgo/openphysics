# Fixed

## English

- With general cylinders and spheres, the element estimate counts curved pieces that are thin for their element size: short cylinders, gaps between a cap and the next level, annuli between nested cylinders, spheres and spherical shells. Such a document is now refused with `E-MESH-ESTIMATE` before meshing. Before, a 1 µm tall disk at h 1 mm was estimated at 680 tetrahedra and ran meshloom for minutes to its point cap. meshloom's errors now carry the path of the latest feature their facets name. [3D through meshloom](docs/packages/simcase/geometry_engine3d.md#use).

## 한국어

- 일반 원통과 구가 있으면 요소 추정이 요소 크기에 비해 얇은 곡면 조각을 셉니다. 짧은 원통, 뚜껑과 다음 높이 사이의 틈, 포개진 원통 사이의 고리, 구와 구 껍질입니다. 그런 문서는 이제 메시하기 전에 `E-MESH-ESTIMATE`로 거부합니다. 전에는 h 1 mm에서 높이 1 µm인 원판의 추정이 사면체 680개였고, meshloom이 점 상한에 닿을 때까지 몇 분 동안 돌았습니다. meshloom의 오류는 이제 그 패싯이 가리키는 가장 나중 피처의 경로를 지닙니다. [meshloom을 거치는 3D](packages/simcase/geometry_engine3d.md#사용).
