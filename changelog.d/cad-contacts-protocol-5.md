# Added

## English

- Studio CAD: **the CAD worker finds the bodies that touch**. Every replay lists each pair of touching bodies with its exact contact area and the faces that meet in it, and gives the exposed area of each face that a contact covers, on planar, cylindrical, conical and spherical faces alike. Meshing refuses bodies whose volumes overlap by name (`CAD_MESH_UNSUPPORTED`, reason `overlap`), so the user can join, cut or move them. [CAD document version 6](docs/packages/simcase/cad_document_v6.md).

## 한국어

- Studio CAD: **CAD 작업기가 맞닿은 바디를 찾습니다**. 재생할 때마다 맞닿은 바디 쌍마다 정확한 접촉 넓이와 그 안에서 만나는 면을 알려 주고, 접촉이 덮는 면마다 드러난 넓이를 줍니다. 평면, 원기둥, 원뿔, 구 면 모두 같습니다. 부피가 겹치는 바디는 메시 생성 때 이름과 함께 거부하므로(`CAD_MESH_UNSUPPORTED`, 이유 `overlap`) 사용자가 합치거나 자르거나 옮길 수 있습니다. [CAD 문서 버전 6](packages/simcase/cad_document_v6.md).
