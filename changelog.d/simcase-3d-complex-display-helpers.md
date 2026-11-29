# Added

## English

- `simcase`: **`face_triangles3d` and `cell_features3d` read the exact 3D complex for display.** `simcase.face_triangles3d(complex3d, face)` returns the exact triangles of one face of the complex of boxes, slab layers and extrudes, on the face's own loop vertices in pm (`int` or `Fraction`), for a polygon with holes and a sloped extrude side alike. `simcase.cell_features3d(complex3d)` returns, per cell, the indices of the features whose body holds it, which with `cell.volume` gives each feature's exact volume inside the domain. Both build nothing and leave the complex and the mesh as they were; the complex of a component with cylinders or spheres is refused by name. [3D engine](docs/packages/simcase/geometry_engine3d.md#use).

## 한국어

- `simcase`: **`face_triangles3d`와 `cell_features3d`가 표시용으로 정확한 3D 영역 구성을 읽습니다.** `simcase.face_triangles3d(complex3d, face)`는 상자, 슬래브 층, 압출로 된 영역 구성의 면 하나를, 그 면 자신의 고리 꼭짓점 위의 정확한 삼각형(pm, `int`나 `Fraction`)으로 돌려줍니다. 구멍이 있는 다각형과 압출의 기운 옆면을 모두 받습니다. `simcase.cell_features3d(complex3d)`는 셀마다 그 셀을 몸체 안에 둔 피처의 번호를 돌려주며, `cell.volume`과 함께 쓰면 영역 안에 있는 각 피처의 정확한 부피를 알 수 있습니다. 둘 다 아무것도 만들지 않고 영역 구성과 메시를 그대로 둡니다. 원통이나 구가 있는 구성 요소의 구성은 이름을 밝혀 거부합니다. [3D 엔진](packages/simcase/geometry_engine3d.md#사용).
