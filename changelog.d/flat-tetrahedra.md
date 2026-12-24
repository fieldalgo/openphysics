# Fixed

## English

- `meshloom`, `simcase`: **no 3D document is solved on a tetrahedron without volume.** Two cylinders 1 to 12 % of the side apart left some between them. Depending on the element size an elastic document was refused with "elasticity needs nondegenerate tetrahedra" or solved without a word. `generate3d(..., remove_flats=True)` replaces them, and 3D documents use it. What it cannot replace, and a saved mesh that holds one, is refused with its place (`E-MESH-FLAT`). Documents whose mesh had one get a new mesh there; every other mesh is the same bit for bit ([tetrahedra without volume](docs/packages/meshloom/overview.md)).

## 한국어

- `meshloom`, `simcase`: **3D 문서를 부피가 없는 사면체 위에서 풀지 않습니다.** 변의 1–12 %만큼 떨어진 두 원기둥 사이에 그런 사면체가 남았습니다. 요소 크기에 따라 탄성 문서가 "elasticity needs nondegenerate tetrahedra"로 거부되거나 말없이 풀렸습니다. `generate3d(..., remove_flats=True)`가 이를 바꾸어 넣고, 3D 문서가 이 길을 씁니다. 바꾸지 못한 것이나 그런 사면체가 든 저장된 메시는 자리를 대고 거부합니다(`E-MESH-FLAT`). 그런 사면체가 있던 문서만 메시가 달라지고, 나머지 메시는 비트까지 같습니다([부피가 없는 사면체](packages/meshloom/overview.md)).
