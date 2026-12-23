# Fixed

## English

- Studio CAD: **a flat tetrahedron that lies on a tilted face no longer refuses the mesh.** The clean-up of tetrahedra without volume may not change an edge on a face, so it could not remove one whose diagonal is such an edge. It now adds one node inside the part there instead. A drawn plate of 84 × 84 × 3 mm at 45° that was refused at 14 mm now meshes; the other 49 of 50 plates and sizes tried already did. Faces, contacts, the floor of 10⁻¹² and every check stay as they were, and a mesh that passes is not touched. [Version 9 section 7](docs/packages/simcase/cad_document_v9.md).

## 한국어

- Studio CAD: **기울어진 면 위에 놓인 납작한 사면체 때문에 메시가 거부되지 않습니다.** 부피 없는 사면체의 정리는 면 위의 변을 바꾸지 못하므로, 대각선이 그런 변인 사면체를 없애지 못했습니다. 이제 그 자리에서는 부품 안쪽에 절점 하나를 넣습니다. 14 mm에서 거부되던 45° 판(84 × 84 × 3 mm)이 이제 메시되고, 시험한 판과 크기 50가지 가운데 나머지 49가지는 전에도 됐습니다. 면, 접촉, 10⁻¹² 하한, 모든 검사는 그대로이고, 통과하는 메시는 건드리지 않습니다. [버전 9 7절](packages/simcase/cad_document_v9.md).
