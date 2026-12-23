# Changed

## English

- Studio CAD: **the mesh can be prepared for second-order elements with curved edges.** Where two triangles of a round face are faces of one tetrahedron, following the face with their edges can fold that tetrahedron flat, at any element size, and no place of the nodes inside helps. Where the worker's mesh reply gives the points of the round faces' edges (`edge_points`, not sent yet), the server now measures how far the two curved triangles open, and gives each such tetrahedron one node inside the body. Faces, contacts and the mesher's own nodes stay as they are. The mesh statistics count it as `curved_split`. Without those points every mesh is the same to the byte. [CAD document version 16](docs/packages/simcase/cad_document_v16.md)

## 한국어

- Studio CAD: **변이 휘어진 2차 요소를 쓸 수 있게 메시를 준비합니다.** 둥근 면의 삼각형 둘이 한 사면체의 면이면, 변을 둥근 면에 맞춰 옮길 때 그 사면체가 납작하게 접힐 수 있습니다. 요소를 작게 해도 그렇고, 안쪽 점을 옮겨도 낫지 않습니다. 작업기의 메시 응답에 둥근 면의 변마다 점(`edge_points`, 아직 보내지 않음)이 있으면, 이제 서버가 휘어진 두 삼각형이 얼마나 벌어지는지 재고 그런 사면체마다 몸체 안에 점을 하나 넣습니다. 면, 접촉, 메셔가 놓은 점은 그대로입니다. 메시 통계에는 `curved_split`으로 셉니다. 이 점들이 없으면 모든 메시가 바이트까지 같습니다. [CAD 문서 버전 16](packages/simcase/cad_document_v16.md)
