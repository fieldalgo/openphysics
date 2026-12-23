# Changed

## English

- Studio CAD: **a mesh prepared for curved second-order elements no longer keeps the thin tetrahedra that curved edges turn over.** Where the worker gives `edge_points`, tetrahedra with a dihedral angle below 10 degrees, and those that an arc among their own edges would turn over, are worked on from inside: an inner edge is removed or gets a point. Faces, contacts and the mesher's own points stay. The mesh statistics count it as `curved_thickened`. Without `edge_points` every mesh is the same to the byte. [CAD document version 16](docs/packages/simcase/cad_document_v16.md)
- `meshloom`: **`unfold` and `thicken` prepare a finished mesh for ten-node tetrahedra with curved edges.** `unfold` cuts anew the triangles of flat faces that fold beside an arc; `thicken` works on thin tetrahedra from inside. The cure of such flat-face triangles in Studio CAD now runs in the compiled kernel, with the same result to the last bit and 5 to 80 times faster. [Meshes for curved second-order elements](docs/packages/meshloom/overview.md#meshes-for-curved-second-order-elements)

## 한국어

- Studio CAD: **휘어진 2차 요소에 맞춘 메시에 휘어진 모서리 때문에 뒤집히는 얇은 사면체가 남지 않습니다.** 작업기가 `edge_points`를 주면, 이면각이 10도보다 작은 사면체와 제 모서리 가운데 하나인 원호 때문에 뒤집힐 사면체를 안쪽에서 고칩니다. 안쪽 모서리를 없애거나 그 위에 점을 더합니다. 면, 접촉, 메셔가 놓은 점은 그대로입니다. 메시 통계에는 `curved_thickened`로 셉니다. `edge_points`가 없으면 모든 메시가 바이트까지 같습니다. [CAD 문서 버전 16](packages/simcase/cad_document_v16.md)
- `meshloom`: **`unfold`와 `thicken`이 완성된 메시를 모서리가 휘어진 10절점 사면체에 맞춥니다.** `unfold`는 원호 옆에서 접히는 평면의 삼각형을 다시 자르고, `thicken`은 얇은 사면체를 안쪽에서 고칩니다. Studio CAD가 그런 평면 삼각형을 고치는 일은 이제 컴파일된 커널에서 돌며, 결과는 마지막 비트까지 같고 5~80배 빠릅니다. [휘어진 2차 요소를 위한 메시](packages/meshloom/overview.md#휘어진-2차-요소를-위한-메시)
