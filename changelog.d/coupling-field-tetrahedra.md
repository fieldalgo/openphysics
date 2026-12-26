# Added

## English

- `galerkin`: **a coupling `Field` takes a tetrahedral mesh.** `galerkin.coupling.Field`, `MeshSignature` and
  `transfer` accept a `galerkin.mesh3d.Mesh3D` of linear tetrahedra as they accept a triangle mesh: node values
  (N,) or one value per tetrahedron (M,), the same exact comparison of nodes, connectivity and regions, and the
  identity on the same mesh. A signature holds the tetrahedra in a new field `tets`. Nothing changes on
  triangles: a triangle field given a tetrahedral mesh is refused with the words it had, and the element
  inputs of the triangle solvers (`ElementHeatSource`, `ElementConductivity`, `ElementPermittivity`) refuse a
  tetrahedral mesh as before. Quadratic, curved and hexahedral 3D meshes are refused
  ([coupling layer](docs/packages/galerkin/coupling.md#mesh-contract)).

## 한국어

- `galerkin`: **연성 `Field`가 사면체 메시를 받습니다.** `galerkin.coupling.Field`, `MeshSignature`,
  `transfer`가 선형 사면체의 `galerkin.mesh3d.Mesh3D`를 삼각형 메시처럼 받습니다. 절점 값 (N,)이나
  사면체마다 값 하나 (M,), 절점·연결·영역의 같은 정확 비교, 같은 메시에서의 항등 전달입니다. signature는
  사면체를 새 필드 `tets`에 담습니다. 삼각형 쪽은 바뀌지 않습니다. 삼각형 field에 사면체 메시를 주면 전과
  같은 문구로 거부하고, 삼각형 solver의 요소 입력(`ElementHeatSource`, `ElementConductivity`,
  `ElementPermittivity`)도 전처럼 사면체 메시를 거부합니다. 2차, 곡선, 육면체 3D 메시는 거부합니다
  ([연성 층](packages/galerkin/coupling.md#메시-계약)).
