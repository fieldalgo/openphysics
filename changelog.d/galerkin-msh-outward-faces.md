# Fixed

## English

- `galerkin`: **`write_msh` winds the boundary triangles of a tetrahedral mesh outward, so the mesh `read_msh` returns passes `Mesh3D.check()`.** It wrote the sorted node triples of `boundary_faces()`, so about half of the faces pointed into the mesh: measured on `box_mesh(1, 1, 1, 2, 2, 2)`, `check()` reported 24 of 48 tagged faces wound inward after `read_msh`, and the same 24 after Gmsh 4.15.2 saved the file as `msh41` or `msh22` (`gmshio.to_fem3d` kept them too); after the fix, 0 in every case. The faces are now those of `outward_boundary_faces()`, in the same order, so only the node order inside the triangle lines changes (24 of 48 lines on that box); node, tetrahedron and group lines keep their bytes. No stored fixture or reference record is written by this function. Planar files are unchanged: boundary edges are written as `mesh.boundary_edges` holds them. [galerkin](docs/packages/galerkin/overview.md)

## 한국어

- `galerkin`: **`write_msh`가 사면체 메시의 경계 삼각형을 바깥쪽으로 감아 쓰므로, `read_msh`가 돌려주는 메시가 `Mesh3D.check()`를 통과합니다.** 전에는 `boundary_faces()`의 정렬한 절점 세 쌍을 써서 면의 절반쯤이 메시 안쪽을 향했습니다. `box_mesh(1, 1, 1, 2, 2, 2)`에서 재면, `read_msh` 뒤 `check()`가 태그된 면 48개 중 24개를 안쪽으로 감겼다고 보고했고, Gmsh 4.15.2가 파일을 `msh41`이나 `msh22`로 다시 저장한 뒤에도 같은 24개였습니다(`gmshio.to_fem3d`도 그대로 가졌습니다). 고친 뒤에는 모든 경우 0개입니다. 이제 `outward_boundary_faces()`의 면을 같은 순서로 쓰므로 삼각형 줄 안의 절점 순서만 바뀌고(이 상자에서 48줄 중 24줄), 절점·사면체·그룹 줄의 바이트는 그대로입니다. 이 함수가 쓴 저장 픽스처나 기준 기록은 없습니다. 평면 파일은 그대로이며, 경계 변은 `mesh.boundary_edges`에 든 그대로 씁니다. [galerkin](packages/galerkin/overview.md)
