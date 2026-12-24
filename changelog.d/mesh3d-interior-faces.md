# Added

## English

- `galerkin.Mesh3D(..., interior_faces={name: (F, 3)})`: named faces inside a tetrahedral mesh, such as a thin plate, also inside one region. `check` verifies that each lies between two tetrahedra and is named once. Copies, `QuadraticMesh3D`, adaptive refinement, `mirror_octant_cell`, `region_submesh_3d` and `simcase.mesh3d_to_arrays` keep them; `write_msh` refuses them, since `read_msh` cannot read them back.

## 한국어

- `galerkin.Mesh3D(..., interior_faces={이름: (F, 3)})`: 얇은 판처럼 사면체 메시 안쪽에 있는 면의 이름. 한 영역 안의 면도 됩니다. `check`는 면마다 사면체 두 개 사이에 있고 한 번만 이름을 갖는지 확인합니다. 사본, `QuadraticMesh3D`, 적응 세분, `mirror_octant_cell`, `region_submesh_3d`, `simcase.mesh3d_to_arrays`는 이를 유지합니다. `write_msh`는 `read_msh`가 다시 읽지 못하므로 거부합니다.
