# Fixed

## English

- `gmshio`: **`to_fem3d` keeps surface groups that lie inside the mesh off the boundary.** A physical surface whose every triangle is shared by two tetrahedra, such as an interface between two volumes or the `"a|b"` groups of `meshine.write_msh(..., interfaces=True)`, now goes to the new field `FemMesh3D.interior_faces` instead of `boundary_faces` and `boundary_nodes`. Before, every surface group was boundary, so such a file always failed `galerkin.from_mesher`'s exterior-face check; it now passes with the same boundary as the file written without interfaces. A group with at least one exterior triangle stays a boundary group, and a mesh without interior groups converts exactly as before, with an empty `interior_faces`. Classifying the faces adds about 0.1 s for 384,000 tetrahedra. [gmshio](docs/packages/gmshio/overview.md#usage)

## 한국어

- `gmshio`: **`to_fem3d`가 메시 안에 있는 surface 그룹을 경계에서 뺍니다.** 모든 삼각형이 두 사면체에 공유되는 physical surface, 예를 들어 두 부피 사이의 인터페이스나 `meshine.write_msh(..., interfaces=True)`의 `"a|b"` 그룹은 이제 `boundary_faces`와 `boundary_nodes`가 아니라 새 필드 `FemMesh3D.interior_faces`로 갑니다. 전에는 모든 surface 그룹이 경계여서 그런 파일은 늘 `galerkin.from_mesher`의 외부 면 검사에서 실패했습니다. 이제는 인터페이스 없이 쓴 파일과 같은 경계로 통과합니다. 외부 삼각형이 하나라도 있는 그룹은 경계 그룹으로 남고, 내부 그룹이 없는 메시는 전과 똑같이 변환되며 `interior_faces`는 비어 있습니다. 면 분류는 사면체 384,000개에 약 0.1초를 더합니다. [gmshio](packages/gmshio/overview.md#사용법)
