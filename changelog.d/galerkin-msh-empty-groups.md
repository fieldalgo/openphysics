# Changed

## English

- `galerkin`: **`read_msh` keeps a named physical group without elements, as gmshio does.** Gmsh 4.15.2 writes such a group for an empty group of a `.geo` (`Physical Curve("x") = {};`), in msh22 and msh41. `gmshio.to_fem2d`/`to_fem3d` keep it as an empty boundary group or a region without cells, but `read_msh` dropped it, so the two readers disagreed on the same file and a condition naming the group failed later with a `KeyError`. It now comes back as `boundary_edges[name]` of shape (0, 2) or `tagged_faces[name]` of shape (0, 3) with an empty `boundary[name]`, or as a `region_names` entry with no cells, in tag order. A region without cells is a region: a material map must give it a value. An empty group whose name a group with elements already has adds nothing; `write_msh` still refuses to write a group without elements. [galerkin](docs/packages/galerkin/overview.md)

## 한국어

- `galerkin`: **`read_msh`가 요소 없는 이름 있는 물리 그룹을 gmshio처럼 유지합니다.** Gmsh 4.15.2는 `.geo`의 빈 그룹(`Physical Curve("x") = {};`)을 msh22와 msh41 모두에 그런 그룹으로 씁니다. `gmshio.to_fem2d`/`to_fem3d`는 이를 빈 경계 그룹이나 셀 없는 영역으로 유지하지만 `read_msh`는 버렸습니다. 그래서 두 리더가 같은 파일을 달리 읽었고, 그 그룹을 가리키는 조건은 나중에 `KeyError`로 실패했습니다. 이제 형태 (0, 2)의 `boundary_edges[name]`이나 형태 (0, 3)의 `tagged_faces[name]`과 빈 `boundary[name]`, 또는 셀 없는 `region_names` 항목으로 태그 순서대로 돌아옵니다. 셀 없는 영역도 영역이므로 재료 맵은 그 값도 줘야 합니다. 요소가 있는 그룹이 이미 쓰는 이름의 빈 그룹은 아무것도 더하지 않으며, `write_msh`는 요소 없는 그룹을 여전히 쓰지 않습니다. [galerkin](packages/galerkin/overview.md)
