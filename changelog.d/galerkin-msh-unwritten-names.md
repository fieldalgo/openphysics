# Fixed

## English

- `galerkin`: **`write_msh` refuses a boundary name or region that `read_msh` would not give back.** `read_msh`, like gmshio, builds boundary tags and regions from elements, and these names reached the file with none: a name of `mesh.boundary` left out of `physical` was not written at all; a name of `physical` the mesh does not have, a boundary whose edge list is empty or missing, a solid boundary whose node set covers no exterior face (or only faces an earlier name took) and a region without cells were written as empty physical groups. Each vanished on reading without an error. `write_msh` now raises `ValueError` for each before it opens the file, naming the boundary or region. Valid meshes are written byte for byte as before. [galerkin](docs/packages/galerkin/overview.md)

## 한국어

- `galerkin`: **`write_msh`가 `read_msh`에서 돌아오지 않을 경계 이름과 영역을 거부합니다.** `read_msh`는 gmshio처럼 요소에서 경계 태그와 영역을 만드는데, 다음 이름들은 요소 없이 파일에 닿았습니다. `physical`에서 빠진 `mesh.boundary` 이름은 아예 쓰이지 않았고, 메시에 없는 `physical` 이름, 변 목록이 비었거나 없는 경계, 절점 집합이 외부 면을 하나도 덮지 않는(또는 앞선 이름이 가져간 면만 덮는) 입체 경계, 셀이 없는 영역은 빈 물리 그룹으로 쓰였습니다. 모두 오류 없이 읽을 때 사라졌습니다. 이제 `write_msh`가 파일을 열기 전에 경계나 영역을 밝혀 `ValueError`를 냅니다. 올바른 메시는 바이트 단위로 전과 같이 씁니다. [galerkin](packages/galerkin/overview.md)
