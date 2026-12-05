# Fixed

## English

- `galerkin`: **a `write_msh` file keeps its boundary groups and regions apart after Gmsh saves it again.** `write_msh` put every element in elementary entity 1, and Gmsh keeps physical groups per entity, so a re-save gave that entity every group of its dimension. Measured with Gmsh 4.15.2 on a six-sided box: after `msh41`, `read_msh` kept one boundary name of six and gmshio gave all six names all 64 boundary faces; after `msh22`, each name read back all 64 faces instead of its own 8 or 12, and a two-region planar mesh had every triangle twice. Each physical group now gets its own entity, numbered from 1 per dimension in the order the groups are written. This changes the bytes of every file with more than one group in a dimension (the fifth field of the element lines); files with one boundary group and one cell group are unchanged, and `read_msh` returns the same arrays for old and new files. Gmsh does not save a triangle outside every region (region -1), so such a file is refused after a re-save rather than read with wrong groups. [galerkin](docs/packages/galerkin/overview.md)

## 한국어

- `galerkin`: **`write_msh` 파일을 Gmsh가 다시 저장해도 경계 그룹과 영역이 섞이지 않습니다.** `write_msh`는 모든 요소를 elementary 엔티티 1에 넣었고, Gmsh는 물리 그룹을 엔티티 단위로 두므로 다시 저장하면 그 엔티티가 같은 차원의 모든 그룹을 가졌습니다. Gmsh 4.15.2로 면 여섯 개짜리 상자를 잰 결과, `msh41`로 저장한 뒤 `read_msh`는 경계 이름 여섯 개 중 하나만 남겼고 gmshio는 여섯 이름 모두에 경계 면 64개 전부를 주었습니다. `msh22`로 저장한 뒤에는 이름마다 제 면 8개나 12개 대신 64개를 모두 읽었고, 영역이 두 개인 평면 메시는 삼각형이 모두 두 번씩 들어 있었습니다. 이제 물리 그룹마다 엔티티를 따로 주고, 차원마다 쓰는 순서대로 1부터 번호를 붙입니다. 그래서 한 차원에 그룹이 둘 이상인 파일은 모두 바이트가 바뀝니다(요소 줄의 다섯째 필드). 경계 그룹과 셀 그룹이 하나씩인 파일은 그대로이고, `read_msh`는 이전 파일과 새 파일에서 같은 배열을 돌려줍니다. Gmsh는 어느 영역에도 속하지 않은 삼각형(영역 -1)을 저장하지 않으므로, 그런 파일은 다시 저장한 뒤 틀린 그룹으로 읽히지 않고 거부됩니다. [galerkin](packages/galerkin/overview.md)
