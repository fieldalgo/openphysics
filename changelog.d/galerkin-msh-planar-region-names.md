# Fixed

## English

- `galerkin`: **`read_msh` refuses a planar file whose two physical surfaces share a name.** Such a file read silently as `region_names` `['a', 'a']`, while Gmsh 4.15.2 re-saving it keeps the name on the first group only (`read_msh` then gave `['a', '6']`) and gmshio puts the second group's triangles in region -1. It now raises `GmshFormatError` (still a `ValueError`) naming the path and both tags, as for two physical volumes with one name; an unnamed surface is called by its tag number. Files whose surfaces have their own names read as before. [galerkin](docs/packages/galerkin/overview.md)

## 한국어

- `galerkin`: **물리 표면 두 개가 이름을 함께 쓰는 평면 파일을 `read_msh`가 거부합니다.** 이런 파일은 `region_names` `['a', 'a']`로 조용히 읽혔지만, Gmsh 4.15.2가 다시 저장하면 첫 그룹에만 이름이 남고(그러면 `read_msh`는 `['a', '6']`을 줬습니다) gmshio는 둘째 그룹의 삼각형을 영역 -1에 넣습니다. 이제 이름이 같은 물리 체적 두 개와 마찬가지로 경로와 두 태그를 밝히는 `GmshFormatError`(여전히 `ValueError`)를 냅니다. 이름 없는 표면은 태그 번호로 부릅니다. 표면마다 이름이 다른 파일은 전과 같이 읽습니다. [galerkin](packages/galerkin/overview.md)
