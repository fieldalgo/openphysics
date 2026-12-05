# Fixed

## English

- `galerkin`: **`read_msh` names the file when two physical volumes share a name.** Such a file failed in `Mesh3D` with `ValueError("region_names must be unique strings")`, which says neither the file nor the tags. It now raises `GmshFormatError` (still a `ValueError`) naming the path and both tags, as it does for two boundary groups with one name; an unnamed volume is called by its tag number. Files whose volumes have their own names read as before. [galerkin](docs/packages/galerkin/overview.md)

## 한국어

- `galerkin`: **물리 체적 두 개가 이름을 함께 쓰면 `read_msh`가 파일을 밝힙니다.** 이런 파일은 `Mesh3D`에서 파일도 태그도 밝히지 않는 `ValueError("region_names must be unique strings")`로 실패했습니다. 이제 이름이 같은 경계 그룹 두 개와 마찬가지로 경로와 두 태그를 밝히는 `GmshFormatError`(여전히 `ValueError`)를 냅니다. 이름 없는 체적은 태그 번호로 부릅니다. 체적마다 이름이 다른 파일은 전과 같이 읽습니다. [galerkin](packages/galerkin/overview.md)
