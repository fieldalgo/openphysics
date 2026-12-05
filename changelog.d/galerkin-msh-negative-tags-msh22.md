# Fixed

## English

- `galerkin`: **`read_msh` refuses a group whose negative tag lost its sign in a Gmsh `msh22` save.** Gmsh 4.15.2 saving a file with a negative physical tag as `msh22` keeps `-1 "x0"` in `$PhysicalNames` but writes tag 1 on each element and reverses its nodes, so `read_msh` named the group `"1"` and its faces came back wound the other way. A file whose group `t` has no name while `-t` has one now raises `GmshFormatError` (still a `ValueError`) naming the path and both tags. Negative tags written by `write_msh`, and kept by an `msh41` save, read back as before; the code no longer says Gmsh keeps them in every format. [galerkin](docs/packages/galerkin/overview.md)

## 한국어

- `galerkin`: **Gmsh `msh22` 저장에서 음수 태그의 부호를 잃은 그룹을 `read_msh`가 거부합니다.** Gmsh 4.15.2는 음수 물리 태그가 있는 파일을 `msh22`로 저장할 때 `$PhysicalNames`에는 `-1 "x0"`을 남기지만 요소마다 태그 1을 쓰고 절점 순서를 뒤집습니다. 그래서 `read_msh`는 그룹을 `"1"`로 부르고 면 방향도 반대로 돌려줬습니다. 이제 그룹 `t`에 이름이 없는데 `-t`에 이름이 있는 파일은 경로와 두 태그를 밝히는 `GmshFormatError`(여전히 `ValueError`)를 냅니다. `write_msh`가 쓴 음수 태그와 `msh41` 저장이 보존한 음수 태그는 전과 같이 읽힙니다. 코드 설명도 더 이상 Gmsh가 모든 형식에서 음수 태그를 보존한다고 하지 않습니다. [galerkin](packages/galerkin/overview.md)
