# Changed

## English

- `galerkin`: **`from_mesher` names the tags of tagged faces that are not exterior faces.** The refusal "N tagged faces are not exterior faces" said how many faces and showed three, but not which `boundary_faces` tag held them. The same `MeshCheckError`, raised in the same cases, now ends that line with the tags, sorted, the first five and a count of the rest. `Mesh3D.check()` itself is unchanged. [3D mesh format](docs/packages/galerkin/mesh3d_format.md).

## 한국어

- `galerkin`: **`from_mesher`가 외부 면이 아닌 태그된 면의 태그를 밝힙니다.** "N tagged faces are not exterior faces" 거부는 면 개수와 예시 세 개만 보여 주고 어느 `boundary_faces` 태그에 있는지는 밝히지 않았습니다. 같은 경우에 던지는 같은 `MeshCheckError`가 이제 그 줄 끝에 태그를 정렬해서 처음 다섯 개와 나머지 개수로 붙입니다. `Mesh3D.check()` 자체는 그대로입니다. [3D 메시 형식](packages/galerkin/mesh3d_format.md).
