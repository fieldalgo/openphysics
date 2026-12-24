# Added

## English

- `simcase` Studio: **a mesh size condition too small for its curved faces is named in the triangle-limit refusal**: when the CAD worker refuses before sampling (`CAD_MESH_UNSUPPORTED` `triangles` with `conditions`), Studio names those conditions, says the faces need at least N triangles, and asks for a larger size on them, since the run's size and curve tolerance do not change it. [Workspace](docs/packages/simcase/workspace.md).

## 한국어

- `simcase` Studio: **곡면에 비해 너무 작은 메시 크기 조건을 삼각형 한도 거부가 이름으로 듭니다**: CAD 작업기가 샘플링 전에 거부하면(`CAD_MESH_UNSUPPORTED` `triangles`, `conditions` 포함) Studio는 그 조건을 들고, 그 면에 삼각형이 적어도 N개 필요하다고 말하며, 실행의 크기와 곡선 허용오차로는 바뀌지 않으므로 그 조건의 크기를 키우라고 합니다. [작업 공간](packages/simcase/workspace.md).
