# Changed

## English

- `simcase`: **the solve's memory refusals say that the limit follows this computer's memory.** With the default memory limit of one solve now three quarters of the computer's memory (of its container's limit where that is smaller), the memory refusals (`CAD_MESH_LIMIT` `memory`, `CAD_RESULT_LIMIT` `memory`) keep their limit and advice and add that the limit follows this computer's memory and that the Studio server's setting `OPENPHYSICS_CAD_MEMORY_LIMIT_MB` changes it. The workspace guide no longer gives 8,192 MB as the default. [Workspace guide](docs/packages/simcase/workspace.md).

## 한국어

- `simcase`: **풀이의 메모리 거부가 한도가 이 컴퓨터의 메모리를 따른다고 알립니다.** 풀이 하나의 기본 메모리 한도가 이제 컴퓨터 메모리(컨테이너의 한도가 더 작으면 그 한도)의 4분의 3이므로, 메모리 거부(`CAD_MESH_LIMIT` `memory`, `CAD_RESULT_LIMIT` `memory`)는 한도와 권고를 그대로 두고, 한도가 이 컴퓨터의 메모리를 따르며 Studio 서버의 설정 `OPENPHYSICS_CAD_MEMORY_LIMIT_MB`로 바꿀 수 있다고 더합니다. 작업 공간 안내는 더 이상 8,192 MB를 기본값으로 적지 않습니다. [작업 공간 안내](packages/simcase/workspace.md).
