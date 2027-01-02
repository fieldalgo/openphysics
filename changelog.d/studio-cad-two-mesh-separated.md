# Fixed

## English

- `simcase` Studio CAD: a Joule or thermo-structural run on two meshes with a separated pair now opens when the study's second mesh (`electric_mesh` or `heat_mesh`) parts the pair. That mesh's field holds the nodes after the split at the pair, more than the count of the mesh as built, and Studio refused the record because it asked for exactly that count; it now asks for at least as many, as the server writes them. [Studio workspace guide](docs/packages/simcase/workspace.md).

## 한국어

- `simcase` Studio CAD: 분리 쌍이 있는 두 메시 위의 줄 또는 열-구조 실행에서 스터디의 두 번째 메시(`electric_mesh` 또는 `heat_mesh`)가 그 쌍을 떼어 놓아도 이제 열립니다. 그 메시의 필드는 쌍에서 절점을 나눈 뒤의 절점을 담아 만든 메시의 절점 수보다 많은데, Studio가 정확히 그 수를 요구해 기록을 거부했습니다. 이제 서버가 쓰는 대로 그 수 이상을 요구합니다. [Studio 작업 공간 안내](packages/simcase/workspace.md).
