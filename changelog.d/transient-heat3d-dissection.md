# Changed

## English

- `galerkin`: **3D transient heat solves on large meshes factor faster and in less memory.** The step matrix of a solve without thermal contact is factored in a nested-dissection order made once from the node positions, from about 500 cells in the section of the mesh on: 100 steps on 42,315 nodes went from 17 to 10 s and from 0.82 to 0.70 GB. Temperatures change by rounding, at most `1e-15` of the largest in the compared cases; smaller and slender meshes keep their bits. [Transient heat](docs/packages/galerkin/transient_heat3d.md).

## 한국어

- `galerkin`: **큰 메시의 3D 과도 열 풀이가 더 빨리, 더 적은 메모리로 분해됩니다.** 열 접촉이 없는 풀이의 구간 행렬을, 메시의 단면이 약 500칸 이상이면 절점 위치로 한 번 만든 중첩 분할 순서로 분해합니다. 절점 42,315개에서 100구간이 17초에서 10초로, 0.82 GB에서 0.70 GB로 줄었습니다. 온도는 반올림만큼 바뀌며, 견준 경우에서 가장 큰 온도의 `1e-15` 이하입니다. 더 작거나 가는 메시는 비트가 그대로입니다. [과도 열](packages/galerkin/transient_heat3d.md).
