# Changed

## English

- `galerkin`: **3D hyperelastic solves factor faster and in less memory.** On all but small and slender meshes the Newton tangents are factored with diagonal pivots in a nested-dissection order made once from the node positions: one load step of a block with 11,000 nodes went from 33 to 12 s and from 0.95 to 0.78 GB. Results change by rounding, at most `8e-13` of the largest value in the compared cases, with the same load steps and Newton iterations. A factor that fails its pivot test or check solve is made again as before. [Hyperelasticity](docs/packages/galerkin/hyperelasticity3d.md).

## 한국어

- `galerkin`: **3D 초탄성 풀이가 더 빨리, 더 적은 메모리로 분해됩니다.** 작거나 가늘지 않은 메시에서 Newton 접선을 절점 위치로 한 번 만든 중첩 분할 순서와 대각 피벗으로 분해합니다. 절점 11,000개인 블록의 하중 한 단계가 33초에서 12초로, 0.95 GB에서 0.78 GB로 줄었습니다. 결과는 반올림만큼 바뀝니다. 견준 경우에서 가장 큰 값의 `8e-13` 이하이고, 하중 단계와 Newton 반복은 같습니다. 피벗 검사나 확인 풀이에서 떨어진 분해는 이전 방식으로 다시 합니다. [초탄성](packages/galerkin/hyperelasticity3d.md).
