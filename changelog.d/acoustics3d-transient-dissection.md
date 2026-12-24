# Changed

## English

- `galerkin`: **3D transient acoustic solves factor faster and in about half the memory.** On all but small and slender meshes the step matrix is factored with diagonal pivots in a nested-dissection order made from the node positions: 100 steps on 42,315 nodes went from 25 to 7.5 s and from 0.97 to 0.49 GB. Results change by rounding, at most `2.1e-12` of the largest pressure in the compared cases. A factor that fails its pivot test or check solve is made again as before. [3D acoustics](docs/packages/galerkin/acoustics3d.md).

## 한국어

- `galerkin`: **3D 과도 음향 풀이가 더 빨리, 절반쯤의 메모리로 분해됩니다.** 작거나 가늘지 않은 메시에서 걸음 행렬을 절점 위치로 만든 중첩 분할 순서와 대각 피벗으로 분해합니다. 절점 42,315개에서 100걸음이 25초에서 7.5초로, 0.97 GB에서 0.49 GB로 줄었습니다. 결과는 반올림만큼 바뀌며, 견준 경우에서 가장 큰 음압의 `2.1e-12` 이하입니다. 피벗 검사나 확인 풀이에서 떨어진 분해는 이전 방식으로 다시 합니다. [3D 음향](packages/galerkin/acoustics3d.md).
