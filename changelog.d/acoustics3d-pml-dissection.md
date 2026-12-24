# Changed

## English

- `galerkin`: **3D acoustic solves with a perfectly matched layer factor faster and in less memory.** Their complex-symmetric matrix is factored with diagonal pivots in a nested-dissection order made from the mesh positions. On a second-order box with 24,264 unknowns the factorization went from 30.5 to 2.6 s and the factor from 38 to 13 million entries. Results change by rounding (within `1e-10` of the largest pressure in the tested cases). Each solve takes one step of iterative refinement. A factor that fails its pivot test or check solve is made again with the previous ordering and pivoting. Solves without a layer are bit-identical. [3D acoustics](docs/packages/galerkin/acoustics3d.md).

## 한국어

- `galerkin`: **완전 정합층을 쓰는 3D 음향 풀이가 더 빨리, 더 적은 메모리로 분해됩니다.** 복소 대칭 행렬을 메시 위치로 만든 중첩 분할 순서와 대각 피벗으로 분해합니다. 미지수 24,264개인 2차 상자에서 분해가 30.5초에서 2.6초로, 인자가 3,800만에서 1,300만 성분으로 줄었습니다. 결과는 반올림만큼 바뀝니다(시험한 사례에서 최대 음압의 `1e-10` 안). 풀이마다 반복 정제를 한 번 합니다. 피벗 검사나 확인 풀이에서 떨어진 분해는 이전 순서와 피벗으로 다시 합니다. 층이 없는 풀이는 비트까지 같습니다. [3D 음향](packages/galerkin/acoustics3d.md).
