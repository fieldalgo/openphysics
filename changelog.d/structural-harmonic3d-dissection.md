# Changed

## English

- `galerkin`: **3D structural harmonic solves factor faster and in less memory.** On all but small and slender meshes the matrix of each frequency is factored in a nested-dissection order made once from the node positions, with one step of iterative refinement: one frequency on 11,000 nodes went from 18 to 6.7 s and from 1.19 to 0.83 GB. Results change by rounding, at most `7e-13` on compact solids and up to `4.5e-7` on thin plates, where the previous solutions are no more accurate. The refusals at a natural frequency are unchanged in the compared cases. [Structural harmonics](docs/packages/galerkin/structural_harmonic3d.md).

## 한국어

- `galerkin`: **3D 구조 조화 풀이가 더 빨리, 더 적은 메모리로 분해됩니다.** 작거나 가늘지 않은 메시에서 진동수마다 행렬을 절점 위치로 한 번 만든 중첩 분할 순서로 분해하고 반복 정제를 한 번 합니다. 절점 11,000개에서 진동수 하나가 18초에서 6.7초로, 1.19 GB에서 0.83 GB로 줄었습니다. 결과는 반올림만큼 바뀝니다. 뭉툭한 고체에서 `7e-13` 이하이고, 이전 풀이도 그만큼 부정확한 얇은 판에서는 `4.5e-7`까지입니다. 고유진동수에서의 거부는 견준 경우에서 그대로입니다. [구조 조화](packages/galerkin/structural_harmonic3d.md).
