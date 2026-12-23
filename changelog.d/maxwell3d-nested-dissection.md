# Changed

## English

- `galerkin`: **3D Maxwell solves with second-order elements or a perfectly matched layer factor faster and in less memory.** Their symmetric factor now eliminates the unknowns in a nested-dissection order made from the mesh positions, in place of SuperLU's minimum degree. On a waveguide with 149,264 second-order unknowns, one solve went from 201 to 54 s and its peak memory from 8.6 to 4.6 GB. The element matrices are also computed from one table of the basis functions. Results change by rounding: scattering parameters and fields agree to relative `1e-11` in the compared cases. The pivot test, the check solve and the fall-back to partial pivoting are unchanged, and first-order solves without a layer are bit-identical. [3D Maxwell](docs/packages/galerkin/maxwell3d.md).

## 한국어

- `galerkin`: **2차 요소나 완전 정합층을 쓰는 3D Maxwell 풀이가 더 빨리, 더 적은 메모리로 분해됩니다.** 대칭 분해가 SuperLU의 최소 차수 대신, 메시 위치로 만든 중첩 분할 순서로 미지수를 소거합니다. 2차 미지수 149,264개인 도파관에서 풀이 하나가 201초에서 54초로, 최고 메모리가 8.6 GB에서 4.6 GB로 줄었습니다. 요소 행렬도 기저 함수 표 하나로 계산합니다. 결과는 반올림만큼 바뀝니다. 비교한 사례에서 산란 계수와 장이 상대 `1e-11` 안으로 같습니다. 피벗 검사, 확인 풀이, 부분 피벗으로 돌아가는 길은 그대로이고, 층이 없는 1차 풀이는 비트까지 같습니다. [3D Maxwell](packages/galerkin/maxwell3d.md).
