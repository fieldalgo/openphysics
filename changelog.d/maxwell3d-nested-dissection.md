# Changed

## English

- `galerkin`: **direct 3D Maxwell solves factor faster and in less memory.** The solves of `maxwell3d` and `radiation3d`, of both orders and with or without a perfectly matched layer, now use a symmetric factor that eliminates the unknowns in a nested-dissection order made from the mesh positions, in place of SuperLU's minimum degree. On a waveguide with 149,264 second-order unknowns, one solve went from 201 to 54 s and its peak memory from 8.6 to 4.6 GB. The element matrices are also computed from one table of the basis functions. Results change by rounding: scattering parameters and fields agree to relative `1e-11` in the compared cases. First-order solves without a layer were promised bit for bit before; they now agree within the registered `1e-10` (largest measured difference `1.7e-13`). A factor that fails the pivot test or the check solve is made again with partial pivoting. [3D Maxwell](docs/packages/galerkin/maxwell3d.md).

## 한국어

- `galerkin`: **3D Maxwell의 직접 풀이가 더 빨리, 더 적은 메모리로 분해됩니다.** `maxwell3d`와 `radiation3d`의 풀이가 차수와 완전 정합층의 유무에 상관없이 대칭 분해를 쓰고, SuperLU의 최소 차수 대신 메시 위치로 만든 중첩 분할 순서로 미지수를 소거합니다. 2차 미지수 149,264개인 도파관에서 풀이 하나가 201초에서 54초로, 최고 메모리가 8.6 GB에서 4.6 GB로 줄었습니다. 요소 행렬도 기저 함수 표 하나로 계산합니다. 결과는 반올림만큼 바뀝니다. 비교한 사례에서 산란 계수와 장이 상대 `1e-11` 안으로 같습니다. 층이 없는 1차 풀이는 이전에 비트까지 유지한다고 했지만, 이제 등록한 `1e-10` 안에서 같습니다(잰 최대 차 `1.7e-13`). 피벗 검사나 확인 풀이에서 떨어진 분해는 부분 피벗으로 다시 합니다. [3D Maxwell](packages/galerkin/maxwell3d.md).
