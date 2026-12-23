# Changed

## English

- `galerkin`: **direct 3D time-harmonic eddy-current solves factor faster and into smaller factors.** On all but small, thin and slender meshes the complex-symmetric cotree block is factored in a nested-dissection order made from the edge midpoints: for 102,731 unknowns in a cube, 23 s instead of 136 s and 60 million entries instead of 145. Results change by rounding, at most `5.8e-11` of the largest value in the tests except a near-static conductor around a void (`3.5e-9` in the flux density), where the new potential is the closer of the two to an iteratively refined one. A factor that fails its pivot test or check solve is made again as before. Small, thin and slender meshes keep the previous factor and the same bits. [3D eddy currents](docs/packages/galerkin/eddy_current_3d.md).

## 한국어

- `galerkin`: **3D 시간 조화 와전류의 직접 풀이가 더 빨리, 더 작은 인자로 분해됩니다.** 작거나 얇거나 가는 메시가 아니면 복소 대칭인 코트리 블록을 모서리 중점으로 만든 중첩 분할 순서로 분해합니다. 정육면체의 미지수 102,731개에서 136초가 23초로, 1억 4,500만 성분이 6,000만으로 줄었습니다. 결과는 반올림만큼 바뀝니다. 시험에서 가장 큰 값의 `5.8e-11` 이하이고, 빈 곳을 도체가 둘러싼 정적에 가까운 시험만 자속 밀도가 `3.5e-9` 다릅니다. 이 시험에서 반복 보정한 해에는 새 퍼텐셜이 더 가깝습니다. 피벗 검사나 확인 풀이에서 떨어진 분해는 이전 방식으로 다시 합니다. 작거나 얇거나 가는 메시는 이전의 분해와 비트를 그대로 둡니다. [3D 와전류](packages/galerkin/eddy_current_3d.md).
