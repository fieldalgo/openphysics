# Changed

## English

- `galerkin`: **2D linear magnetostatics solves large meshes faster.** The stiffness is symmetric positive definite and is now factored with a symmetric ordering, with one step of iterative refinement per solve: on about 300,000 unknowns a whole solve went from 5.5 to 4.7 s with linear elements (peak memory from 0.89 to 0.70 GB) and from 9.4 to 5.3 s with quadratic ones. Results change by rounding (at most `1.6e-12` of the largest potential on these two meshes). [Magnetostatics](docs/packages/galerkin/magnetostatics.md).

## 한국어

- `galerkin`: **2D 선형 정자기가 큰 메시를 더 빨리 풉니다.** 대칭 양의 정부호인 강성 행렬을 대칭 순서로 분해하고 풀이마다 반복 정제를 한 번 합니다. 미지수 약 30만 개에서 풀이 전체가 1차 요소에서 5.5초에서 4.7초로(최대 메모리 0.89 GB에서 0.70 GB로), 2차 요소에서 9.4초에서 5.3초로 줄었습니다. 결과는 반올림만큼 바뀝니다(이 두 메시에서 가장 큰 퍼텐셜의 `1.6e-12` 이하). [정자기](packages/galerkin/magnetostatics.md).
