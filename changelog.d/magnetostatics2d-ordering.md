# Changed

## English

- `galerkin`: **axisymmetric linear magnetostatics solves large meshes faster**, and so do `inductance_matrix` and the start of a nonlinear solve. The stiffness is symmetric positive definite and is now factored with a symmetric ordering, with one step of iterative refinement per solve: on about 290,000 unknowns a whole axisymmetric solve went from 5.1 to 3.4 s with linear elements and from 42 to 30 s with quadratic ones. Results change by rounding. Planar solves are as before. [Magnetostatics](docs/packages/galerkin/magnetostatics.md).

## 한국어

- `galerkin`: **축대칭 선형 정자기가 큰 메시를 더 빨리 풉니다.** `inductance_matrix`와 비선형 풀이의 시작도 같습니다. 대칭 양의 정부호인 강성 행렬을 대칭 순서로 분해하고 풀이마다 반복 정제를 한 번 합니다. 미지수 약 29만 개에서 축대칭 풀이 전체가 1차 요소에서 5.1초에서 3.4초로, 2차 요소에서 42초에서 30초로 줄었습니다. 결과는 반올림만큼 바뀝니다. 평면 풀이는 전과 같습니다. [정자기](packages/galerkin/magnetostatics.md).
