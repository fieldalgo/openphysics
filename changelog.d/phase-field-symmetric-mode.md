# Changed

## English

- `galerkin`: **2D phase-field fracture is about five times faster.** `solve_phase_field_fracture_2d` factors its symmetric positive definite matrices in SuperLU's symmetric mode, which stores a fraction of the entries: the shipped edge crack (7,534 triangles) takes 121 s of processor time instead of 637 s. On it the displacements change by 4e-15 of the largest, the reactions by 2e-14 and the stresses by 4e-12, and the number of factorizations is the same. [2D phase-field fracture](docs/packages/galerkin/phase_field_fracture2d.md).

## 한국어

- `galerkin`: **2D 상장(phase-field) 파괴가 약 5배 빨라집니다.** `solve_phase_field_fracture_2d`가 대칭 양정부호 행렬을 SuperLU의 대칭 모드로 분해해 저장하는 원소가 크게 줄었습니다. 배포하는 모서리 균열 예제(삼각형 7,534개)는 프로세서 시간 637초 대신 121초가 걸립니다. 이 예제에서 변위는 가장 큰 값의 4e-15, 반력은 2e-14, 응력은 4e-12만큼 바뀌고, 인수분해 수는 같습니다. [2D 상장 파괴](packages/galerkin/phase_field_fracture2d.md).
