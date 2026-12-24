# Changed

## English

- `galerkin`: **3D structural transient solves of supported bodies factor faster and in less memory.** The step and mass matrices are symmetric positive definite and are now factored with a symmetric ordering without partial pivoting: 50 steps on 13,608 nodes went from 31 to 21 s and from 1.65 to 1.32 GB. A body with a free rigid motion keeps the previous factor and the same bits. Results change by rounding, about as much as they already differed between processors: at most `2.5e-11` of the largest value for displacement, stress and reactions in the compared cases, and `3.7e-8` for the acceleration of a thin plate. [Structural transients](docs/packages/galerkin/structural_transient3d.md).

## 한국어

- `galerkin`: **구속한 물체의 3D 구조 과도 풀이가 더 빨리, 더 적은 메모리로 분해됩니다.** 대칭 양의 정부호인 걸음 행렬과 질량 행렬을 부분 피벗 없이 대칭 순서로 분해합니다. 절점 13,608개에서 50걸음이 31초에서 21초로, 1.65 GB에서 1.32 GB로 줄었습니다. 강체 운동이 남은 물체는 이전 분해와 비트를 그대로 둡니다. 결과는 반올림만큼 바뀌며, 이전에도 프로세서에 따라 다르던 만큼입니다. 견준 경우에서 변위, 응력, 반력은 가장 큰 값의 `2.5e-11` 이하, 얇은 판의 가속도는 `3.7e-8`입니다. [구조 과도](packages/galerkin/structural_transient3d.md).
