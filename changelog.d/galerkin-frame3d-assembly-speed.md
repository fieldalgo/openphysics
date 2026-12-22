# Changed

## English

- `galerkin.frame3d`: **faster assembly.** The stiffness, mass and geometric matrices are built once from triplets, identical members share their element matrices, end forces and section forces are computed for all members together, and the sparse factorization uses a symmetric minimum-degree ordering. A space grid of 8,330 members solves in about 5 s instead of 30 s (statics) and 9 s instead of 32 s (six modes), one thread. Results equal the earlier assembly within 1e-12 per family, except the mode shapes of one 1,680-member grid (2.6e-12) whose frequencies agree to 1.1e-13. [3D frames](docs/packages/galerkin/frame3d.md#validation).

## 한국어

- `galerkin.frame3d`: **빨라진 조립.** 강성, 질량, 기하 행렬을 삼중항에서 한 번에 만들고, 같은 부재는 요소 행렬을 함께 쓰며, 끝단력과 단면력을 모든 부재에 한꺼번에 계산하고, 희소 분해는 대칭 최소 차수 순서를 씁니다. 부재 8,330개의 공간 격자가 스레드 하나로 정적은 30 s 대신 약 5 s, 모드 여섯 개는 32 s 대신 9 s에 풀립니다. 결과는 이전 조립과 묶음마다 1e-12 안에서 같고, 예외는 부재 1,680개 격자 하나의 모드 형상(2.6e-12)이며 그 진동수는 1.1e-13까지 맞습니다. [3D 골조](packages/galerkin/frame3d.md#검증).
