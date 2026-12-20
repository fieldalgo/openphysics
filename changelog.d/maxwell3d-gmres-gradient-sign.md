# Fixed

## English

- `galerkin`: **order-1 Maxwell `solver="gmres"` applies the gradient correction with the system's sign, and needs far fewer iterations.** The auxiliary-space preconditioner added its correction on the vertex gradients with the sign of the definite K + k0² M, while the time-harmonic system acts on gradients with the opposite sign; the preconditioned spectrum then had a cluster at −1. Subtracting the correction moves it to +1: the registered waveguide takes 123.5, 153 and 271 iterations at m = 6, 12, 24 instead of 157, 268.5, 929.5, and agrees with the direct solve to `4.8e-11`. **Registered, not met:** the growth from m = 12 to 24 is still 1.77 times (gate 1.5); it follows the auxiliary-space approximation itself. The eddy-current solves keep their preconditioner unchanged. [Driven 3D electric field](docs/packages/galerkin/maxwell3d.md#iterative-solver-gmres).

## 한국어

- `galerkin`: **1차 Maxwell `solver="gmres"`가 기울기 보정을 계의 부호로 적용해 반복이 크게 줄었습니다.** 보조 공간 전처리가 꼭짓점 기울기 보정을 정치 K + k0² M의 부호로 더했는데, 시간조화 계는 기울기에서 반대 부호로 작용해 전처리된 스펙트럼에 −1 묶음이 생겼습니다. 보정을 빼면 그 묶음이 +1로 옮겨 갑니다. 등록한 도파관은 m = 6, 12, 24에서 157, 268.5, 929.5 대신 123.5, 153, 271회 반복하고, 직접 풀이와 `4.8e-11` 안에서 일치합니다. **등록, 미충족:** m = 12 → 24 증가는 아직 1.77배입니다(기준 1.5). 보조 공간 근사 자체를 따르는 증가입니다. 와전류 풀이의 전처리는 바뀌지 않습니다. [3D 구동 전기장](packages/galerkin/maxwell3d.md#반복-풀이gmres).
