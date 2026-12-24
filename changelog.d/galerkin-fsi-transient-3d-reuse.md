# Added

## English

- `galerkin`: **factorization reuse in the transient 3D coupling.** `solve_transient_fsi_3d(factorization_reuse=...)` keeps the fluid's sparse LU between linear solves: "step" factorizes once per time step and reuses it across the step's Newton solves and coupling iterations; "carried" also carries it across steps and refreshes it when a Newton iteration reduces the fluid residual by less than 0.1, after a solve that needed more than 5 refinement solves, and at every restart. Only the linear solve uses the kept LU: each solve is refined against the current matrix to 1e-12, and the fluid's Newton stopping test still evaluates the nonlinear residual afresh. Off by default, and off changes nothing. On the six-step plug column the answer moves by at most 4.4e-12 with the same coupling iterations. [3D transient FSI](docs/packages/galerkin/fsi3d_transient.md#factorization-reuse).

## 한국어

- `galerkin`: **비정상 3D 연성의 분해 재사용.** `solve_transient_fsi_3d(factorization_reuse=...)`는 유체의 희소 LU를 선형 풀이 사이에 유지합니다. "step"은 시간 스텝마다 한 번 분해해 그 스텝의 Newton 풀이와 연성 반복에서 다시 쓰고, "carried"는 스텝 사이에도 이어 쓰며 Newton 반복 한 번이 유체 잔차를 0.1배까지 줄이지 못하거나, 한 풀이가 세분화 풀이를 5번 넘게 쓰거나, 재시작할 때 새로 분해합니다. 유지한 LU는 선형 풀이에만 씁니다. 각 풀이는 현재 행렬에 대해 1e-12까지 세분화하고, 유체의 Newton 정지 판정은 여전히 비선형 잔차를 새로 계산합니다. 기본값은 끔이며, 끄면 아무것도 바뀌지 않습니다. 6스텝 마개 기둥에서 답은 많아야 4.4e-12 움직이고 연성 반복 수는 같습니다. [3D 비정상 FSI](packages/galerkin/fsi3d_transient.md#분해-재사용).
