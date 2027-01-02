# Added

## English

- galerkin (package-private, for simcase): `galerkin.kernels.last_step_heat_3d`, the ten-node steady heat solve with a source linear inside each tetrahedron, given at its vertices and loaded by the exact integrals of the ten-node basis. It solves a large system by iteration with the diagonal preconditioner, as the public solve does. The public `solve_steady_heat_3d` takes no new input. On a slab with a source linear in z the nodal error falls at order 2.85 to 2.96, against 2.00 with the mean of each tetrahedron.

## 한국어

- galerkin(패키지 내부, simcase용): `galerkin.kernels.last_step_heat_3d`. 사면체 안에서 선형인 열원을 꼭짓점 값으로 받아 10절점 기저의 정확한 적분으로 하중을 만드는 10절점 정상 열 풀이입니다. 큰 계는 공개 풀이처럼 대각 전처리로 반복해 풉니다. 공개 `solve_steady_heat_3d`의 입력은 그대로입니다. z에 선형인 열원을 가진 판에서 절점 오차가 차수 2.85–2.96으로 줄고, 사면체마다 평균을 쓰면 2.00입니다.
