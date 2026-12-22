# Fixed

## English

- galerkin: when the 3D Navier–Stokes GMRES solve stalls on stretched cells, its error now says so. Before, `solve_navier_stokes_3d(solver="gmres")` advised raising the Reynolds number gradually, and the transient solve advised a smaller time step, even when the cause was the cells.
  - Now, if a tetrahedron's longest edge is more than 4 times its shortest, the error says so and names `solver="direct"`.
  - Only the message changes; the solves are unchanged. [3D Navier–Stokes](docs/packages/galerkin/navier_stokes3d.md#iterative-solver-gmres).

## 한국어

- galerkin: 3D Navier–Stokes GMRES 풀이가 늘어난 셀에서 멈추면 이제 오류가 그 사실을 알립니다. 전에는 원인이 셀이어도 `solve_navier_stokes_3d(solver="gmres")`는 Reynolds 수를 서서히 올리라고, 과도 풀이는 더 작은 시간 간격을 쓰라고 안내했습니다.
  - 이제 어떤 사면체의 가장 긴 모서리가 가장 짧은 모서리의 4배를 넘으면, 오류가 그 사실을 알리고 `solver="direct"`를 권합니다.
  - 바뀌는 것은 메시지뿐이며 풀이는 그대로입니다. [3D Navier–Stokes](packages/galerkin/navier_stokes3d.md#반복-풀이gmres).
