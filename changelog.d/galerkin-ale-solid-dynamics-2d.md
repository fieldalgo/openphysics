# Added

## English

- `galerkin`: **2D flow on a moving mesh and St. Venant–Kirchhoff solid dynamics.**
  - `galerkin.transient_navier_stokes.solve_transient_navier_stokes` takes `mesh_displacement`. The mesh then moves
    in time and the flow is solved in the arbitrary Lagrangian–Eulerian form. The mesh velocity is the BDF2
    difference of the node positions, and every matrix is assembled on the new configuration. The result carries
    `node_coordinates` and `mesh_velocity`.
  - Without the keyword the fixed-mesh solver is unchanged.
  - The geometric conservation law holds to rounding for motions linear in time (4e-16), a uniform flow stays uniform
    on a moving mesh, and a flow exact in space on a moving mesh shows second order in time.
  - `galerkin.fsi.fluid_boundary_force_history` gives the forces on boundary tags at every step, from the discrete
    residual with the scheme's inertia.
  - `galerkin.fsi.solve_st_venant_kirchhoff_dynamic_2d` integrates plane-strain St. Venant–Kirchhoff elastodynamics
    by Newmark's average-acceleration rule. The energy drift is 4e-5 over ten periods, the time order is 2.0, and the
    small-amplitude frequency is within 0.2 % of the linear eigenfrequency.
  - The Turek–Hron tests CFD3 and CSM3 were run and compared with the published values. The CSM3 frequency is
    registered, not met; see the docs.
  - The transient fluid–structure coupling (FSI2, FSI3) is a later stage.
  - [Flow on a moving mesh](docs/packages/galerkin/ale_navier_stokes.md).

## 한국어

- `galerkin`: **움직이는 격자 위의 2D 유동과 St. Venant–Kirchhoff 고체 동역학.**
  - `galerkin.transient_navier_stokes.solve_transient_navier_stokes`가 `mesh_displacement`를 받습니다. 그러면 격자가
    시간에 따라 움직이고, 유동은 임의 라그랑주–오일러 형태로 풉니다. 격자 속도는 절점 위치의 BDF2 차분이고, 모든 행렬은
    새 형상에서 조립합니다. 결과에는 `node_coordinates`와 `mesh_velocity`가 담깁니다.
  - 키워드가 없으면 고정 격자 풀이기는 그대로입니다.
  - 기하 보존 법칙은 시간에 선형인 운동에서 반올림 수준(4e-16)으로 성립하고, 움직이는 격자 위의 균일 흐름은 균일하게
    남으며, 움직이는 격자 위에서 공간적으로 정확한 흐름은 시간 2차를 보입니다.
  - `galerkin.fsi.fluid_boundary_force_history`는 방식의 관성 항을 포함한 이산 잔차로 단계마다 경계 태그의 힘을 줍니다.
  - `galerkin.fsi.solve_st_venant_kirchhoff_dynamic_2d`는 평면 변형 St. Venant–Kirchhoff 동역학을 Newmark 평균 가속도
    규칙으로 적분합니다. 에너지 드리프트는 10주기 동안 4e-5, 시간 차수는 2.0이고, 작은 진폭의 진동수는 선형 고유진동수의
    0.2 % 안입니다.
  - Turek–Hron 시험 CFD3과 CSM3을 풀어 발표 값과 비교했습니다. CSM3 진동수는 등록, 미충족이며 문서를 보십시오.
  - 비정상 유체–구조 연성(FSI2, FSI3)은 다음 단계입니다.
  - [움직이는 격자 위의 유동](packages/galerkin/ale_navier_stokes.md).
