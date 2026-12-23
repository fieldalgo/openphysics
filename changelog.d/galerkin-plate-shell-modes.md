# Added

## English

- `galerkin`: **natural frequencies of plates, laminated plates and shells.** `galerkin.plate_shell_modes` adds `solve_plate_modes`, `solve_laminated_plate_modes`, `solve_shell_modes` and `solve_laminated_shell_modes`, on the static solvers' elements with a consistent mass and rotary inertia; a shell's drilling rotation has no mass, so it adds no spurious low modes. Checked against Navier, Ritz and spherical-harmonic solutions and stored scikit-fem values (a plate and a 3D solid cylinder); four registered rows are not met and are recorded with their causes. The static results are unchanged. [Natural frequencies of plates and shells](docs/packages/galerkin/plate_shell_modes.md).

## 한국어

- `galerkin`: **판, 적층판, 쉘의 고유진동수.** `galerkin.plate_shell_modes`에 `solve_plate_modes`, `solve_laminated_plate_modes`, `solve_shell_modes`, `solve_laminated_shell_modes`가 생겼습니다. 정적 해석기의 요소에 일관 질량과 회전 관성을 더했고, 쉘의 drilling 회전에는 질량을 주지 않아 가짜 저차 모드가 생기지 않습니다. Navier·Ritz·구면 조화 해와 저장된 scikit-fem 값(판과 3D 고체 원통)으로 확인했습니다. 등록한 행 넷은 미충족이며 원인과 함께 적었습니다. 정적 결과는 그대로입니다. [판과 쉘의 고유진동수](packages/galerkin/plate_shell_modes.md).
