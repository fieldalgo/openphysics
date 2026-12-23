# Added

## English

- `galerkin`: **linear buckling of plates, laminated plates and shells.** `galerkin.plate_shell_buckling` adds `solve_plate_buckling`, `solve_laminated_plate_buckling`, `solve_shell_buckling` and `solve_laminated_shell_buckling`, under a given membrane force or, for shells, the static solution of loads (with a new `line_force_density` on edges). A `gauge_pressure` needs `pressure_load="fixed_direction"`, because a pressure that follows the surface is not modelled and can buckle a shell earlier. The factors are those of the perfect shape: imperfection sensitivity is not solved. Checked against Navier, Ritz, Bryan and ring solutions; three registered rows are not met and are recorded with their causes. `physmat` adds `reversed_load_factor`. [Linear buckling of plates and shells](docs/packages/galerkin/plate_shell_buckling.md).

## 한국어

- `galerkin`: **판, 적층판, 쉘의 선형 좌굴.** `galerkin.plate_shell_buckling`에 `solve_plate_buckling`, `solve_laminated_plate_buckling`, `solve_shell_buckling`, `solve_laminated_shell_buckling`이 생겼습니다. 주어진 막력, 또는 쉘에서는 하중의 정적 해(변을 따라 거는 새 `line_force_density` 포함)를 초기 응력으로 씁니다. 면을 따라 도는 압력은 모형에 없고 쉘을 더 일찍 좌굴시킬 수 있으므로 `gauge_pressure`에는 `pressure_load="fixed_direction"`이 필요합니다. 계수는 완전한 모양의 값이며 결함 민감도는 풀지 않습니다. Navier·Ritz·Bryan·고리 해로 확인했습니다. 등록한 행 셋은 미충족이며 원인과 함께 적었습니다. `physmat`에 `reversed_load_factor`가 생겼습니다. [판과 쉘의 선형 좌굴](packages/galerkin/plate_shell_buckling.md).
