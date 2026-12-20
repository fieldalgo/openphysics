# Added

## English

- `galerkin`: **two-way heat and mechanics through a gas gap.** `galerkin.thermal_mechanical.solve_gap_coupled_thermoelasticity` lets mechanics feed back into heat. Tagged edges face a rigid wall at a fixed temperature across a gap g = g0 − u·n, with h = k_gas / g, so thermal expansion narrows the gap and changes the heat crossing it. A fixed point with a relaxation factor iterates on the gap. It converges only when both the unrelaxed gap increment and the gap heat residual are within `relative_tolerance`, and otherwise raises `GapCouplingError` (`iteration_limit`, `gap_closed` or `nonfinite`) with its history. The criteria were registered before the code. Two closed forms are met (gap error 2.0e-6 and 8.0e-8 on the finest meshes, orders 1.98 and 2.82), and without feedback the result equals the one-way chain bit for bit. Two registered criteria are not met and are reported: exactness on single-row meshes, and the increment ratio of the relaxed case to 1e-6. [Two-way gap coupling](docs/packages/galerkin/thermal_mechanical_workflow.md#two-way-gap-coupling).

## 한국어

- `galerkin`: **기체 간극을 거친 열·기계 양방향 연성.** `galerkin.thermal_mechanical.solve_gap_coupled_thermoelasticity`로 기계가 열로 되먹습니다. 태그한 변은 온도가 고정된 강체 벽을 간극 g = g0 − u·n 너머로 마주하고 h = k_gas / g입니다. 그래서 열팽창이 간극을 좁히고, 간극을 건너는 열이 바뀝니다. 간극에 대해 이완 계수를 둔 고정점 반복을 돌립니다. 이완하지 않은 간극 증분과 간극 열 잔차가 모두 `relative_tolerance` 안일 때만 수렴하고, 아니면 이력을 담아 `GapCouplingError`(`iteration_limit`, `gap_closed`, `nonfinite`)를 냅니다. 기준은 코드보다 먼저 등록했습니다. 닫힌 꼴 둘을 충족하고(가장 고운 메시 간극 오차 2.0e-6, 8.0e-8, 차수 1.98, 2.82), 되먹임이 없으면 단방향 사슬과 비트 단위로 같습니다. 등록 기준 둘은 미충족으로 보고합니다: 한 줄 메시에서의 정확성, 이완 사례 증분 비의 1e-6 일치. [양방향 간극 연성](packages/galerkin/thermal_mechanical_workflow.md#양방향-간극-연성).
