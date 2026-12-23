# Fixed

## English

- `galerkin.phase_change`: **small heat sources are no longer refused**, in `solve_phase_change_heat` and `solve_phase_change_heat_regions`. The heat balance of a step left out the rounding of the sum it checks, and a step whose first residual was already below the target took no iteration. At 300 K a source of 1e-4 W/m³ with steps of 1 s, or 1e-2 W/m³ with steps of 1e-4 s, raised `PhaseChangeConvergenceError`. The balance now follows the rule of the other heat solves: 1e-10 of the summed rates, as before, plus the rounding of the sum, at most 1e-6 of the rates. This accepts more steps than before. [Phase change](docs/packages/galerkin/phase_change.md).

## 한국어

- `galerkin.phase_change`: `solve_phase_change_heat`와 `solve_phase_change_heat_regions` 모두 **작은 발열을 더는 거부하지 않습니다.** 단계마다 확인하는 열수지에 합의 반올림이 빠져 있었고, 첫 잔차가 이미 목표보다 작은 단계는 반복을 한 번도 하지 않았습니다. 300 K에서 단계 1 s에 1e-4 W/m³, 단계 1e-4 s에 1e-2 W/m³의 발열은 `PhaseChangeConvergenceError`로 거절됐습니다. 이제 수지는 다른 열 풀이의 규칙을 따릅니다. 허용 차는 전과 같은 합산 열률의 1e-10에 합의 반올림(열률의 1e-6까지)을 더한 값입니다. 전보다 많은 단계를 받아들입니다. [상변화](packages/galerkin/phase_change.md).
