# Fixed

## English

- `galerkin`: **a 2D cohesive run no longer leaves the loading path at a snap-back.** The dissipation-controlled fallback of `solve_cohesive_zone_2d` could converge to an almost unloaded state, pass the load step's target and unload back to it, and return a force up to 18.5 % too low and a crack too long without an error. A substep now counts only if its damage releases the energy asked for and does not pass the target; if none is found the step ends in `CohesiveConvergenceError`. A `RuntimeWarning` names a load step that moves external work minus strain and dissipated energy by more than 10 % of the dissipated energy. [Dissipation control that left the path](docs/packages/galerkin/cohesive_zone2d.md#dissipation-control-that-left-the-path).

## 한국어

- `galerkin`: **2D 응집 계면 풀이가 snap-back에서 하중 경로를 벗어나지 않습니다.** `solve_cohesive_zone_2d`의 소산 제어 대체 경로가 거의 제하한 상태로 수렴해 하중 단계의 목표를 지나쳤다가 제하해 돌아와서, 최대 18.5 % 작은 힘과 너무 긴 균열을 오류 없이 돌려줄 수 있었습니다. 이제 하위 단계는 손상이 요구한 에너지를 소산하고 목표를 지나치지 않을 때만 받아들이며, 찾지 못하면 `CohesiveConvergenceError`로 끝납니다. 외부 일에서 변형 에너지와 소산 에너지를 뺀 값을 소산 에너지의 10 % 넘게 움직이는 하중 단계는 `RuntimeWarning`이 알려 줍니다. [경로를 벗어난 소산 제어](packages/galerkin/cohesive_zone2d.md#경로를-벗어난-소산-제어).
