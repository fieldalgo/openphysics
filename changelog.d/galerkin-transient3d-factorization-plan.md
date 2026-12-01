# Added

## English

- `galerkin`: **`transient_heat_3d_factorization_plan(time=..., thermal_contact=False)` counts what a 3D transient heat solve factors on a time grid.** It returns `TransientHeat3DFactorizationPlan` with `step_size_groups` (distinct step sizes after grouping), `factorizations` (what `solve_transient_heat_3d` builds) and `held_at_most` (the most held at once), from the solver's own factorization cache run over the steps, so the counts are the solver's; it needs no mesh. For example (1, 1, 1) on `numpy.linspace(0, 7, 201)` and (40, 40, 4) on a geometric grid of 40 steps. A study in which every node has a prescribed temperature builds no factorization, which the plan cannot tell. `solve_transient_joule_heat_3d` asks for an interval's factorization once per coupling iteration, so its counts depend on its iterations per interval and are not given by the plan. [3D transient heat](docs/packages/galerkin/transient_heat3d.md).

## 한국어

- `galerkin`: **`transient_heat_3d_factorization_plan(time=..., thermal_contact=False)`이 3차원 과도 열 풀이가 시간 격자에서 무엇을 분해하는지 셉니다.** `TransientHeat3DFactorizationPlan`을 반환하며 `step_size_groups`(묶음 뒤 서로 다른 구간 길이 수), `factorizations`(`solve_transient_heat_3d`가 만드는 분해 수), `held_at_most`(한 번에 보관하는 최대 분해 수)를 솔버 자신의 분해 캐시를 구간마다 돌려 구하므로 솔버의 횟수와 같고, 메시가 필요 없습니다. 예를 들어 `numpy.linspace(0, 7, 201)`에서 (1, 1, 1), 40 구간 기하 격자에서 (40, 40, 4)입니다. 모든 절점에 온도가 지정된 문제는 분해를 만들지 않지만 이 함수는 그것을 알 수 없습니다. `solve_transient_joule_heat_3d`는 결합 반복마다 구간의 분해를 요청하므로 그 횟수는 구간당 반복 횟수에 달려 있으며 이 함수가 주지 않습니다. [3차원 과도 열](packages/galerkin/transient_heat3d.md).
