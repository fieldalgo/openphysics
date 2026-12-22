# Fixed

## English

- `galerkin`: **a cohesive interface can be reloaded after it has been fully unloaded.** `solve_cohesive_zone_2d` used to stop with `CohesiveConvergenceError` at the first reload step from zero, because the damaged faces lie inside the narrow band that smooths their contact and the iteration cycled. Where the plain steps fail, the solver now tries the rest of the step, then smaller parts of it, with the damage held fixed and a line search, and keeps a result only if no damage value changes. The registered unloading run now finishes and returns to the force of a run that was never unloaded within 5.1e-11; a scikit-fem solution of the reloaded state agrees within 7.3e-11. Runs that already converged are bit-identical. A small force remains at zero load (1.05e-4 of the peak; registered, not met), and one large step that both reloads and adds damage makes `external_work_per_depth` wrong by up to 8.2 % of the dissipated energy in the runs made (the force, damage and dissipated energy are right). [Cohesive zones](docs/packages/galerkin/cohesive_zone2d.md#validation-results).

## 한국어

- `galerkin`: **완전히 제하한 응집 계면을 다시 하중할 수 있습니다.** `solve_cohesive_zone_2d`는 0에서 다시 여는 첫 단계에서 `CohesiveConvergenceError`로 멈췄습니다. 손상된 면이 접촉을 매끄럽게 하는 좁은 띠 안에 있어 반복이 맴돌았기 때문입니다. 이제 보통 단계가 실패하면 손상을 고정하고 선 탐색을 두어 남은 단계를, 안 되면 더 작은 부분을 풀어 보고, 손상값이 하나도 바뀌지 않을 때만 받아들입니다. 등록했던 제하 실행이 끝까지 돌고, 제하한 적 없는 실행의 힘으로 5.1e-11 안에서 돌아옵니다. 다시 하중한 상태는 scikit-fem 풀이와 7.3e-11 안에서 같습니다. 이미 수렴하던 실행은 비트까지 같습니다. 하중 0에 작은 힘이 남고(최대 하중의 1.05e-4; 등록, 미충족), 큰 한 단계에서 재하중과 손상 증가가 함께 일어나면 `external_work_per_depth`가 돌려 본 실행들에서 소산 에너지의 최대 8.2 %만큼 틀립니다(힘, 손상, 소산 에너지는 맞음). [응집 영역](packages/galerkin/cohesive_zone2d.md#검증-결과).
