# Fixed

## English

- `galerkin`, `simcase`: **topology optimization no longer calls a design converged only because its steps are small.** With `move_limit` at or below `relative_tolerance`, `optimize_compliance`, `optimize_compliance_3d` and the 2D and 3D documents stopped after one update with `reason` `converged`: a 3D cantilever at 8239 J, where the default step reaches 711 to 725 J. Such a pair is now refused before the solve, with both values and how to correct them. Accepted settings give the same results bit for bit. [Topology optimization](docs/packages/galerkin/topology_optimization3d.md).

## 한국어

- `galerkin`, `simcase`: **위상 최적화가 걸음이 작다는 이유만으로 설계를 수렴했다고 하지 않습니다.** `move_limit`가 `relative_tolerance` 이하이면 `optimize_compliance`, `optimize_compliance_3d`와 2D·3D 문서가 갱신 한 번 뒤 `reason` `converged`로 멈췄습니다. 3D 외팔보에서는 8239 J였고, 기본 걸음은 711–725 J까지 내려갑니다. 이제 그런 조합은 풀기 전에 두 값과 고치는 법을 적어 거부합니다. 받아들이는 설정의 결과는 비트까지 같습니다. [위상 최적화](packages/galerkin/topology_optimization3d.md).
