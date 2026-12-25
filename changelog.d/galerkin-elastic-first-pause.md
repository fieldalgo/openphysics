# Added

## English

- `galerkin` 3D elasticity: **`first_pause=(iterations, decide)` asks one question at a fixed iteration of the first run.** On a `Mesh3D` whose system is iterated, `solve_elasticity_3d` asks `decide(norms, target)` once, at that iteration of the first conjugate-gradient run, with the residual norms so far; `True` factors the system there, before any AMG rescue, and anything else lets the run go on to the same iterations and bits as without the question. It is not asked where the system is factored at once, where the run ends first, or with `direct_fallback=False`. [3D elasticity](docs/packages/galerkin/elasticity3d.md).

## 한국어

- `galerkin` 3D 탄성: **`first_pause=(iterations, decide)`는 첫 반복의 정해진 횟수에서 한 번 묻습니다.** 계를 반복으로 푸는 `Mesh3D`에서 `solve_elasticity_3d`는 첫 켤레기울기 반복이 그 횟수에 이르면 그때까지의 잔차 노름으로 `decide(norms, target)`를 한 번 묻습니다. `True`이면 AMG로 다시 풀기 전에 거기서 계를 인수분해하고, 그 밖의 답이면 묻지 않았을 때와 같은 반복 횟수와 비트로 계속합니다. 곧바로 인수분해하는 계, 반복이 먼저 끝나는 경우, `direct_fallback=False`에서는 묻지 않습니다. [3D 탄성](packages/galerkin/elasticity3d.md).
