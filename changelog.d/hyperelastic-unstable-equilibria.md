# Fixed

## English

- `galerkin`, `simcase`: **a large deformation that the body would not stay in is now told.** `solve_hyperelastic_3d`, `solve_neo_hookean_3d` and `mechanics.hyperelasticity3d` returned an unstable equilibrium without a word: a rubber column pressed past its buckling load came out straight, with a reaction that a real, bent one does not have. They now give `UnstableEquilibriumWarning` and `W-UNSTABLE-EQUILIBRIUM`, for one more factorization at the end; results do not change. The result has `unstable_modes` and the summary `equilibrium_stability`, which says `not checked`, with the reason, when nothing was judged; `check_stability=False` leaves the check out. Only the last state is judged, on the given mesh. [What it judges](docs/packages/galerkin/hyperelasticity3d.md#is-the-equilibrium-stable).

## 한국어

- `galerkin`, `simcase`: **물체가 머물지 않을 큰 변형을 이제 알립니다.** `solve_hyperelastic_3d`, `solve_neo_hookean_3d`, `mechanics.hyperelasticity3d`는 불안정한 균형을 말없이 답했습니다. 좌굴 하중을 넘겨 누른 고무 기둥이 곧은 채로, 휜 실제 기둥에는 없는 반력과 함께 나왔습니다. 이제 `UnstableEquilibriumWarning`과 `W-UNSTABLE-EQUILIBRIUM`을 냅니다. 마지막에 분해를 한 번 더 하며, 결과는 바뀌지 않습니다. 결과에는 `unstable_modes`가, 요약에는 `equilibrium_stability`가 생겼고, 판단하지 않았으면 `not checked`와 까닭을 적습니다. `check_stability=False`면 검사하지 않습니다. 마지막 상태만, 주어진 메시에서 봅니다. [무엇을 보는가](packages/galerkin/hyperelasticity3d.md#균형이-안정한가).
