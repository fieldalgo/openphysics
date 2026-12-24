# Fixed

## English

- `galerkin`, `simcase`: **3D eddy-current conductors in contact with other metal are refused where the resistance was wrong.** Each of two copper bars side by side had 2.3e-6 Ω for 1.15e-5 Ω, without a word, and so had a single bar that touches undriven metal ending on a flux wall; a cross-shaped conductor given as two entries that share a terminal was 37 % high. `solve_eddy_current_3d`, `solve_transient_eddy_current_3d` and, for the undriven metal, `solve_circuit_eddy_current_3d` now refuse them, as do `em.eddy_current3d` and `em.transient_eddy3d`. Metal in contact short of the flux walls, and conductors joined only away from their terminals, are still accepted. Other results do not change. [Conductors](docs/packages/simcase/em_magnetic3d.md#conductors).

## 한국어

- `galerkin`, `simcase`: **다른 금속과 맞닿은 3D 와전류 도체를, 저항이 틀리던 경우에 거부합니다.** 맞닿은 구리 막대 둘은 각각 1.15e-5 Ω 대신 2.3e-6 Ω을 말없이 돌려주었고, 구동하지 않는 금속이 자속 벽에서 끝나며 막대 하나와 맞닿은 경우도 같았습니다. 단자 하나를 나눠 쓰는 두 항목으로 적은 십자 모양 도체는 37 % 높았습니다. 이제 `solve_eddy_current_3d`와 `solve_transient_eddy_current_3d`, 그리고 구동하지 않는 금속에 대해서는 `solve_circuit_eddy_current_3d`가 이를 거부하며, `em.eddy_current3d`와 `em.transient_eddy3d`도 거부합니다. 자속 벽에 닿지 않고 도체와 맞닿은 금속과, 단자에서 떨어진 곳에서만 이어진 도체는 그대로 받습니다. 그 밖의 결과는 바뀌지 않습니다. [도체](packages/simcase/em_magnetic3d.md#도체).
