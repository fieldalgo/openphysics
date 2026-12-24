# Added

## English

- `galerkin`, `simcase`: **a warning when the cells make the loss of a conductor too high**, as in a lamination or foil in a field along it, where one cell through the thickness gives 50 % too much and refining through the thickness alone does not help. `solve_eddy_current_3d` estimates it from its own solution (`loss_excess`), without the thickness of the sheet, and warns above 5 % (`ConductorLossWarning`); `em.eddy_current3d` and `em.induction_heating3d` documents give `W-CONDUCTOR-LOSS-MESH`. No result changes. [Thin sheets](docs/packages/galerkin/wave_cells.md#thin-sheets)

## 한국어

- `galerkin`, `simcase`: **셀 때문에 도체의 손실이 크게 나올 때의 경고.** 판을 따르는 자기장 속의 적층 강판이나 박에서는 두께에 셀이 하나이면 손실이 50 % 크고, 두께 방향으로만 나누어서는 나아지지 않습니다. `solve_eddy_current_3d`가 판의 두께를 몰라도 자기 해에서 그 양을 추정하고(`loss_excess`) 5 %를 넘으면 경고합니다(`ConductorLossWarning`). `em.eddy_current3d`와 `em.induction_heating3d` 문서에서는 `W-CONDUCTOR-LOSS-MESH`입니다. 결과는 바뀌지 않습니다. [얇은 판](packages/galerkin/wave_cells.md#thin-sheets)
