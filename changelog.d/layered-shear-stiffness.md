# Added

## English

- `simcase`: **a sandwich plate or shell no longer comes out far too stiff without a word.** The default `shear_correction_factor` 5/6 is for one material through the thickness: a panel of 1 mm aluminium on 30 mm foam sagged by 0.109 mm in place of 0.192 mm. The new warning `W-LAYER-SHEAR` of the plate and shell documents with layers (static, frequencies, buckling) says how far off the answer is and which factor to write, or that the core is too soft for plate theory. Results do not change. [Soft cores](docs/packages/simcase/mechanics_laminate.md#soft-cores-the-shear-stiffness-of-the-layers).
- `galerkin`: the solvers of laminated plates and shells take `shear_correction_factor=None` for the shear stiffness from the equilibrium of the plies, and `galerkin.laminated_plate.equilibrium_shear_stiffness(layers)` returns it. The default is still 5/6.

## 한국어

- `simcase`: **샌드위치판이나 셸이 훨씬 단단하게 나오는데 아무 말이 없던 것을 고쳤습니다.** 기본 `shear_correction_factor` 5/6은 두께 방향으로 한 재료일 때의 값이어서, 폼 30 mm에 알루미늄 1 mm를 댄 패널이 0.192 mm가 아니라 0.109 mm 처졌습니다. 층이 있는 판과 셸 문서(정적, 진동수, 좌굴)의 새 경고 `W-LAYER-SHEAR`가 답이 얼마나 틀렸는지와 적어 넣을 계수를 말하거나, 심이 너무 물러 판 이론이 맞지 않는다고 말합니다. 결과는 바뀌지 않습니다. [무른 심](packages/simcase/mechanics_laminate.md#무른-심-층의-전단-강성).
- `galerkin`: 적층 판과 셸을 푸는 함수가 `shear_correction_factor=None`을 받아 겹의 평형에서 얻은 전단 강성을 쓰고, `galerkin.laminated_plate.equilibrium_shear_stiffness(layers)`가 그 값을 돌려줍니다. 기본값은 그대로 5/6입니다.
