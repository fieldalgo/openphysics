# Changed

## English

- `simcase`, `galerkin`: **plates and shells of layers take their shear stiffness from the equilibrium of the layers**, not 5/6 of the layers' sum. That value is for one material through the thickness and made sandwich panels far too stiff: 1 mm aluminium on 30 mm foam sagged by 0.109 mm in place of 0.192 mm. **Answers of layered documents change** (static, frequencies, buckling, ply discount): of the shipped examples one by 4.7 % and the others by less than 1 % in deflection, frequency or load factor. `shear_correction_factor` 5/6 gives the earlier answer. One material through the thickness is unchanged to the bit. [Soft cores](docs/packages/simcase/mechanics_laminate.md#soft-cores-the-shear-stiffness-of-the-layers).
- `simcase`: the new warning `W-LAYER-SHEAR` says when a core is so soft that plate theory itself does not hold.
- `galerkin`: `galerkin.laminated_plate.equilibrium_shear_stiffness(layers)` returns the stiffness.

## 한국어

- `simcase`, `galerkin`: **층이 있는 판과 셸은 전단 강성을 층의 평형에서 얻습니다.** 전에는 층의 합의 5/6이었는데, 두께 방향으로 한 재료일 때의 값이어서 샌드위치판이 훨씬 단단하게 나왔습니다. 폼 30 mm에 알루미늄 1 mm를 댄 패널이 0.192 mm가 아니라 0.109 mm 처졌습니다. **층이 있는 문서의 답이 바뀝니다**(정적, 진동수, 좌굴, 겹 감소). 배포 예제에서는 처짐, 진동수, 하중 배율이 하나는 4.7 %, 나머지는 1 % 안에서 바뀝니다. `shear_correction_factor`에 5/6을 적으면 전의 답이 나옵니다. 두께 방향으로 한 재료이면 비트까지 그대로입니다. [무른 심](packages/simcase/mechanics_laminate.md#무른-심-층의-전단-강성).
- `simcase`: 심이 너무 물러 판 이론 자체가 맞지 않으면 새 경고 `W-LAYER-SHEAR`가 말합니다.
- `galerkin`: `galerkin.laminated_plate.equilibrium_shear_stiffness(layers)`가 그 강성을 돌려줍니다.
