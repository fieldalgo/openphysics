# Added

## English

- `galerkin`: **porous absorbers whose frame moves.** `MovingFrame` gives a foam or fibre in `porous_regions` of the planar `solve_boundary_layer_acoustics` the stiffness, mass and loss of its frame (Biot's equations), with `bonded_walls`, `sliding_walls` and `surface_mass_density` for walls that vibrate and films glued to the absorber. A stiff foam 50 mm thick absorbs 0.28 at its resonance where the equivalent fluids say 0.58 and 0.77. Checked against Biot's displacement form written separately, not against measurements. [Moving frame](docs/packages/galerkin/moving_frame.md).
- `galerkin`: a frame whose bulk density and porosity make its solid heavier than 10⁴ kg/m³ warns, limp or moving: the density of the solid was perhaps given for that of the dry foam.

## 한국어

- `galerkin`: **골격이 움직이는 다공성 흡음재.** `MovingFrame`은 평면 `solve_boundary_layer_acoustics`의 `porous_regions`에 넣은 폼이나 섬유재에 골격의 강성, 질량, 손실을 줍니다(Biot 식). `bonded_walls`, `sliding_walls`, `surface_mass_density`로 진동하는 벽과 흡음재에 붙인 필름을 다룹니다. 두께 50 mm의 단단한 폼은 공진에서 흡음률이 0.28인데 등가 유체로는 0.58과 0.77이 나옵니다. 따로 쓴 Biot의 변위 형태와 비교했고, 측정과는 비교하지 않았습니다. [움직이는 골격](packages/galerkin/moving_frame.md).
- `galerkin`: 무르거나 움직이는 골격의 겉보기 밀도와 공극률로 따진 고체 밀도가 10⁴ kg/m³를 넘으면 경고합니다. 마른 폼의 밀도 대신 고체의 밀도를 준 경우일 수 있습니다.
