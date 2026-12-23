# Added

## English

- `galerkin.porous_acoustics`: porous sound absorbers as equivalent fluids. `DelanyBazleyMiki` needs the airflow resistivity alone; `JohnsonChampouxAllard` takes the measured pore parameters, with Lafarge's thermal permeability and a limp frame as options. `porous_regions={region: material}` puts them in mesh regions of `acoustics3d.solve_acoustic_pressure_3d` and of `thermoviscous_acoustics.solve_boundary_layer_acoustics` (planar, axisymmetric), whose results gain the power lost there, `porous_dissipation(_per_depth)`. `PorousMaterialWarning` reports a material outside its model's range, parameters that look like a wrong unit, and a mesh too coarse for the wave in the material. Solves without `porous_regions` do not change.
- `physmat`: `airflow_resistivity`, `tortuosity`, `viscous_characteristic_length`, `thermal_characteristic_length`, `static_thermal_permeability`, `frame_mass_density`, `porous_dissipation` and `porous_dissipation_per_depth`.

## 한국어

- `galerkin.porous_acoustics`: 등가 유체로 나타낸 다공성 흡음재. `DelanyBazleyMiki`는 유동 비저항만 받고, `JohnsonChampouxAllard`는 측정한 기공 매개변수를 받으며 Lafarge의 열 투과율과 무른 골격을 선택할 수 있습니다. `porous_regions={영역: 재료}`로 `acoustics3d.solve_acoustic_pressure_3d`와 `thermoviscous_acoustics.solve_boundary_layer_acoustics`(평면, 축대칭)의 메시 영역에 넣으며, 결과에는 그곳에서 잃는 파워 `porous_dissipation(_per_depth)`가 추가됩니다. `PorousMaterialWarning`은 모델의 범위를 벗어난 재료, 단위가 잘못된 듯한 매개변수, 재료 안의 파동에 비해 성긴 메시를 알립니다. `porous_regions`가 없는 풀이는 바뀌지 않습니다.
- `physmat`: `airflow_resistivity`, `tortuosity`, `viscous_characteristic_length`, `thermal_characteristic_length`, `static_thermal_permeability`, `frame_mass_density`, `porous_dissipation`, `porous_dissipation_per_depth`.
