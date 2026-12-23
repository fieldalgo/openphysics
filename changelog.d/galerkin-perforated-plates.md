# Added

## English

- `galerkin.perforated_plates.PerforatedPlate`: a perforated or microperforated plate as a transfer impedance. `interior_impedances={tag: plate or complex Z}` of `thermoviscous_acoustics.solve_boundary_layer_acoustics` puts it on edges inside a planar or axisymmetric mesh: across the duct, along a lining, ending in the gas or meeting others. A plate that touches a porous region is refused, since the absorber in its hole ends is not modelled; a complex Z is taken there. The result has the power lost in each. `end_resistance_factor`, the friction at the hole ends, has no default: published values run from 1 to 8, and a study with the thermoviscous solver finds that no constant holds for holes of every width. Two functions give the computed values for sharp edges.
- `physmat`: `hole_diameter`, `plate_thickness`, `open_area_ratio`, `end_resistance_factor`, `end_mass_factor`, `perforation_constant`, `interior_impedance_dissipation` and `interior_impedance_dissipation_per_depth`.

## 한국어

- `galerkin.perforated_plates.PerforatedPlate`: 전달 임피던스로 나타낸 타공판과 미세 타공판. `thermoviscous_acoustics.solve_boundary_layer_acoustics`의 `interior_impedances={태그: 판 또는 복소 Z}`로 평면이나 축대칭 메시의 안쪽 변에 놓습니다. 덕트를 가로지르거나, 흡음재를 따라가거나, 기체 안에서 끝나거나, 서로 만나도 됩니다. 다공성 영역에 맞닿은 판은 거부합니다. 구멍 끝에 들어온 흡음재를 다루지 않기 때문이며, 그 자리에 복소 Z는 줄 수 있습니다. 결과에는 판마다 잃는 파워가 있습니다. 구멍 끝의 마찰인 `end_resistance_factor`에는 기본값이 없습니다. 발표된 값은 1에서 8까지이고, 열점성 솔버로 한 연구에서는 모든 구멍 폭에 맞는 상수가 없었습니다. 날카로운 모서리의 계산값은 함수 두 개로 제공합니다.
- `physmat`: `hole_diameter`, `plate_thickness`, `open_area_ratio`, `end_resistance_factor`, `end_mass_factor`, `perforation_constant`, `interior_impedance_dissipation`, `interior_impedance_dissipation_per_depth`.
