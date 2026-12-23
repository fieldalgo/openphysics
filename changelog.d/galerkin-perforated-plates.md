# Added

## English

- `galerkin.perforated_plates.PerforatedPlate`: a perforated or microperforated plate as a transfer impedance. `interior_impedances={tag: plate or complex Z}` of `thermoviscous_acoustics.solve_boundary_layer_acoustics` puts it on edges inside a planar or axisymmetric mesh: across the duct, along a lining, ending in the gas or meeting others. Beside a porous region the plate needs `porous_contact`: `True` adds the resistance and mass of the gas that moves inside the absorber at the holes, often several times the plate's own. `interior_transfer_impedance` of the result is the Z that was used. The result has the power lost in each. `end_resistance_factor`, the friction at the hole ends, has no default: published values run from 1 to 8, and a study with the thermoviscous solver finds that no constant holds for holes of every width. Two functions give the computed values for sharp edges.
- `physmat`: `hole_diameter`, `plate_thickness`, `open_area_ratio`, `end_resistance_factor`, `end_mass_factor`, `perforation_constant`, `interior_impedance_dissipation`, `interior_impedance_dissipation_per_depth` and `interior_transfer_impedance`.

## 한국어

- `galerkin.perforated_plates.PerforatedPlate`: 전달 임피던스로 나타낸 타공판과 미세 타공판. `thermoviscous_acoustics.solve_boundary_layer_acoustics`의 `interior_impedances={태그: 판 또는 복소 Z}`로 평면이나 축대칭 메시의 안쪽 변에 놓습니다. 덕트를 가로지르거나, 흡음재를 따라가거나, 기체 안에서 끝나거나, 서로 만나도 됩니다. 다공성 영역 옆의 판에는 `porous_contact`를 주어야 합니다. `True`는 구멍에서 흡음재 안으로 움직이는 기체의 저항과 질량을 더하며, 이 몫은 판 자체의 저항보다 몇 배 큰 경우가 많습니다. 결과의 `interior_transfer_impedance`는 풀이에 쓴 Z입니다. 결과에는 판마다 잃는 파워가 있습니다. 구멍 끝의 마찰인 `end_resistance_factor`에는 기본값이 없습니다. 발표된 값은 1에서 8까지이고, 열점성 솔버로 한 연구에서는 모든 구멍 폭에 맞는 상수가 없었습니다. 날카로운 모서리의 계산값은 함수 두 개로 제공합니다.
- `physmat`: `hole_diameter`, `plate_thickness`, `open_area_ratio`, `end_resistance_factor`, `end_mass_factor`, `perforation_constant`, `interior_impedance_dissipation`, `interior_impedance_dissipation_per_depth`, `interior_transfer_impedance`.
