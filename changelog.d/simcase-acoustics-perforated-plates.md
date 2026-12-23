# Added

## English

- `simcase`: **perforated and microperforated plates in acoustic documents.** `perforated_plates` in `acoustics.thermoviscous2d` (with `"wall_model": "boundary_layer"`) puts a plate on a selection between two regions, given by hole diameter, thickness and open share or hole spacing. The user chooses the hole ends and says whether an absorber touches the plate. The summary gives the impedance used, the power lost and the velocity in the holes with the limit above which the linear model no longer holds.
- `physmat`: `hole_spacing`, `hole_particle_velocity`, `hole_particle_velocity_limit`; the warnings `W-PERFORATED-PLATE-RANGE` and `W-PERFORATED-PLATE-LEVEL`.

## 한국어

- `simcase`: **음향 문서의 타공판과 미세 타공판.** `acoustics.thermoviscous2d`(`"wall_model": "boundary_layer"`일 때)의 `perforated_plates`는 두 영역 사이의 선택에 판을 놓습니다. 판은 구멍 지름, 두께, 개구율 또는 구멍 간격으로 줍니다. 구멍 끝의 모델과 흡음재가 판에 닿는지는 사용자가 정합니다. 요약은 풀이에 쓴 임피던스, 잃는 파워, 구멍 안 속도와 선형 모델이 맞지 않게 되는 한계를 줍니다.
- `physmat`: `hole_spacing`, `hole_particle_velocity`, `hole_particle_velocity_limit`와 경고 `W-PERFORATED-PLATE-RANGE`, `W-PERFORATED-PLATE-LEVEL`.
