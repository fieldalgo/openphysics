# Added

## English

- `simcase`: **foam and fibrous absorbers in acoustic documents.** `porous_regions` in `acoustics.pressure3d` and `acoustics.thermoviscous2d` (with `"wall_model": "boundary_layer"`) names the model and the gas of a region whose material gives the absorber's parameters; the summary adds the power lost there and the effective fluid. `absorption` gives the sound absorption coefficient at a driven boundary, and no number where the sound is not a plane wave. New warnings `W-POROUS-RANGE`, `W-POROUS-MESH` and `W-ABSORPTION-PLANE-WAVE`; examples `porous_lined_duct.json` and `porous_impedance_tube.json`. Documents without the keys give the same bytes as before.
- `physmat`: `sound_absorption_coefficient`; `porosity` can be a material property.

## 한국어

- `simcase`: **음향 문서의 폼·섬유 흡음재.** `acoustics.pressure3d`와 `acoustics.thermoviscous2d`(`"wall_model": "boundary_layer"`일 때)의 `porous_regions`는 영역의 모델과 기체를 정하고, 영역의 재료가 흡음재 매개변수를 줍니다. 요약에는 그곳에서 잃는 파워와 유효 유체가 추가됩니다. `absorption`은 구동 경계의 흡음 계수를 주며, 평면파가 아닌 곳에서는 값을 주지 않습니다. 새 경고는 `W-POROUS-RANGE`, `W-POROUS-MESH`, `W-ABSORPTION-PLANE-WAVE`이고, 새 예제는 `porous_lined_duct.json`과 `porous_impedance_tube.json`입니다. 이 키가 없는 문서의 결과는 이전과 같은 바이트입니다.
- `physmat`: `sound_absorption_coefficient`를 더했고, `porosity`를 재료 물성으로 쓸 수 있습니다.
