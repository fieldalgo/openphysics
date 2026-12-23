# Added

## English

- `galerkin`, `simcase`: porous absorbers warn where a frame that is rigid or limp is not enough: a face that `outward_normal_velocity` drives, as a vibrating wall does (`W-POROUS-FRAME` in documents), and in 2D a thin layer with a mass on the absorber, as a bonded film. `galerkin.porous_acoustics.frame_resonance_frequency` gives the frame's first resonance. The page gives the size of the errors, up to 0.5 for a bare stiff foam at rest, which does not warn.

## 한국어

- `galerkin`, `simcase`: 다공성 흡음재에서 강체 골격이나 무른 골격으로 부족한 경우를 경고합니다. 진동하는 벽처럼 `outward_normal_velocity`가 구동하는 면(문서에서는 `W-POROUS-FRAME`)과, 2D에서 붙인 필름처럼 질량을 가진 얇은 층이 흡음재 위에 있는 경우입니다. `galerkin.porous_acoustics.frame_resonance_frequency`는 골격의 첫 공진 주파수를 줍니다. 문서에는 오차의 크기가 있습니다. 움직이지 않는 벽 위의 단단한 폼은 최대 0.5까지 틀리지만 경고가 나오지 않습니다.
