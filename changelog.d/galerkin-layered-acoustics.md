# Added

## English

- `galerkin`: **`layered_acoustics`, flat stacks of porous layers, gas gaps, cloths and plates without a mesh.** `AcousticStack` gives absorption on a hard wall and transmission loss at any angle and averaged over a diffuse field, and the absorption of a finite sample flush in a baffle, whose edges can take it above 1. Thomasson's estimate stands beside the modal value. The example `double_wall_sound.py` solves a double wall at an angle on a mesh too.
- `physmat`: `incidence_angle_limit`, `azimuth_angle`, `coincidence_frequency` and `thomasson_sound_absorption_coefficient`.

## 한국어

- `galerkin`: **다공성 층, 기체 틈, 천, 판을 겹친 것을 메시 없이 계산하는 `layered_acoustics`.** `AcousticStack`이 단단한 벽 위의 흡음률과 투과 손실을 임의의 각도와 확산 음장에서 구하고, 배플에 면을 맞춘 유한한 시편의 흡음률도 구합니다. 가장자리 때문에 이 값은 1을 넘을 수 있습니다. 모드 값 옆에 Thomasson의 추정값을 함께 줍니다. 예제 `double_wall_sound.py`는 비스듬한 입사에서 이중벽을 메시로도 풉니다.
- `physmat`: `incidence_angle_limit`, `azimuth_angle`, `coincidence_frequency`, `thomasson_sound_absorption_coefficient`를 더했습니다.
