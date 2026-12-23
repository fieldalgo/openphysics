# Added

## English

- `simcase`: **`acoustics.thermoviscous2d`, sound with viscous and thermal wall losses as a document.** One gas in a `2d` or `axisymmetric` component, driven by pressures or wall velocities at up to 100 frequencies, with isothermal, adiabatic and slip walls. `"wall_model"` chooses the full linearised equations or a boundary-layer wall condition. Results are the fields, the viscous and thermal losses, the impedance at each driven or impedance boundary and the transmission loss. `W-BOUNDARY-LAYER-MESH` says before the solve when the walls are not resolved at the highest frequency; a duct under three layers wide is refused for the wall condition; `W-TRANSMISSION-END` says when a transmission loss is asked for with a reflecting end. The wavenumber of a 0.2 mm slit agrees with the exact mode to 1.5e-4, the pressure of a 2 µm squeezed gap with its closed form to 0.2 %. Examples: `thermoviscous_slit`, `thermoviscous_resonator`, `thermoviscous_microphone_gap`. [Thermoviscous acoustics](docs/packages/simcase/acoustics_thermoviscous2d.md).
- `galerkin.thermoviscous_acoustics` results: `acoustic_volume_velocity` (`_per_depth` in 2D), the complex flow through every driven and impedance tag.

## 한국어

- `simcase`: **벽의 점성·열 손실이 있는 소리를 문서로 실행하는 `acoustics.thermoviscous2d`.** `2d`나 `axisymmetric` 구성 요소를 채운 한 가지 기체를 압력이나 벽의 속도로 구동하며, 주파수는 100개까지이고 벽은 등온, 단열, 미끄럼입니다. `"wall_model"`로 선형화한 전체 식이나 경계층 벽 조건을 고릅니다. 결과는 장, 점성 손실과 열 손실, 구동·임피던스 경계마다의 임피던스, 투과 손실입니다. 가장 높은 주파수에서 벽을 분해하지 못하면 풀기 전에 `W-BOUNDARY-LAYER-MESH`로 알리고, 폭이 경계층 세 개보다 좁은 관에는 벽 조건을 거절하며, 반사하는 끝에서 투과 손실을 구하면 `W-TRANSMISSION-END`로 알립니다. 0.2 mm 슬릿의 파수는 정확한 모드와 1.5e-4, 2 µm 눌린 틈의 압력은 닫힌 꼴과 0.2 % 안에서 맞습니다. 예제: `thermoviscous_slit`, `thermoviscous_resonator`, `thermoviscous_microphone_gap`. [열점성 음향](packages/simcase/acoustics_thermoviscous2d.md).
- `galerkin.thermoviscous_acoustics` 결과에 `acoustic_volume_velocity`(2D에서는 `_per_depth`)를 더했습니다. 구동·임피던스 태그마다 지나는 복소 흐름입니다.
