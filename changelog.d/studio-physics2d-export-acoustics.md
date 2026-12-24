# Added

## English

- Studio: **the 2D page's field export covers acoustics with boundary-layer losses, so every 2D page's type exports.** Every requested frequency is an instant of the export. A complex field is written as its real and imaginary parts (`_re`, `_im`, under the result's time convention); the velocity and a moving frame's displacement are written as vectors. The pressure also gets its level `acoustic_pressure_level`, dB re 20 µPa rms of the amplitude and NaN where it is 0; this is the one value the export computes. [Studio workspace](docs/packages/simcase/workspace.md#2d-physics).

## 한국어

- Studio: **2D 화면의 장 내보내기가 경계층 손실 음향을 다루므로, 2D 화면의 모든 종류를 내보냅니다.** 요청한 주파수마다 내보내기의 한 순간이 됩니다. 복소 장은 결과의 시간 규약에 따른 실수부와 허수부(`_re`, `_im`)로 쓰고, 속도와 움직이는 골격의 변위는 벡터로 씁니다. 압력은 그 레벨 `acoustic_pressure_level`도 씁니다. 진폭의 20 µPa 실효값 기준 dB이고 진폭이 0인 곳은 NaN이며, 내보내기가 계산하는 유일한 값입니다. [Studio 작업 공간](packages/simcase/workspace.md#2d-물리).
