# Added

## English

- Studio: the 2D physics page runs `acoustics.thermoviscous2d` documents with the boundary layers as a wall condition (`"wall_model": "boundary_layer"`), with or without porous absorbers. It shows, per frequency on the slider:
  - |p|, the phase and the sound pressure level as quadratic fields;
  - each boundary's mean pressure, velocity and impedance;
  - the powers, the transmission loss and the absorption coefficient;
  - the power balance;
  - a graph of the transmission loss, absorption coefficient and porous dissipation over frequency.

  The forms edit the gas, the frequencies, the boundary conditions, the transmission and absorption boundaries and each porous region's model and parameters, with the reader's units. Warnings are shown at their rows, acknowledged ones with their reasons. Bounds before the solve: 2,000,000 unknowns × frequencies and the 8 MB record. A resolved-model document is refused at the type row and stays Python and the command line.

## 한국어

- Studio: 2D 물리 화면이 경계층을 벽 조건으로 둔(`"wall_model": "boundary_layer"`) `acoustics.thermoviscous2d` 문서를 다공성 흡음재가 있든 없든 실행합니다. 슬라이더의 주파수마다 다음을 보입니다:
  - |p|, 위상, 음압 레벨을 2차 장으로;
  - 경계마다 평균 압력·속도·임피던스;
  - 전력, 투과 손실, 흡음 계수;
  - 전력 수지;
  - 투과 손실·흡음 계수·다공성 소산을 주파수에 따라 그린 그래프.

  양식은 기체, 주파수, 경계 조건, 투과와 흡음의 경계, 다공성 영역마다의 모델과 매개변수를 읽는 쪽의 단위로 고칩니다. 경고는 그 행에서 보이고, 확인한 경고는 까닭과 함께 보입니다. 풀기 전의 한계는 미지수 × 주파수 2,000,000과 8 MB 기록입니다. 경계층을 풀어 내는 모델의 문서는 유형 행에서 거부하며 Python과 명령줄에 남습니다.
